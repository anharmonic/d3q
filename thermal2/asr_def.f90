module asr_def
  use kinds, only : dp
  use mpi_thermal, only : ionode
  use ph_system, only : ph_system_info
  use quter_defect, only : forceconst2_sc
  implicit none
  private
  public :: impose_asr_def
contains
  subroutine impose_asr_def(S, fc, method)
    ! Apply symmetric ASR correction to a center5 representation.
    ! fc is mass weighted on entry/output; the constrained correction itself
    ! is made in bare-FC units, where uniform displacements are translations.
    type(ph_system_info), intent(in) :: S
    type(forceconst2_sc), intent(inout) :: fc
    integer :: nmax, nsite, nmat, ir1, ir2, is1, is2, ia, ib
    character(*), intent(in) :: method
    integer :: max_r1
    integer, allocatable :: site1(:,:), site2(:)
    integer, allocatable :: sites(:,:)
    real(dp), allocatable :: matrix(:,:)
    logical, allocatable :: blocks(:,:), present_block(:,:)
    !
    if (fc%n_R2 < 1) call errore('impose_asr_def', 'empty centered FC', 1)
    max_r1 = maxval(fc%n_R1)
    nmax = fc%n_R2 + sum(fc%n_R1)
    allocate(sites(3,nmax), site1(max_r1,fc%n_R2), site2(fc%n_R2))
    site1 = 0
    nsite = 0
    do ir2 = 1, fc%n_R2
      call centered_site_index(fc%yR2(:,ir2), sites, nsite, site2(ir2))
      do ir1 = 1, fc%n_R1(ir2)
        call centered_site_index(fc%yR1(:,ir1,ir2), sites, nsite, site1(ir1,ir2))
      enddo
    enddo
    !
    nmat = S%nat3 * nsite
    allocate(matrix(nmat,nmat), present_block(nsite,nsite))
    matrix = 0._dp
    present_block = .false.
    do ir2 = 1, fc%n_R2
      is2 = site2(ir2)
      do ir1 = 1, fc%n_R1(ir2)
        is1 = site1(ir1,ir2)
        present_block(is1,is2) = .true.
        do ia = 1, S%nat3
          do ib = 1, S%nat3
            matrix(ia+S%nat3*(is1-1), ib+S%nat3*(is2-1)) = &
              matrix(ia+S%nat3*(is1-1), ib+S%nat3*(is2-1)) + &
              fc%fc(ia,ib,ir1,ir2) / (S%sqrtmm1(ia)*S%sqrtmm1(ib))
          enddo
        enddo
      enddo
    enddo
    if (ionode) then
      write(*,'(A,A,A,I0)') 'Centered defect ASR: ', trim(method), ', cells: ', nsite
      write(*,'(A,E20.8)') 'max ASR residual after centering: ', max_asr_residual(matrix)
    endif

    matrix = 0.5_dp * (matrix + transpose(matrix))
    select case (trim(method))
    case ('local')
      call local_projection(matrix)
      blocks = present_block .or. transpose(present_block)
    case ('project')
      call global_projection(matrix)
      allocate(blocks(nsite,nsite))
      blocks = .true.
    case default
      call errore('impose_asr_def', 'asr3 must be local or project', 1)
    end select

    ! Return all projected blocks, including new couplings from project.
    ! For local, retain the original block support and its exchange partners.
    deallocate(fc%fc, fc%n_R1, fc%yR1, fc%yR2, fc%xR1, fc%xR2)
    if (allocated(fc%mix)) deallocate(fc%mix)
    fc%n_R2 = nsite
    fc%yR2 = sites(:,:nsite)
    fc%n_R1 = count(blocks, dim=1)
    max_r1 = maxval(fc%n_R1)
    allocate(fc%fc(S%nat3,S%nat3,max_r1,nsite))
    allocate(fc%yR1(3,max_r1,nsite), fc%xR1(3,max_r1,nsite), fc%xR2(3,nsite))
    fc%fc = 0._dp
    do is2 = 1, nsite
      ir1 = 0
      do is1 = 1, nsite
        if (.not. blocks(is1,is2)) cycle
        ir1 = ir1 + 1
        fc%yR1(:,ir1,is2) = sites(:,is1)
        do ib = 1, S%nat3
          do ia = 1, S%nat3
            fc%fc(ia,ib,ir1,is2) = matrix(ia+S%nat3*(is1-1), ib+S%nat3*(is2-1)) * &
              S%sqrtmm1(ia)*S%sqrtmm1(ib)
          enddo
        enddo
      enddo
    enddo
    call fc%cart(S, 1)
    call fc%cart(S, 2)
    if (ionode) then
      write(*,'(A,E20.8)') 'max centered ASR residual after correction: ', max_asr_residual(matrix)
      write(*,'(A,E20.8)') 'max centered exchange residual: ', maxval(abs(matrix-transpose(matrix)))
    endif
  end subroutine impose_asr_def
  !
  function max_asr_residual(matrix) result(residual)
    real(dp), intent(in) :: matrix(:,:)
    real(dp) :: residual, row_sum(size(matrix,1),3)
    integer :: j, b

    row_sum = 0._dp
    do j = 1, size(matrix,2)
      b = modulo(j-1,3) + 1
      row_sum(:,b) = row_sum(:,b) + matrix(:,j)
    enddo
    residual = maxval(abs(row_sum))
  end function max_asr_residual
  !
  subroutine centered_site_index(R, all_sites, nsites, index)
    integer, intent(in) :: R(3)
    integer, intent(inout) :: all_sites(:,:), nsites
    integer, intent(out) :: index
    integer :: k
    do k = 1, nsites
      if (all(all_sites(:,k) == R)) then
        index = k
        return
      endif
    enddo
    nsites = nsites + 1
    if (nsites > size(all_sites,2)) &
      call errore('centered_site_index', 'site-list allocation too small', 1)
    all_sites(:,nsites) = R
    index = nsites
  end subroutine centered_site_index
  !
  subroutine global_projection(matrix)
    ! K <- P K P, P = I - T (T^T T)^-1 T^T for uniform translations.
    real(dp), intent(inout) :: matrix(:,:)
    integer :: n, n_per_cart, i, j, alpha, beta
    real(dp), allocatable :: row_sum(:,:), col_sum(:,:), total_sum(:,:)
    !
    n = size(matrix, 1)
    if (size(matrix, 2) /= n .or. mod(n, 3) /= 0) &
      call errore('global_projection', 'matrix must be square with dimension divisible by 3', 1)
    n_per_cart = n / 3
    allocate(row_sum(n,3), col_sum(3,n), total_sum(3,3))
    row_sum = 0._dp
    col_sum = 0._dp
    total_sum = 0._dp
    do i = 1, n
      do j = 1, n
        beta = modulo(j-1, 3) + 1
        alpha = modulo(i-1, 3) + 1
        row_sum(i,beta) = row_sum(i,beta) + matrix(i,j)
        col_sum(alpha,j) = col_sum(alpha,j) + matrix(i,j)
        total_sum(alpha,beta) = total_sum(alpha,beta) + matrix(i,j)
      enddo
    enddo
    do i = 1, n
      alpha = modulo(i-1, 3) + 1
      do j = 1, n
        beta = modulo(j-1, 3) + 1
        matrix(i,j) = matrix(i,j) - row_sum(i,beta) / real(n_per_cart,dp) &
          - col_sum(alpha,j) / real(n_per_cart,dp) &
          + total_sum(alpha,beta) / real(n_per_cart,dp)**2
      enddo
    enddo
  end subroutine global_projection
  !
  subroutine local_projection(matrix)
    ! Minimum-Frobenius-norm symmetric correction with support restricted to
    ! FC elements already nonzero.  It solves
    ! min ||dK||_F subject to dK=dK^T and (K+dK)T=0.
    real(dp), intent(inout) :: matrix(:,:)
    integer :: n, m, nvar, i, j, c1, c2, info
    integer, allocatable :: ii(:), jj(:), ipiv(:)
    logical, allocatable :: allowed(:,:)
    real(dp) :: threshold, weight_inverse, correction, regularizer
    real(dp), allocatable :: normal(:,:), rhs(:)
    !
    n = size(matrix, 1)
    if (size(matrix, 2) /= n .or. mod(n, 3) /= 0) &
      call errore('local_projection', 'matrix must be square with dimension divisible by 3', 1)
    m = 3 * n
    threshold = max(1.e-14_dp, 1.e-12_dp * maxval(abs(matrix)))
    allocate(allowed(n,n))
    allowed = .false.
    do i = 1, n
      do j = i, n
        if (abs(matrix(i,j)) > threshold .or. abs(matrix(j,i)) > threshold) then
          allowed(i,j) = .true.
          allowed(j,i) = .true.
        endif
      enddo
    enddo
    nvar = 0
    do i = 1, n
      do j = i, n
        if (allowed(i,j)) nvar = nvar + 1
      enddo
    enddo
    allocate(ii(nvar), jj(nvar), normal(m,m), rhs(m), ipiv(m))
    nvar = 0
    do i = 1, n
      do j = i, n
        if (.not. allowed(i,j)) cycle
        nvar = nvar + 1
        ii(nvar) = i
        jj(nvar) = j
      enddo
    enddo
    ! rhs is -K*T.  Constraint (i,beta) is stored at i+n*(beta-1).
    rhs = 0._dp
    do i = 1, n
      do j = 1, n
        rhs(i + n*(modulo(j-1,3))) = rhs(i + n*(modulo(j-1,3))) - matrix(i,j)
      enddo
    enddo
    ! Assemble C W^-1 C^T.  center5 makes some ASR equations exactly
    ! redundant.  A tiny diagonal Tikhonov term selects the same minimum-norm
    ! solution to working precision without the prohibitive dense SVD of the
    ! full centered representation.
    normal = 0._dp
    do i = 1, nvar
      c1 = ii(i) + n * modulo(jj(i)-1, 3)
      c2 = jj(i) + n * modulo(ii(i)-1, 3)
      weight_inverse = 1._dp
      if (ii(i) /= jj(i)) weight_inverse = 0.5_dp
      normal(c1,c1) = normal(c1,c1) + weight_inverse
      if (c2 /= c1) then
        normal(c2,c2) = normal(c2,c2) + weight_inverse
        normal(c1,c2) = normal(c1,c2) + weight_inverse
        normal(c2,c1) = normal(c2,c1) + weight_inverse
      endif
    enddo
    regularizer = 1.e-14_dp * max(1._dp, maxval(abs(normal)))
    do i = 1, m
      normal(i,i) = normal(i,i) + regularizer
    enddo
    call dgesv(m, 1, normal, m, ipiv, rhs, m, info)
    if (info /= 0) call errore('local_projection', 'regularized local ASR solution failed', info)
    do i = 1, nvar
      c1 = ii(i) + n * modulo(jj(i)-1, 3)
      c2 = jj(i) + n * modulo(ii(i)-1, 3)
      weight_inverse = 1._dp
      if (ii(i) /= jj(i)) weight_inverse = 0.5_dp
      correction = weight_inverse * rhs(c1)
      if (c2 /= c1) correction = correction + weight_inverse * rhs(c2)
      matrix(ii(i),jj(i)) = matrix(ii(i),jj(i)) + correction
      if (ii(i) /= jj(i)) matrix(jj(i),ii(i)) = matrix(jj(i),ii(i)) + correction
    enddo
  end subroutine local_projection
  !
end module asr_def

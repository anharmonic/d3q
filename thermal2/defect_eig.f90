module defect_eig
  use kinds, only: dp
  use fc2_interpolate, only: forceconst2_grid, freq_phq_safe, mat2_diag
  use thutils
  use input_fc, only: ph_system_info, allocate_fc2_grid
  use q_grids, only: q_grid, q_grid_copy, q_grid_symmetrize
  use quter_defect, only : forceconst2_sc
  use defutils, only : flatten_RR_cmplx
contains
  function D_or_V(S, fc2, fc2_sc, grid, which)
    type(ph_system_info), intent(in) :: S
    type(forceconst2_grid), intent(in) :: fc2
    type(forceconst2_sc), intent(inout) :: fc2_sc
    type(q_grid), intent(in) :: grid
    character(1) :: which
    !
    integer :: iq, jq, ibnd, jbnd, compi, compj
    complex(dp) :: D_or_V(grid%nqtot*S%nat3,grid%nqtot*S%nat3)
    complex(dp) :: U(S%nat3,S%nat3,grid%nqtot)
    complex(dp) :: V(S%nat3,S%nat3)
    real(dp) :: w0(S%nat3*grid%nqtot)
    !
    D_or_V = 0._dp
    do iq = 1, grid%nqtot
      do ibnd = 1, S%nat3
        compi = ibnd + S%nat3*(iq-1)
        call freq_phq_safe(grid%xq(:,iq), S, fc2, w0((iq-1)*S%nat3+1:iq*S%nat3), U(:,:,iq))
        if(which == "D") &
          D_or_V(compi,compi) = w0(compi)**2
      enddo
    enddo
    !
    do iq = 1, grid%nqtot
      call fc2_sc%r2q(grid%xq(:,iq))
      do jq = 1, grid%nqtot
        call fc2_sc%r2q(grid%xq(:,jq), V)
        V = matmul(conjg(transpose(U(:,:,iq))), matmul(V, U(:,:,jq)))
        do ibnd = 1, S%nat3
          do jbnd = 1, S%nat3
            compi = ibnd + S%nat3*(iq-1)
            compj = jbnd + S%nat3*(jq-1)
            D_or_V(compi,compj) = D_or_V(compi,compj) + V(ibnd,jbnd) / grid%nqtot
          enddo
        enddo
      enddo
    enddo
    !
  end function
  !
  subroutine full_diag(S, fc2, fc2_sc, grid, E)
    use constants, only : RY_TO_CMM1
    use thutils, only : freq_in_grid
    !
    type(ph_system_info), intent(in) :: S
    type(forceconst2_grid), intent(in) :: fc2
    type(forceconst2_sc), intent(inout) :: fc2_sc
    type(q_grid), intent(in) :: grid
    real(dp), intent(in) :: E
    !
    integer :: iq, jq, ibnd, compi
    complex(dp) :: D(grid%nqtot*S%nat3,grid%nqtot*S%nat3)
    real(dp) :: w0(S%nat3*grid%nqtot), w2(S%nat3*grid%nqtot)
    complex(dp) :: U_dagger(S%nat3, S%nat3)
    complex(dp) :: Us(S%nat3, S%nat3, grid%nqtot)
    real(dp) :: freqs(S%nat3, grid%nqtot)
    !
    call freq_in_grid(S, fc2, grid, freqs, Us)
    !
    D = D_or_V(S, fc2, fc2_sc, grid, "D")
    do iq = 1, grid%nqtot
      U_dagger = conjg(transpose(Us(:,:,iq)))
      U_dagger(:,4:) = 0._dp
      do jq = 1, grid%nqtot
        D((iq-1)*S%nat3+1:iq*S%nat3, (jq-1)*S%nat3+1:jq*S%nat3) = &
          D((iq-1)*S%nat3+1:iq*S%nat3, (jq-1)*S%nat3+1:jq*S%nat3) + &
          matmul(U_dagger, Us(:,:,jq)) * fc2_sc%mass_ratios(1)*E**2 / grid%nqtot
      end do
    end do
    !
    call mat2_diag(grid%nqtot*S%nat3, D, w2)
    !
    do iq = 1, grid%nqtot
      do ibnd = 1, S%nat3
        call freq_phq_safe(grid%xq(:,iq), S, fc2, w0((iq-1)*S%nat3+1:iq*S%nat3))
      enddo
    enddo
    !
    open(10, file="eig.dat", status='replace', action='write')
    do compi = 1, size(w0)
      write(10, "(2E20.8)") w0(compi)*RY_TO_CMM1, SQRT(w2(compi))*RY_TO_CMM1
    enddo
    close(10)
    !
  end subroutine
  !
  function largest_eig(n, A, i)
    integer , intent(in) :: n, i
    complex(dp), intent(in) :: A(n,n)
    !
    real(dp) :: W(n)
    integer :: info, M, ISUPPZ(2*n)
    complex(dp) :: Z(n,1)
    real(dp), allocatable :: RWORK(:)
    complex(dp), allocatable :: WORK(:)
    integer, allocatable :: IWORK(:)
    real(dp) :: rwork_query, work_query
    integer :: iwork_query
    real(dp) :: ABSTOL
    !
    real(dp) :: largest_eig(i)
    !
    ! Workspace query
    allocate(WORK(1), RWORK(1), IWORK(1))
    ABSTOL = 0.0_dp
    call zheevr('N','I','U', n, A, n, 0.0_dp, 0.0_dp, n-i+1, n, ABSTOL, M, W, Z, n, ISUPPZ, &
      WORK, -1, RWORK, -1, IWORK, -1, info)
    if (info /= 0) stop "Workspace query failed"
    ! Extract recommended workspace sizes
    work_query  = max(1.0_dp, real(WORK(1)))
    rwork_query = max(1.0_dp, RWORK(1))
    iwork_query = max(1, IWORK(1))

    ! Allocate with those sizes (convert to integer safely)
    deallocate(WORK, RWORK, IWORK)
    allocate(WORK(int(work_query)))
    allocate(RWORK(int(rwork_query)))
    allocate(IWORK(int(iwork_query)))

    call zheevr('N','I','U', n, A, n, 0.0_dp, 0.0_dp, n-i+1, n, ABSTOL, M, W, Z, n, ISUPPZ, &
      WORK, size(WORK), RWORK, size(RWORK), IWORK, size(IWORK), info)

    if (info /= 0) stop "ZHEEVR failed"

    largest_eig = W(1:i)
  end function
  !
  function lowest_eig(n, A, i)
    integer , intent(in) :: n, i
    complex(dp), intent(in) :: A(n,n)
    !
    real(dp) :: W(n)
    integer :: info, M, ISUPPZ(2*n)
    complex(dp) :: Z(n,1)
    real(dp), allocatable :: RWORK(:)
    complex(dp), allocatable :: WORK(:)
    integer, allocatable :: IWORK(:)
    real(dp) :: rwork_query, work_query
    integer :: iwork_query
    real(dp) :: ABSTOL
    !
    real(dp) :: lowest_eig(i)
    !
    ! Workspace query
    allocate(WORK(1), RWORK(1), IWORK(1))
    ABSTOL = 0.0_dp
    call zheevr('N','I','U', n, A, n, 0.0_dp, 0.0_dp, 1, i, ABSTOL, M, W, Z, n, ISUPPZ, &
      WORK, -1, RWORK, -1, IWORK, -1, info)
    if (info /= 0) stop "Workspace query failed"
    ! Extract recommended workspace sizes
    work_query  = max(1.0_dp, real(WORK(1)))
    rwork_query = max(1.0_dp, RWORK(1))
    iwork_query = max(1, IWORK(1))

    ! Allocate with those sizes (convert to integer safely)
    deallocate(WORK, RWORK, IWORK)
    allocate(WORK(int(work_query)))
    allocate(RWORK(int(rwork_query)))
    allocate(IWORK(int(iwork_query)))

    call zheevr('N','I','U', n, A, n, 0.0_dp, 0.0_dp, 1, i, ABSTOL, M, W, Z, n, ISUPPZ, &
      WORK, size(WORK), RWORK, size(RWORK), IWORK, size(IWORK), info)

    if (info /= 0) stop "ZHEEVR failed"

    lowest_eig = W(1:i)
  end function
  !
  !   !
  !   !
  !   !
  !   !
  !     !   end do
  !     ! end do
  !     !

  !   !
  !     !
  !     !
  !   !
  !     !
  !     !
  !
  subroutine norm_V(S, fc2, fc2_sc)
    use q_grids, only : setup_simple_grid
    use fc2_interpolate, only : mat2_diag
    type(ph_system_info), intent(in) :: S
    type(forceconst2_grid), intent(in) :: fc2
    type(forceconst2_sc), intent(inout) :: fc2_sc
    !
    integer :: i, N, j, n_eigs
    complex(dp) :: trace
    complex(dp), allocatable :: V(:,:), V1(:,:)
    type(q_grid) :: grid
    real(dp) :: eigs(4**3*S%nat3,8)
    real(dp), allocatable :: eig_v(:)
    !
    n_eigs = size(eigs,1)
    eigs = 0._dp
    open(10, file="eig-V.dat", status='replace', action='write')
    do i = 4,4
      call setup_simple_grid(S%bg, i, i, i, grid)
      N = grid%nqtot * S%nat3
      allocate(V(N,N), V1(N,N), eig_v(N))
      V = D_or_V(S, fc2, fc2_sc, grid, "V")
      !
      V1 = V
      trace = 0._dp
      do j = 1, N
        trace = trace + V(j,j)
      enddo
      print*, "Grid ", i, "x", i, "x", i, " trace V: ", trace
      call mat2_diag(N, V, eig_V)
      eigs(:N/2,i) = eig_V(1:N/2)
      eigs(n_eigs-N/2+1:,i) = eig_V(N/2+1:)
      call grid%destroy()
      deallocate(V, V1, eig_V)
    enddo
    !
    do i = 1, n_eigs
      write(10, "(100E20.8)") eigs(i,:)
    enddo
    close(10)
  end subroutine
  !
  !   !
  !   !
  !   !

  !     !
  !     !
  !     !
  !     !
  !     !

  !   !
  !   ! !

end module

module quter_defect
  use kinds,              only : dp
  use fc2_interpolate,    only : forceconst2_grid
  use ph_system,          only : ph_system_info
  use thutils,            only : v2index, index2v, index2v_cart, print_message
  implicit none
  !
  integer, parameter :: nfar = 2
  private :: build_atom_map
  !
  type :: list1
    integer, pointer :: list(:,:)
  end type
  !
  type forceconst2_sc
    INTEGER :: n_R2 = 0
    character(len=16) :: def_type
    INTEGER, allocatable :: n_R1(:)
    !! indices : (R2)
    real(dp), allocatable :: FC(:,:,:,:)
    !! indices : (jn1,jn2,R1,R2)
    complex(dp), allocatable :: mix(:,:,:)
    !! indices : (jn1,jn2,R2)
    integer,  allocatable :: yR1(:,:,:)
    !! indices : (3,R1,R2)
    real(dp), allocatable :: xR1(:,:,:)
    !! indices : (3,R1,R2)
    integer,  allocatable :: yR2(:,:)
    !! indices : (3,R1)
    real(dp), allocatable :: xR2(:,:)
    !! indices : (3,R1)
    integer               :: nq(3)
    !! sc size
    integer :: stage = -1
    !! centered or not
    real(dp) :: taudef(3) = 0._dp
    !! tau of the defect atom
    integer :: iR1 = 0
    integer, allocatable :: defects(:,:)
    !! indices : (3, n_defects) (nat, R, isc)
    !!
    real(dp), allocatable :: mass_ratios(:)
    !
    complex(dp), allocatable :: inclusion_Dnx_out(:,:,:)
    !! only for inclusion, they are Dnx in (Dnn Dnx Dxn Dxx), where x is inclusion and n is normal atom.
    !! indices : (3*nat, 3*n_add, q_out)
    complex(dp), allocatable :: inclusion_Dnx_in(:,:,:)
    !! only for inclusion, they are Dnx in (Dnn Dnx Dxn Dxx), where x is inclusion and n is normal atom.
    !! indices : (3*nat, 3*n_add, q_in)
    real(dp), allocatable :: inclusion_eig(:)
    !! only for inclusion, they are eigenvalues of Dxx
    integer, allocatable :: R_map(:)
    !!
    integer, allocatable :: at_map(:)
    !!
    integer, allocatable :: sc_map(:,:)
    !!
    real(dp) :: eps = 0._dp
  contains
    procedure :: allocate => allocate_fc2_sc
    procedure :: deallocate => deallocate_fc2_sc
    procedure :: cryst => construct_cryst
    procedure :: center_full => center2
    procedure :: center => center5
    procedure :: cart => construct_cart
    generic   :: r2q => r2q_1st_step, r2q_2nd_step, r2q_at_once
    PROCEDURE, PASS :: r2q_1st_step
    PROCEDURE, PASS :: r2q_2nd_step
    PROCEDURE, PASS :: r2q_at_once
  end type
  !
contains
  !
  !> map_atm_sc(inat, iR) = inat_sc
  function map_uc2sc(S, S_sc, sc_grid)
    type(ph_system_info), intent(in) :: S, S_sc
    integer, intent(in) :: sc_grid(3)
    integer, allocatable :: map_uc2sc(:,:)

    call build_atom_map(S, S_sc, sc_grid, map_uc2sc)
  end function map_uc2sc

  subroutine build_atom_map(S, S_sc, sc_grid, atom_map)
    use thutils, only : cryst2cart
    type(ph_system_info), intent(in) :: S, S_sc
    integer, intent(in) :: sc_grid(3)
    integer, allocatable, intent(out) :: atom_map(:,:)
    real(dp), allocatable :: site_distance(:,:), atom_distance(:)
    real(dp), allocatable :: tau_uc(:,:), tau_sc(:,:)
    real(dp) :: r_cryst(3), distance, tolerance, conflict_distance
    integer :: i, isc, iR, nR

    nR = product(sc_grid)
    allocate(atom_map(S%nat, nR), site_distance(S%nat, nR), atom_distance(S_sc%nat))
    allocate(tau_uc(3, S%nat), tau_sc(3, S_sc%nat))
    atom_map = -1
    site_distance = huge(1._dp)
    atom_distance = huge(1._dp)
    conflict_distance = huge(1._dp)

    do i = 1, S%nat
      tau_uc(:,i) = cryst2cart(S%tau(:,i), S%bg, -1)
    enddo
    do isc = 1, S_sc%nat
      tau_sc(:,isc) = cryst2cart(S_sc%tau(:,isc), S_sc%bg, -1) * sc_grid
    enddo

    do i = 1, S%nat
      do isc = 1, S_sc%nat
        r_cryst = tau_sc(:,isc) - tau_uc(:,i)
        iR = iR_of(nint(r_cryst), sc_grid)
        distance = norm2(r_cryst - nint(r_cryst))

        ! A second candidate for either endpoint makes the tolerance ambiguous.
        conflict_distance = min(conflict_distance, max(distance, site_distance(i,iR)), &
                               max(distance, atom_distance(isc)))
        if (distance < site_distance(i,iR)) then
          site_distance(i,iR) = distance
          atom_map(i,iR) = isc
        endif
        atom_distance(isc) = min(atom_distance(isc), distance)
      enddo
    enddo

    ! The smallest inclusive tolerance must cover the side with fewer entries.
    if (S_sc%nat <= size(atom_map)) then
      tolerance = max(0._dp, maxval(atom_distance))
    else
      tolerance = max(0._dp, maxval(site_distance))
    endif
    if (tolerance >= conflict_distance) then
      call errore("build_atom_map", "no distance tolerance gives a complete one-to-one atom mapping", 1)
    endif
    where (site_distance > tolerance) atom_map = -1
  end subroutine build_atom_map

!
  SUBROUTINE get_equiv_sites( nat, na0, equiv_list )

    use symm_base, only : nsym, irt
    IMPLICIT NONE
    INTEGER, INTENT(IN)  :: nat, na0
    INTEGER, allocatable, INTENT(OUT) :: equiv_list(:)

    INTEGER :: isym, na, neq
    LOGICAL :: used(nat)
    integer :: temp_list(nat)

    used(:)       = .FALSE.
    neq           = 0
    if (na0 < 1 .or. na0 > nat) &
      call errore("get_equiv_sites", "defect atom index is out of range", max(1, abs(na0)))
    if (.not. allocated(irt)) &
      call errore("get_equiv_sites", "symmetry atom map is not initialized", 1)
    if (size(irt, 1) < nsym .or. size(irt, 2) < nat) &
      call errore("get_equiv_sites", "symmetry atom map has incompatible dimensions", 1)
    !
    DO isym = 1, nsym
      na = irt(isym, na0)
      if (na < 1 .or. na > nat) &
        call errore("get_equiv_sites", "invalid atom index in symmetry map", max(1, abs(na)))
      IF (.NOT. used(na) .and. na /= na0) THEN
        neq = neq + 1
        temp_list(neq) = na
        used(na) = .TRUE.
      END IF
    END DO
    !
    allocate(equiv_list(neq))
    if (neq > 0) equiv_list = temp_list(:neq)
    !
  END SUBROUTINE
!
  subroutine find_defects(S, S_sc, fc)
    use q_grids, only : symmetrize_system
    TYPE(ph_system_info), intent(in) :: S, S_sc
    CLASS(forceconst2_sc), intent(inout) :: fc
    !
    integer, allocatable :: sites(:)
    integer :: map(S%nat, product(fc%nq))

    integer :: i, iR, ndef
    integer, allocatable :: defects_tmp(:,:)
    real(dp), allocatable :: mass_ratios_tmp(:)
    !
    map = map_uc2sc(S, S_sc, fc%nq)
    !
    allocate(fc%defects(3, S%nat * product(fc%nq)))
    allocate(fc%mass_ratios(S%nat * product(fc%nq)))
    !
    ndef = 0
    do iR = 1, product(fc%nq)
      do i = 1, S%nat
        if(S_sc%atm(S_sc%ityp(map(i,iR))) /= S%atm(S%ityp(i))) then
          ndef = ndef + 1
          fc%defects(:, ndef) = [i, iR, map(i,iR)]
        endif
      enddo
    enddo
    !
    if(ndef == 1 .and. fc%defects(1,1) > 0) then
      fc%taudef = S%tau(:, fc%defects(1,1)) + index2v_cart(fc%defects(2,1), fc%nq, S%at)
      call symmetrize_system(S)
      call get_equiv_sites(S%nat, fc%defects(1,1), sites)
      do i = 1, size(sites)
        ndef = ndef + 1
        fc%defects(:, ndef) = [sites(i), 0, 0]
        fc%mass_ratios(ndef) = fc%mass_ratios(1)
      enddo
    else
      call errore("find_defects", "more than one defect atom is not supported yet", 1)
    endif
    !
    allocate(defects_tmp(3, ndef))
    allocate(mass_ratios_tmp(ndef))
    defects_tmp = fc%defects(:, :ndef)
    mass_ratios_tmp = fc%mass_ratios(:ndef)
    call move_alloc(defects_tmp, fc%defects)
    call move_alloc(mass_ratios_tmp, fc%mass_ratios)
    !
  end subroutine
  !
  function map_sc2uc(S, S_sc, sc_grid, which)
    type(ph_system_info), intent(in) :: S, S_sc
    integer, intent(in) :: sc_grid(3)
    character(*), intent(in) :: which
    integer, allocatable :: map_sc2uc(:), atom_map(:,:)
    integer :: i, isc, iR

    if (which /= "R" .and. which /= "nat") call errore("map_sc2uc", "which is not R or nat", 1)

    call build_atom_map(S, S_sc, sc_grid, atom_map)
    allocate(map_sc2uc(S_sc%nat))
    map_sc2uc = -1
    do iR = 1, size(atom_map, 2)
      do i = 1, S%nat
        isc = atom_map(i,iR)
        if (isc == -1) cycle
        map_sc2uc(isc) = merge(iR, i, which == "R")
      enddo
    enddo
  end function map_sc2uc
  !
  SUBROUTINE allocate_fc2_nodef(fc, S, grid)
    use thutils, only : grid_vec
    IMPLICIT NONE
    INTEGER,INTENT(in) :: grid(3)
    type(ph_system_info),INTENT(in) :: S
    CLASS(forceconst2_sc),INTENT(inout) :: fc
    CHARACTER(len=16),PARAMETER :: sub = "allocate_fc2_sc"
    integer :: n_R, iR
    !
    IF(allocated(fc%yR2) .or. allocated(fc%FC) &
      .or. allocated(fc%xR2) .or. allocated(fc%mix)) &
      CALL errore(sub, 'some element is already allocated', 1)
    !
    n_R = PRODUCT(grid)
    fc%n_R2 = n_R
    allocate(fc%n_R1(n_R))
    fc%n_R1 = n_R
    !
    ALLOCATE(fc%yR1(3,n_R,n_R), fc%yR2(3,n_R))
    fc%yR2 = grid_vec(grid)
    do iR = 1, n_R
      fc%yR1(:,:,iR) = fc%yR2
    enddo
    !
    ALLOCATE(fc%xR1(3,n_R,n_R), fc%xR2(3,n_R))
    call fc%cart(S, 1)
    call fc%cart(S, 2)
    ALLOCATE(fc%FC(S%nat3,S%nat3,n_R,n_R))
    fc%nq = grid
    fc%stage = -1
    fc%fc = 0._dp
    !
  END SUBROUTINE
  !
  SUBROUTINE allocate_fc2_sc(fc, S, S_sc, grid)
    use thutils, only : grid_vec
    IMPLICIT NONE
    INTEGER,INTENT(in) :: grid(3)
    type(ph_system_info),INTENT(in) :: S
    type(ph_system_info),INTENT(in) :: S_sc
    CLASS(forceconst2_sc),INTENT(inout) :: fc
    CHARACTER(len=16),PARAMETER :: sub = "allocate_fc2_sc"
    integer :: n_R, iR
    !
    IF(allocated(fc%yR2) .or. allocated(fc%FC) &
      .or. allocated(fc%xR2) .or. allocated(fc%mix)) &
      CALL errore(sub, 'some element is already allocated', 1)
    !
    n_R = PRODUCT(grid)
    fc%n_R2 = n_R
    allocate(fc%n_R1(n_R))
    fc%n_R1 = n_R
    !
    ALLOCATE(fc%yR1(3,n_R,n_R), fc%yR2(3,n_R))
    fc%yR2 = grid_vec(grid)
    do iR = 1, n_R
      fc%yR1(:,:,iR) = fc%yR2
    enddo
    !
    ALLOCATE(fc%xR1(3,n_R,n_R), fc%xR2(3,n_R))
    call fc%cart(S, 1)
    call fc%cart(S, 2)
    ALLOCATE(fc%FC(S%nat3,S%nat3,n_R,n_R))
    fc%nq = grid
    fc%stage = -1
    fc%fc = 0._dp
    !
    fc%R_map = map_sc2uc(S, S_sc, grid, "R")
    fc%at_map = map_sc2uc(S, S_sc, grid, "nat")
    fc%sc_map = map_uc2sc(S, S_sc, grid)
    call find_defects(S, S_sc, fc)
    !
  END SUBROUTINE
  !
  subroutine deallocate_fc2_sc(fc)
    class(forceconst2_sc), intent(inout) :: fc
    !
    if (allocated(fc%yR2)) deallocate(fc%yR2)
    if (allocated(fc%xR2)) deallocate(fc%xR2)
    if (allocated(fc%FC)) deallocate(fc%FC)
    if (allocated(fc%mix)) deallocate(fc%mix)
    if (allocated(fc%yR1)) deallocate(fc%yR1)
    if (allocated(fc%xR1)) deallocate(fc%xR1)
    if (allocated(fc%n_R1)) deallocate(fc%n_R1)
    if (allocated(fc%defects)) deallocate(fc%defects)
    if (allocated(fc%mass_ratios)) deallocate(fc%mass_ratios)
    fc%n_R2 = 0
    fc%taudef = 0._dp
    fc%stage = -1
    fc%nq = 0
  end subroutine
  !
  subroutine construct_cart(fc, S, which)
    class(forceconst2_sc), intent(inout) :: fc
    type(ph_system_info), intent(in) :: S
    integer, intent(in) :: which
    !
    real(dp), allocatable :: R(:,:)
    integer :: i
    !
    if(which == 1) then
      do i = 1, fc%n_R2
        allocate(R(3,fc%n_R1(i)))
        R = REAL(fc%yR1(:,:fc%n_R1(i),i), DP)
        call cryst_to_cart(fc%n_R1(i), R, S%at, 1)
        fc%xR1(:,:fc%n_R1(i),i) = R
        deallocate(R)
      enddo
      !
    elseif(which == 2) then
      allocate(R(3,fc%n_R2))
      R = REAL(fc%yR2, DP)
      call cryst_to_cart(fc%n_R2, R, S%at, 1)
      fc%xR2 = R
      deallocate(R)
    else
      call errore("construct_cart", "which is not 1 or 2", 1)
      !
    endif
  end subroutine
  !
  subroutine construct_cryst(fc, S, which)
    class(forceconst2_sc), intent(inout) :: fc
    type(ph_system_info), intent(in) :: S
    integer, intent(in) :: which
    !
    real(dp), allocatable :: R(:,:)
    integer :: i
    !
    if (which == 1) then
      do i = 1, fc%n_R2
        allocate(R(3,fc%n_R1(i)))
        R = fc%xR1(:,:fc%n_R1(i),i)
        call cryst_to_cart(fc%n_R1(i), R, S%bg, -1)
        if (ALL(ABS(R - NINT(R)) < 1e-6)) then
          fc%yR1(:,:fc%n_R1(i),i) = NINT(R)
        else
          call errore("construct_cryst", "R is not integer", 1)
        endif
        deallocate(R)
      enddo
      !
    elseif(which == 2) then
      allocate(R(3,fc%n_R2))
      R = fc%xR2
      call cryst_to_cart(fc%n_R2, R, S%bg, -1)
      if (ALL(ABS(R - NINT(R)) < 1e-6)) then
        fc%yR2 = NINT(R)
      else
        call errore("construct_cryst", "R is not integer", 1)
      endif
      deallocate(R)
    else
      call errore("construct_cryst", "which is not 1 or 2", 1)
    endif
  end subroutine
  !
  ! subroutine S_uc2sc(S, Sd, grid, S_sc)
  !   use thutils, only : grid_vec
  !   use ph_system, only : aux_system
  !   type(ph_system_info), intent(in) :: S, Sd
  !   integer, intent(in) :: grid(3)
  !   type(ph_system_info), intent(out) :: S_sc
  !   !
  !   integer :: nR, iR
  !   real(dp) :: tau(3,S%nat)
  !   integer :: map(S%nat, product(grid)), na
  !   !
  !   nR = PRODUCT(grid)
  !   S_sc%ntyp = S%ntyp
  !   S_sc%amass = S%amass
  !   S_sc%amass_variance = S%amass_variance
  !   S_sc%atm = S%atm
  !   S_sc%nat = S%nat * nR
  !   S_sc%ibrav = S%ibrav
  !   S_sc%symm_type = S%symm_type
  !   S_sc%celldm = S%celldm
  !   S_sc%celldm(1) = S%celldm(1) * grid(1) ! bad coding here
  !   S_sc%at = S%at
  !   S_sc%bg = S%bg
  !   S_sc%omega = S%omega * nR
  !   S_sc%alat = S%alat * grid(1) ! also here
  !   S_sc%tpiba = S%tpiba / grid(1)
  !   S_sc%epsil = S%epsil
  !   S_sc%lrigid = .false. ! I'm not caring about effective charges up to now S%lrigid
  !   allocate(S_sc%tau(3, S_sc%nat))
  !   tau = S%tau
  !   call cryst_to_cart(S%nat, tau, S%bg, -1)
  !   !
  !   map = map_uc2sc(S, Sd, grid)
  !   do iR = 1, nR
  !     do na = 1, S%nat
  !       S_sc%tau(:,map(na, iR)) = (tau(:,na) + index2v(iR, grid))/grid
  !     enddo
  !   enddo
  !   allocate(S_sc%ityp(S_sc%nat))
  !   S_sc%ityp = Sd%ityp
  !   call cryst_to_cart(S_sc%nat, S_sc%tau, S%at, 1)
  !   !
  !   call aux_system(S_sc)
  ! end subroutine
  !
  subroutine center2(fc, grid, S, S_sc)
    use functions, only : refold_bz
    use thutils, only: grid_vec_cart, grid_vec_cryst, print_message
    class(forceconst2_sc), intent(inout) :: fc
    integer, intent(in) :: grid(3)
    type(ph_system_info), intent(in) :: S, S_sc
    !
    real(dp), dimension(3) :: d2, d1
    real(dp) :: perix, peri_min
    real(dp), parameter :: eps_peri = 1e-4_dp
    integer, parameter :: nperix = (2*nfar+1)**3
    integer :: nperi
    integer :: SAFE_ALLOCATION
    !
    integer :: na2, na1, j1, j2, nR, R2, R1, R2_big, R1_big
    integer :: map_sc(S%nat, PRODUCT(grid))
    integer, allocatable :: far_grid_cryst(:,:)
    real(dp), allocatable :: far_grid_cart(:,:)
    integer :: nRbig, counter
    integer :: iperi, nxR2, ixR2, ixR1
    integer, allocatable :: R2_list(:), R1_list(:,:), yR2_list(:,:), yR1_list(:,:,:), nxR1(:)
    integer, dimension(3) :: far_mesh
    integer :: farx_list(3,2,nperix), ind(2,nperix)
    !
    real(dp), allocatable :: new_fc(:,:,:,:)
    !
    ! Stuff used to compute Wigner-Seitz weights:
    INTEGER, PARAMETER:: nrwsx=2000
    INTEGER :: nrws
    REAL(DP) :: rws(0:3,nrwsx)
    REAL(DP),EXTERNAL :: wsweight
    ! initialize WS r-vectors
    CALL wsinit(rws,nrwsx,nrws,S_sc%at)
    !
    fc%stage = 0
    nR = PRODUCT(grid)
    if (nfar == 0) return
    far_mesh = 2*nfar+1
    nRbig = PRODUCT(far_mesh)
    !
    far_grid_cryst = grid_vec_cryst(far_mesh, .true.)
    far_grid_cart = grid_vec_cart(far_mesh, S_sc%at, .true.)
    !
    SAFE_ALLOCATION = 10 * nR
    allocate(new_fc(S%nat3, S%nat3, SAFE_ALLOCATION, SAFE_ALLOCATION))
    allocate(R2_list(nR*nRbig))
    allocate(R1_list(nR*nRbig,nR*nRbig))
    allocate(yR2_list(3, nR*nRbig))
    allocate(yR1_list(3, nR*nRbig, nR*nRbig))
    allocate(nxR1(nR*nRbig))
    !
    map_sc = map_uc2sc(S, S_sc, grid)
    !
    new_fc = 0._dp
    R2_list = -1
    R1_list = -1
    nxR1 = 0
    nxR2 = 0
    counter = 0
    !
    do R2 = 1, nR
      do na2 = 1, S%nat
        do R1 = 1, nR
          do na1 = 1, S%nat
            nperi = 0
            peri_min = 0._dp
            do R2_big = 1, nRbig
              d2 = S_sc%tau(:,map_sc(na2,R2)) + far_grid_cart(:,R2_big)
              do R1_big = 1, nRbig
                d1 = S_sc%tau(:,map_sc(na1,R1)) + far_grid_cart(:,R1_big)
                perix = norm2(d2 - d1) + ((norm2(d2 + d1 - fc%taudef))) * 1e-3_dp
                IF (perix < peri_min-eps_peri .or. nperi==0) THEN
                  nperi = 1
                  farx_list = 0
                  ind = 0
                  peri_min = perix
                  farx_list(:,1,nperi) = index2v(R1, grid) + grid * far_grid_cryst(:,R1_big)
                  farx_list(:,2,nperi) = index2v(R2, grid) + grid * far_grid_cryst(:,R2_big)
                  ind(1,nperi) = R1 + nR*(R1_big-1)
                  ind(2,nperi) = R2 + nR*(R2_big-1)
                ELSE IF ( ABS(perix-peri_min) <= eps_peri ) THEN
                  nperi = nperi + 1
                  IF(nperi > nperix) CALL errore("center2", "nperix is too small", nperi)
                  peri_min = (peri_min*(nperi-1)+perix)/DBLE(nperi)
                  farx_list(:,1,nperi) = index2v(R1, grid) + grid * far_grid_cryst(:,R1_big)
                  farx_list(:,2,nperi) = index2v(R2, grid) + grid * far_grid_cryst(:,R2_big)
                  ind(2,nperi) = R2 + nR*(R2_big-1)
                  ind(1,nperi) = R1 + nR*(R1_big-1)
                END IF
              enddo
            enddo
            if (nperi > 1) counter = counter + 1
            !
            do iperi = 1, nperi
              call add_ind(R2_list, ind(2,iperi), nxR2, ixR2)
              yR2_list(:,ixR2) = farx_list(:,2,iperi)
              !
              call add_ind(R1_list(:,ixR2), ind(1,iperi), nxR1(ixR2), ixR1)
              yR1_list(:,ixR1,ixR2) = farx_list(:,1,iperi)
              !> and populate force constants with usual index wrapping
              R1_big = ind(1,iperi)/ nR + 1
              R2_big = ind(2,iperi)/ nR + 1
              d2 = S_sc%tau(:,map_sc(na2,R2)) + far_grid_cart(:,R2_big)
              d1 = S_sc%tau(:,map_sc(na1,R1)) + far_grid_cart(:,R1_big)
              if (all(fc%fc(3*(na1-1)+1:3*na1, 3*(na2-1)+1:3*na2, R1, R2) == 0._dp)) &
                call errore("center2", "force constants are zero in a point", 1)
              do j1 = 1, 3
                do j2 = 1, 3
                  new_fc(j1+(na1-1)*3, j2+(na2-1)*3, ixR1, ixR2) = &
                    fc%FC(j1+(na1-1)*3, j2+(na2-1)*3, R1, R2) / nperi
                enddo
              enddo
            enddo
            !
          enddo
        enddo
      enddo
    enddo
    !
    deallocate(fc%yR2, fc%xR2, fc%FC, fc%xR1, fc%yR1, fc%n_R1)
    !> the yR list is populated until nxR(which), but the size can be larger.
    !> the values after nxR(which) are not even initialized (they are garbage).
    ALLOCATE(fc%yR2(3,nxR2))
    ALLOCATE(fc%xR2(3,nxR2))
    ALLOCATE(fc%yR1(3,maxval(nxR1),nxR2))
    ALLOCATE(fc%xR1(3,maxval(nxR1),nxR2))
    ALLOCATE(fc%FC(S%nat3,S%nat3,maxval(nxR1),nxR2))
    ALLOCATE(fc%n_R1(nxR2))
    fc%n_R1 = nxR1(:nxR2)
    fc%n_R2 = nxR2
    fc%nq = grid
    do ixR2 = 1, nxR2
      fc%yR2(:,ixR2) = yR2_list(:,ixR2)
      fc%yR1(:,:nxR1(ixR2),ixR2) = yR1_list(:,:nxR1(ixR2),ixR2)
      fc%FC(:,:,:nxR1(ixR2),ixR2) = new_fc(:,:,:nxR1(ixR2),ixR2)
    enddo
    call fc%cart(S_sc, 1)
    call fc%cart(S_sc, 2)

    call print_message("end of centering")

    deallocate(new_fc, R2_list, R1_list, yR2_list, yR1_list, nxR1)
  end subroutine
  !
  subroutine center5(fc, grid, S)
    use thutils, only : grid_vec_cart, cryst2cart
    class(forceconst2_sc), intent(inout) :: fc
    integer, intent(in) :: grid(3)
    type(ph_system_info), intent(in) :: S
    !
    integer, parameter :: nrwsx = 2000
    integer :: nrws, i1, i2
    real(dp) :: rws(0:3,nrwsx)
    integer, allocatable :: inds1(:), inds2(:)
    real(dp), allocatable :: weights1(:), weights2(:)
    real(dp) :: supercell(3,3), d1(3), d2(3), midpoint(3), half_diff(3), R1(3), R2(3)
    integer :: axis, cell1(3), cell2(3)

    integer :: SAFE_ALLOCATION
    !
    integer :: na1, na2, j1, j2, nR, iR1, iR2, jn1, jn2
    real(dp), allocatable :: sum_grid_cart(:,:), diff_grid_cart(:,:)
    integer :: nRbig
    integer :: nxR2, ixR2, ixR1
    integer, allocatable :: R1_list(:,:), R2_list(:), nxR1(:)
    integer, allocatable :: yR2_list(:,:), yR1_list(:,:,:)
    integer :: far_mesh(3)

    real(dp), allocatable :: new_fc(:,:,:,:)
    !
    fc%stage = 0
    if (nfar == 0) return
    nR = product(grid)
    far_mesh = 2*nfar+1
    nRbig = product(far_mesh)
    do axis = 1, 3
      supercell(:,axis) = S%at(:,axis) * grid(axis)
    enddo
    call wsinit(rws, nrwsx, nrws, supercell)
    sum_grid_cart = grid_vec_cart(far_mesh*grid*2, S%at, center=.true.) / 2
    diff_grid_cart = grid_vec_cart(far_mesh*grid, S%at, center=.true.)
    !
    SAFE_ALLOCATION = 20 * nR
    allocate(new_fc(S%nat3, S%nat3, SAFE_ALLOCATION, SAFE_ALLOCATION))
    allocate(R2_list(nR*nRbig))
    allocate(R1_list(nR*nRbig, nR*nRbig))
    allocate(yR1_list(3, SAFE_ALLOCATION, SAFE_ALLOCATION))
    allocate(yR2_list(3, SAFE_ALLOCATION))
    allocate(nxR1(SAFE_ALLOCATION))
    !
    new_fc = 0._dp
    R1_list = -1
    R2_list = -1
    nxR1 = 0
    nxR2 = 0
    !
    do na1 = 1, S%nat
      do na2 = 1, S%nat
        d2 = S%tau(:,na1) - S%tau(:,na2)
        d1 = (S%tau(:,na1) + S%tau(:,na2))/2 - fc%taudef
        call inside_ws(diff_grid_cart, d2, nrws, rws, weights2, inds2)
        call inside_ws(sum_grid_cart, d1, nrws, rws, weights1, inds1)
        do i2 = 1, size(weights2)
          half_diff = diff_grid_cart(:,inds2(i2))/2
          do i1 = 1, size(weights1)
            midpoint = sum_grid_cart(:,inds1(i1))
            R1 = cryst2cart(midpoint+half_diff, S%bg, -1)
            R2 = cryst2cart(midpoint-half_diff, S%bg, -1)
            if (any(abs(nint(R1*2)-R1*2) > 1.e-10_dp) .or. any(abs(nint(R2*2)-R2*2) > 1.e-10_dp)) &
              call errore('center5', 'cell coordinate is not a half-integer', 1)
            if (any(abs(nint(R1)-R1) > 1.e-10_dp) .or. any(abs(nint(R2)-R2) > 1.e-10_dp)) cycle
            cell1 = nint(R1)
            cell2 = nint(R2)
            iR1 = iR_of(cell1, grid)
            iR2 = iR_of(cell2, grid)
            call add_ind(R2_list, iR_of(cell2, grid*far_mesh), nxR2, ixR2)
            yR2_list(:,ixR2) = cell2
            call add_ind(R1_list(:,ixR2), iR_of(cell1, grid*far_mesh), nxR1(ixR2), ixR1)
            yR1_list(:,ixR1,ixR2) = cell1
            do j1 = 1, 3
              jn1 = 3*(na1-1) + j1
              do j2 = 1, 3
                jn2 = 3*(na2-1) + j2
                new_fc(jn1,jn2,ixR1,ixR2) = fc%fc(jn1,jn2,iR1,iR2) * (weights1(i1)*weights2(i2))
              enddo
            enddo
          enddo
        enddo
      enddo
    enddo
    !
    deallocate(fc%yR2, fc%xR2, fc%FC, fc%xR1, fc%yR1, fc%n_R1)
    !> the yR list is populated until nxR(which), but the size can be larger.
    !> the values after nxR(which) are not even initialized (they are garbage).
    ALLOCATE(fc%yR2(3,nxR2))
    ALLOCATE(fc%xR2(3,nxR2))
    ALLOCATE(fc%yR1(3,maxval(nxR1),nxR2))
    ALLOCATE(fc%xR1(3,maxval(nxR1),nxR2))
    ALLOCATE(fc%FC(S%nat3,S%nat3,maxval(nxR1),nxR2))
    ALLOCATE(fc%n_R1(nxR2))
    fc%n_R1 = nxR1(:nxR2)
    fc%n_R2 = nxR2
    fc%nq = grid
    do ixR2 = 1, nxR2
      fc%yR2(:,ixR2) = yR2_list(:,ixR2)
      fc%yR1(:,:nxR1(ixR2),ixR2) = yR1_list(:,:nxR1(ixR2),ixR2)
      fc%FC(:,:,:nxR1(ixR2),ixR2) = new_fc(:,:,:nxR1(ixR2),ixR2)
    enddo
    call fc%cart(S, 1)
    call fc%cart(S, 2)
    !
    call print_message("end of centering  R1-R2 && R1+R2")
    deallocate(new_fc, yR2_list, yR1_list, nxR1)
  end subroutine
  !
  function iR_of(R, sc_grid) result(iR)
    integer, intent(in) :: R(3)
    integer, intent(in) :: sc_grid(3)
    !
    integer :: i, iR
    integer :: Rplus(3)
    !
    Rplus = R
    do i = 1, 3
      do while (Rplus(i) < 0)
        Rplus(i) = Rplus(i) + sc_grid(i)
      enddo
      do while (Rplus(i) >= sc_grid(i))
        Rplus(i) = Rplus(i) - sc_grid(i)
      enddo
    enddo
    !
    iR = v2index(Rplus, sc_grid)
  end function iR_of
  !
  INTEGER FUNCTION R_list_idx_int(NR, listR, R) RESULT(idx)
    IMPLICIT NONE
    INTEGER, INTENT(inout)  :: NR
    integer, INTENT(inout),POINTER :: listR(:,:)
    integer, INTENT(in)    :: R(3)
    !
    INTEGER :: i
    integer, POINTER :: tmpR(:,:)
    !
    IF(NR == 0)THEN
      ALLOCATE(listR(3,1))
      idx=1
      listR(:,1) = R
      NR = 1
      RETURN
    ENDIF
    !
    DO i = 1,NR
      IF(all(R-listR(:,i) == 0))THEN
        idx = i
        RETURN
      ENDIF
    ENDDO
    !
    tmpR => listR
    ALLOCATE(listR(3,NR+1))
    listr(1:3,1:NR) = tmpR(1:3,1:NR)
    DEALLOCATE(tmpR)
    NR = NR + 1
    idx = NR
    listR(1:3,idx)   = R
  END FUNCTION
  !
  subroutine inside_ws(R_list, r, nrws, rws, weights, ind_out)
    real(dp), intent(in) :: R_list(:,:)
    real(dp), intent(in) :: r(3)
    real(dp), intent(in) :: rws(:,:)
    !
    real(dp), allocatable, intent(out) :: weights(:)
    integer, allocatable, intent(out) :: ind_out(:)
    !
    real(dp), allocatable :: weights_(:)
    integer, allocatable :: ind_out_(:)
    integer :: i, nweights, nrws, nR
    real(dp) :: wg, wg_tot
    real(dp), external :: wsweight
    !
    nR = size(R_list, 2) / (nfar*2 + 1)**3
    allocate(weights_(size(R_list, 2)))
    allocate(ind_out_(size(R_list, 2)))
    wg_tot = 0._dp
    nweights = 0
    do i = 1, size(R_list, 2)
      wg = wsweight(r+R_list(:,i),rws,nrws)
      if (wg > 1e-8) then
        wg_tot = wg_tot + wg
        nweights = nweights + 1
        weights_(nweights) = wg
        ind_out_(nweights) = i
      endif
    enddo
    !
    wg_tot = wg_tot / REAL(nR, DP)
    !
    if (ABS(wg_tot-1)>1e-8) then
      print*, "wg_tot is", wg_tot
      call errore("inside_ws", "sum of weights is not 1", 1)
    endif
    allocate(weights(nweights), ind_out(nweights))
    weights = weights_(:nweights)
    ind_out = ind_out_(:nweights)
    deallocate(weights_, ind_out_)
  end subroutine
  !
  subroutine add_ind(ind_list, ind, nR, iR)
    integer, intent(inout) :: ind_list(:)
    integer, intent(in) :: ind
    integer, intent(inout) :: nR
    integer, intent(out) :: iR
    !
    if(ind_list(ind) == -1) then
      nR = nR + 1
      iR = nR
      ind_list(ind) = iR
    else
      iR = ind_list(ind)
    endif
  end subroutine
  !
  subroutine add_R(R_list, R, nR, iR)
    integer, intent(inout) :: R_list(:,:)
    integer, intent(in) :: R(3)
    integer, intent(inout) :: nR
    integer, intent(out) :: iR
    !
    integer :: i
    !
    do i = 1, nR
      if(all(R_list(:,i) == R)) then
        iR = i
        return
      endif
    enddo
    !
    nR = nR + 1
    iR = nR
    if(nR > size(R_list, 2)) call errore("add_R", "SAFE ALLOCATION is too short", 1)
    R_list(:,iR) = R
  end subroutine
  !
  function fc_sc2RR(grid, S, S_sc, fc)
    integer, intent(in) :: grid(3)
    type(ph_system_info), intent(in) :: S, S_sc
    real(dp), intent(in) :: FC(S_sc%nat3,S_sc%nat3)
    !
    real(dp) :: fc_sc2RR(S%nat3, S%nat3, product(grid), product(grid))
    integer :: sc_na1, sc_na2, j1, j2
    integer, dimension(S_sc%nat) :: map_R, map_nat
    !
    map_R = map_sc2uc(S, S_sc, grid, "R")
    map_nat = map_sc2uc(S, S_sc, grid, "nat")
    fc_sc2RR = 0._dp
    do sc_na1 = 1, S_sc%nat
      do sc_na2 = 1, S_sc%nat
        do j1 = 1, 3
          do j2 = 1, 3
            fc_sc2RR(j1+(map_nat(sc_na1)-1)*3, j2+(map_nat(sc_na2)-1)*3, map_R(sc_na1), map_R(sc_na2)) = &
              FC(j1+(sc_na1-1)*3, j2+(sc_na2-1)*3)
          enddo
        enddo
      enddo
    enddo
  end function
  !
  function fc_RR2sc(grid, S, S_sc, fc)
    integer, intent(in) :: grid(3)
    type(ph_system_info), intent(in) :: S, S_sc
    real(dp), intent(in) :: fc(S%nat3,S%nat3, product(grid), product(grid))
    !
    real(dp) :: fc_RR2sc(S_sc%nat3, S_sc%nat3)
    integer :: sc_na1, sc_na2, j1, j2
    integer, dimension(S_sc%nat) :: map_R, map_nat
    !
    map_R = map_sc2uc(S, S_sc, grid, "R")
    map_nat = map_sc2uc(S, S_sc, grid, "nat")
    fc_RR2sc = 0._dp
    do sc_na1 = 1, S_sc%nat
      do sc_na2 = 1, S_sc%nat
        do j1 = 1, 3
          do j2 = 1, 3
            fc_RR2sc(j1+(sc_na1-1)*3, j2+(sc_na2-1)*3) = &
              fc(j1+(map_nat(sc_na1)-1)*3, j2+(map_nat(sc_na2)-1)*3, map_R(sc_na1), map_R(sc_na2))
          enddo
        enddo
      enddo
    enddo
  end function
  !
  ! function fc_sc2RR_cmplx(grid, S, S_sc, fc)
  !   integer, intent(in) :: grid(3)
  !   type(ph_system_info), intent(in) :: S, S_sc
  !   complex(dp), intent(in) :: FC(S_sc%nat3,S_sc%nat3)
  !   !
  !   complex(dp) :: fc_sc2RR_cmplx(S%nat3, S%nat3, product(grid), product(grid))
  !   integer :: sc_na1, sc_na2, j1, j2
  !   integer, dimension(S_sc%nat) :: map_R, map_nat
  !   !
  !   map_R = map_sc2uc(S, S_sc, grid, "R")
  !   map_nat = map_sc2uc(S, S_sc, grid, "nat")
  !   fc_sc2RR_cmplx = 0._dp
  !   do sc_na1 = 1, S_sc%nat
  !     do sc_na2 = 1, S_sc%nat
  !       do j1 = 1, 3
  !         do j2 = 1, 3
  !           fc_sc2RR_cmplx(j1+(map_nat(sc_na1)-1)*3, j2+(map_nat(sc_na2)-1)*3, map_R(sc_na1), map_R(sc_na2)) = &
  !             FC(j1+(sc_na1-1)*3, j2+(sc_na2-1)*3)
  !         enddo
  !       enddo
  !     enddo
  !   enddo
  ! end function
  !
  ! function fc_uc2sc(S, S_sc, sc_grid, fc)
  !   TYPE(ph_system_info), intent(in) :: S, S_sc
  !   integer, intent(in) :: sc_grid(3)
  !   real(dp), intent(in) :: fc(S%nat3,S%nat3,PRODUCT(sc_grid))
  !   integer :: R1, R2, nR, j1, j2, jn1, jn2, na1, na2, na1_sc, na2_sc, R(3)
  !   real(dp) :: fc_uc2sc(S_sc%nat3, S_sc%nat3)
  !   integer :: atoms_sc(S%nat, product(sc_grid))
  !   !
  !   fc_uc2sc = 0._dp !> needed for inclusion defect
  !   nR = product(sc_grid)
  !   atoms_sc = map_uc2sc(S, S_sc, sc_grid)
  !   do R1 = 1, nR
  !     do R2 = 1, nR
  !       R = index2v(R1, sc_grid) - index2v(R2, sc_grid)
  !       do j1 = 1, 3
  !         if (R(j1) < 0) R(j1) = R(j1) + sc_grid(j1)
  !       enddo
  !       do na1 = 1, S%nat
  !         do na2 = 1, S%nat
  !           do j1 = 1, 3
  !             jn1 = j1 + 3*(na1-1)
  !             do j2 = 1, 3
  !               jn2 = j2 + 3*(na2-1)
  !               na1_sc = atoms_sc(na1, R1)
  !               na2_sc = atoms_sc(na2, R2)

  !               fc_uc2sc(j1 + 3*(na1_sc-1), j2 + 3*(na2_sc-1)) = &
  !                 fc(jn1, jn2, v2index(R, sc_grid))
  !             enddo
  !           enddo
  !         enddo
  !       enddo
  !     enddo
  !   enddo
  ! end function
  !
  function fc_uc2RR(fc)
    type(forceconst2_grid), intent(in) :: fc
    integer :: R1, R2, nR, j1, R(3)
    real(dp), allocatable :: fc_uc2RR(:,:,:,:)
    integer :: nat3
    !
    nR = product(fc%nq)
    nat3 = size(fc%fc, 1)
    allocate(fc_uc2RR(nat3, nat3, nR, nR))
    do R2 = 1, nR
      do R1 = 1, nR
        R = index2v(R1, fc%nq) - index2v(R2, fc%nq)
        do j1 = 1, 3
          if (R(j1) < 0) R(j1) = R(j1) + fc%nq(j1)
        enddo
        fc_uc2RR(:,:,R1,R2) = fc%fc(:,:,v2index(R, fc%nq))
      enddo
    enddo
  end function
  !
  SUBROUTINE r2q_1st_step(fc, xq)
    USE constants, ONLY : tpi
    IMPLICIT NONE
    !
    CLASS(forceconst2_sc),INTENT(inout) :: fc
    REAL(DP),INTENT(in) :: xq(3)
    !
    INTEGER :: R2, R1, nat3
    REAL(DP), allocatable :: varg(:), vcos(:), vsin(:)
    COMPLEX(DP), allocatable :: vphase(:)
    !
    nat3 = size(fc%FC, 1)
    if(allocated(fc%mix)) deallocate(fc%mix)
    !
    allocate(fc%mix(nat3, nat3, fc%n_R2))
    fc%mix = 0._dp
    !
    do R2 = 1, fc%n_R2
      allocate(varg(fc%n_R1(R2)), vcos(fc%n_R1(R2)), &
        vsin(fc%n_R1(R2)), vphase(fc%n_R1(R2)))
      FORALL(R1=1:fc%n_R1(R2)) varg(R1) =  tpi * &
        dot_product(xq, fc%xR1(:,R1,R2))
      !
      ! Pre-compute phase to use the vectorized MKL subroutines
#if defined(__INTEL) && defined(__HASVTRIG)
!dir$ message "Using MKL vectorized Sin and Cos implementation, if this does not compile, remove -D__HASVTRIG from Makefile"
      CALL vdCos(fc%n_R1(R2), varg, vcos)
      CALL vdSin(fc%n_R1(R2), varg, vsin)
#else
      vcos = DCOS(varg)
      vsin = DSIN(varg)
#endif
      vphase =  CMPLX( vcos, -vsin, kind=DP  )
      !
      do R1 = 1, fc%n_R1(R2)
        fc%mix(:,:,R2) = fc%mix(:,:,R2) + vphase(R1) * fc%FC(:,:,R1,R2)
      enddo
      !
      deallocate(varg, vcos, vsin, vphase)
    enddo
    !
  END SUBROUTINE
  !
  SUBROUTINE r2q_2nd_step(fc, xq, D)
    USE input_fc, ONLY : ph_system_info, forceconst2_grid
    USE constants, ONLY : tpi
    IMPLICIT NONE
    !
    CLASS(forceconst2_sc),INTENT(inout) :: fc
    REAL(DP),INTENT(in) :: xq(3)
    complex(dp), intent(out) :: D(size(fc%fc, 1), size(fc%fc, 1))
    !
    INTEGER :: i
    REAL(DP), dimension(fc%n_R2) :: varg, vcos, vsin
    COMPLEX(DP) :: vphase(fc%n_R2)
    !
    FORALL(i=1:fc%n_R2) varg(i) =  tpi * &
      dot_product(xq, fc%xR2(:,i))
    !
    ! Pre-compute phase to use the vectorized MKL subroutines
#if defined(__INTEL) && defined(__HASVTRIG)
!dir$ message "Using MKL vectorized Sin and Cos implementation, if this does not compile, remove -D__HASVTRIG from Makefile"
    CALL vdCos(fc%n_R2, varg, vcos)
    CALL vdSin(fc%n_R2, varg, vsin)
#else
    vcos = DCOS(varg)
    vsin = DSIN(varg)
#endif
    vphase =  CMPLX( vcos, vsin, kind=DP  )
    !
    D = 0._dp
    do i = 1, fc%n_R2
      D = D + vphase(i) * fc%mix(:,:,i)
    enddo
    !
  END SUBROUTINE
  !
  SUBROUTINE r2q_at_once(fc, xq1, xq2, D)
    USE input_fc, ONLY : ph_system_info, forceconst2_grid
    USE constants, ONLY : tpi
    IMPLICIT NONE
    !
    CLASS(forceconst2_sc), INTENT(in) :: fc
    REAL(DP),INTENT(in) :: xq1(3), xq2(3)
    complex(dp), intent(out) :: D(size(fc%fc, 1), size(fc%fc, 1))
    !
    INTEGER :: ir1, ir2
    REAL(DP), dimension(size(fc%fc,3),fc%n_R2) :: varg, vcos, vsin
    COMPLEX(DP) :: vphase(size(fc%fc,3),fc%n_R2)
    !
    do ir2 = 1, fc%n_R2
      do ir1 = 1, fc%n_R1(ir2)
        varg(ir1,ir2) = tpi * (-dot_product(xq1, fc%xR1(:,ir1,ir2)) + &
          dot_product(xq2, fc%xR2(:,ir2)))
      enddo
    enddo
    !
    vcos = DCOS(varg)
    vsin = DSIN(varg)
    vphase =  CMPLX( vcos, vsin, kind=DP  )
    !
    D = 0._dp
    do ir2 = 1, fc%n_R2
      do ir1 = 1, fc%n_R1(ir2)
        D = D + vphase(ir1,ir2) * fc%fc(:,:,ir1,ir2)
      enddo
    enddo
    !
  END SUBROUTINE
  !
  subroutine div_mass0_RR(S, grid, fc2RR)
    type(ph_system_info), intent(in) :: S
    integer, intent(in) :: grid(3)
    real(dp), intent(inout) :: fc2RR(:,:,:,:)
    !
    integer :: na1, na2, j1, j2, jn1, jn2
    integer :: iR1, iR2, nR
    !
    if(size(fc2RR, 1) /= S%nat3 .or. size(fc2RR, 2) /= S%nat3) &
      call errore('div_mass0_RR', 'RR atom dimensions do not match S', 1)
    !
    nR = product(grid)
    if(size(fc2RR, 3) /= nR .or. size(fc2RR, 4) /= nR) &
      call errore('div_mass0_RR', 'RR grid dimensions do not match grid', 1)
    !
    do iR2 = 1, nR
      do na2 = 1, S%nat
        do j2 = 1, 3
          jn2 = j2 + 3*(na2-1)
          do iR1 = 1, nR
            do na1 = 1, S%nat
              do j1 = 1, 3
                jn1 = j1 + 3*(na1-1)
                fc2RR(jn1, jn2, iR1, iR2) = fc2RR(jn1, jn2, iR1, iR2) * &
                  S%sqrtmm1(j1 + 3*(na1-1)) * S%sqrtmm1(j2 + 3*(na2-1))
              enddo
            enddo
          enddo
        enddo
      enddo
    enddo
    !
  end subroutine
  !
end module

program defectp
  use kinds, only: dp
  use ph_system, only: ph_system_info, aux_system
  use defect, only: main_defect, full_born_center
  use fc2_interpolate, only: forceconst2_grid, fc2_recenter, fftinterp_mat2
  use q_grids, only: q_grid, setup_grid, q_grid_copy
  use code_input, only: code_input_type, read_input
  use mpi_thermal, only: start_mpi, stop_mpi, ionode
  use input_fc, only: read_fc2, allocate_fc2_grid
  use thutils, only: contain, grid_vec_cart, v2index, cryst2cart, index2v, index2v_cart
  use quter_defect, only: forceconst2_sc, map_uc2sc, map_sc2uc, fc_sc2RR, fc_uc2RR, &
    div_mass0_RR
  use asr_def, only : impose_asr_def
  use quter_module, only: quter
  use dca, only: dca_selfnrg
  implicit none

  type(ph_system_info) :: S, Sd
  type(forceconst2_grid) :: fc2d, fc2_centered, fc2_periodic, fc2_treated
  type(forceconst2_sc) :: fc2_sc, fc2_sc_centered
  type(q_grid) :: in_grid, out_grid, sym_grid
  type(code_input_type) :: input
  integer :: n_add, new_it, isc
  integer, allocatable :: map(:,:), new_ityp(:), new_ityp0(:), R_map(:), at_map(:)
  real(dp), allocatable :: new_tau(:,:), DRR(:,:,:,:), new_tau0(:,:), new_fc0(:,:,:)
  integer :: sc_grid(3), i, R1, R2, na1, na2, j1, j2, nR, j, iq, isc1, isc2, jR, iR
  real(dp), allocatable :: interp_grid(:,:)
  complex(dp), allocatable :: Ds(:,:,:), matq(:,:,:,:,:)
  real(dp) :: tau(3)

  CALL start_mpi()
  !
  CALL READ_INPUT("DEF", input, out_grid, S, fc2_periodic)
  CALL fc2_recenter(S, fc2_periodic, fc2_centered, 2)
  !
  if(all(input%sc_grid == -1)) then
    sc_grid = fc2_periodic%nq
  else
    sc_grid = input%sc_grid
    if(ionode) print*, "Using sc_grid = ", input%sc_grid
  end if
  nR = product(sc_grid)

  !> Interpolation of the fc2 into the same supercell grid as the defect system
  call allocate_fc2_grid(nR, S%nat, fc2_treated)
  allocate(interp_grid(3,nR))
  allocate(Ds(S%nat3, S%nat3, nR))
  allocate(matq(3,3,S%nat,S%nat,nR))
  interp_grid = grid_vec_cart(sc_grid, S%bg)
  do iq = 1, nR
    interp_grid(:,iq) = interp_grid(:,iq) / sc_grid
    call fftinterp_mat2(interp_grid(:,iq), S, fc2_centered, Ds(:,:,iq))
    do concurrent( j1=1:3, j2=1:3, na1=1:S%nat, na2=1:S%nat)
      matq(j1,j2,na1,na2,iq) = Ds(j1 + 3*(na1-1), j2 + 3*(na2-1), iq)
    enddo
  enddo
  CALL quter(sc_grid(1), sc_grid(2), sc_grid(3), S%nat, S%tau, S%at, S%bg, matq, interp_grid, fc2_treated, 0)

  !> Construction of Symmetric Supercell Force Constants in SC format 
  CALL read_fc2(input%file_mat3, Sd, fc2d)
  fc2d%fc(:,:,1) = (fc2d%fc(:,:,1) + transpose(fc2d%fc(:,:,1))) / 2
  CALL aux_system(Sd)
  !
  !> Three cases: 1) Vacancy, 2) Inclusion, 3) Substitution
  n_add = Sd%nat - nR*S%nat
  if (n_add < 0) then !> VACANCY ------------------------------------------
    fc2_sc%def_type = "vacancy"
    allocate(map(S%nat, nR))
    map = map_uc2sc(S, Sd, sc_grid)
    allocate(new_tau(3,nR*S%nat))
    allocate(new_ityp(nR*S%nat))
    allocate(DRR(S%nat3, S%nat3, nR, nR))
    new_tau(:,:Sd%nat) = Sd%tau
    new_ityp(:Sd%nat) = Sd%ityp
    Sd%atm(Sd%ntyp+1) = "void"
    Sd%amass(Sd%ntyp+1) = 1._dp
    DRR = 0._dp
    do concurrent(j1=1:3, j2=1:3, na1=1:S%nat, na2=1:S%nat, R1=1:nR, R2=1:nR, map(na1,R1) /= -1 .and. map(na2,R2) /= -1)
      DRR(j1+3*(na1-1), j2+3*(na2-1), R1, R2) = fc2d%fc(j1 + 3*(map(na1,R1)-1), j2 + 3*(map(na2,R2)-1), 1)
    enddo
    !
    new_it = Sd%nat + 1
    do i = 1,S%nat
      do iR=1, nR
        if(map(i,iR)/=-1) cycle
        tau = index2v_cart(iR, sc_grid, S%at) + S%tau(:,i)
        tau = cryst2cart(tau, S%bg, -1)
        tau = tau / sc_grid
        new_tau(:,new_it) = cryst2cart(tau, S%at, 1)
        new_ityp(new_it) = Sd%ntyp+1
        new_it = new_it + 1
      enddo
    enddo
    call move_alloc(new_tau, Sd%tau)
    call move_alloc(new_ityp, Sd%ityp)
    Sd%nat = nR*S%nat
    deallocate(map)
    if(allocated(Sd%sqrtmm1)) deallocate(Sd%sqrtmm1)
    call aux_system(Sd)
  elseif (n_add > 0) then !> INCLUSION ------------------------------------
    fc2_sc%def_type = "inclusion"
    !
    R_map = map_sc2uc(S, Sd, sc_grid, "R")
    at_map = map_sc2uc(S, Sd, sc_grid, "nat")
    S%lrigid = .false. ! TODO: zeu
    allocate(new_tau0 (3,S%nat + n_add))
    allocate(new_ityp0(S%nat + n_add))
    new_tau0(:,:S%nat) = S%tau
    new_ityp0(:S%nat) = S%ityp
    allocate(new_tau (3,(S%nat + n_add)*nR))
    allocate(new_ityp((S%nat + n_add)*nR))
    new_tau(:,:Sd%nat) = Sd%tau
    new_ityp(:Sd%nat) = Sd%ityp
    S%atm(S%ntyp+1) = "void"
    Sd%atm(Sd%ntyp+1) = "void"
    S%amass(S%ntyp+1) = 1._dp
    Sd%amass(Sd%ntyp+1) = 1._dp
    !
    i = 0
    do concurrent(isc=1:Sd%nat, R_map(isc) == -1)
      i = i + 1
      tau = cryst2cart(Sd%tau(:,isc), S%bg, -1) * sc_grid
      !
      new_ityp0(S%nat + i) = S%ntyp+1
      iR = v2index(INT(tau), sc_grid)
      R_map(isc) = iR
      at_map(isc) = S%nat + i
      new_tau0(:,S%nat + i) = cryst2cart( &
        (tau - index2v(iR, sc_grid)), S%at, 1)
      j = 0
      do jR = 1, nR
        if (iR == jR) cycle
        j = j + 1
        new_ityp(Sd%nat + (i-1)*nR + j) = Sd%ntyp+1
        new_tau(:,Sd%nat + (i-1)*nR + j) = cryst2cart( &
          (index2v(jR, sc_grid) + tau - index2v(iR, sc_grid)) / sc_grid, S%at, 1)
      enddo
    enddo
    !
    call move_alloc(new_tau0, S%tau)
    call move_alloc(new_tau, Sd%tau)
    call move_alloc(new_ityp0, S%ityp)
    call move_alloc(new_ityp, Sd%ityp)
    !
    allocate(DRR(S%nat3+n_add*3, S%nat3+n_add*3, nR, nR))
    allocate(new_fc0(S%nat3+n_add*3, S%nat3+n_add*3, nR))
    !
    DRR = 0._dp
    do concurrent(j1=1:3, j2=1:3, isc1=1:Sd%nat, isc2=1:Sd%nat)
      DRR(j1 + 3*(at_map(isc1)-1), j2 + 3*(at_map(isc2)-1), &
        R_map(isc1), R_map(isc2)) = &
        fc2d%fc(j1 + 3*(isc1-1), j2 + 3*(isc2-1), 1)
    enddo
    !
    new_fc0 = 0._dp
    new_fc0(:S%nat3, :S%nat3, :) = fc2_treated%fc
    call move_alloc(new_fc0, fc2_treated%fc)
    !
    allocate(new_fc0(S%nat3 + n_add*3, S%nat3 + n_add*3, size(fc2_centered%fc,3)))
    new_fc0 = 0._dp
    new_fc0(:S%nat3, :S%nat3, :) = fc2_centered%fc
    call move_alloc(new_fc0, fc2_centered%fc)
    !
    S%nat = S%nat + n_add
    Sd%nat = Sd%nat + (nR-1) * n_add
    S%ntyp = S%ntyp +1
    Sd%ntyp = Sd%ntyp +1
    !
    if(allocated(S%sqrtmm1)) deallocate(S%sqrtmm1)
    if(allocated(Sd%sqrtmm1)) deallocate(Sd%sqrtmm1)
    call aux_system(S)
    call aux_system(Sd)
  else
    fc2_sc%def_type = "substitution"
    allocate(DRR(S%nat3, S%nat3, nR, nR))
    DRR = fc_sc2RR(sc_grid, S, Sd, fc2d%fc)
  endif ! ---------------------------------------------------------------------------------------
  !> END OF vacancy/inclusion/substitution cases

  call div_mass0_RR(S, sc_grid, DRR)
  CALL fc2_sc%allocate(S, Sd, sc_grid)
  fc2_sc%eps = 1._dp - Sd%amass(Sd%ityp(fc2_sc%defects(3,1))) / S%amass(S%ityp(fc2_sc%defects(1,1)))
  fc2_sc%fc = DRR - fc_uc2RR(fc2_treated)
  deallocate(DRR)
  !
  if (contain(input%mode, '1b') .or. contain(input%mode, 'fb')) then
    call fc2_sc_centered%allocate(S, Sd, sc_grid)
    fc2_sc_centered%fc = fc2_sc%fc
    call fc2_sc_centered%center(sc_grid, S)
    call impose_asr_def(S, fc2_sc_centered, input%asr3)
    fc2_sc_centered%eps = fc2_sc%eps
  endif
  !
  CALL setup_grid(input%grid_type_in, S%bg, input%nk_in(1), &
    input%nk_in(2), input%nk_in(3),&
    in_grid, scatter=.false., xq0=input%xk0_in)
  !
  call q_grid_copy(in_grid, sym_grid)
  call sym_grid%symmetrize(S)
  !
  if(contain(input%mode, '1b')) &
    call main_defect(S, fc2_centered, fc2_sc_centered, in_grid, sym_grid, out_grid, input)
  if(contain(input%mode, 'fb')) then
    call full_born_center(S, input, fc2_centered, fc2_sc_centered, in_grid, sym_grid, out_grid)
  endif
  if(contain(input%mode, 'dca')) &
    call dca_selfnrg(S, Sd, input, fc2_centered, fc2_sc, out_grid)
  CALL stop_mpi()
end program

!
! Copyright (C) 2001 PWSCF group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!-----------------------------------------------------------------------
MODULE d3_init_module
!-----------------------------------------------------------------------
CONTAINS
!-----------------------------------------------------------------------
SUBROUTINE d3_init
  !-----------------------------------------------------------------------
  !
  USE kinds,         ONLY : DP
  USE constants,     ONLY : eps8, degspin, pi
  USE io_global,     ONLY : stdout
  USE mp_pools,      ONLY : inter_pool_comm
  USE mp_world,      ONLY : world_comm
  USE mp,            ONLY : mp_max, mp_min
  USE ions_base,     ONLY : ntyp => nsp
  USE gvect,         ONLY : ngm, g, ecutrho
  USE cell_base,     ONLY : tpiba2, omega
  USE mp_bands,      ONLY : intra_bgrp_comm
  USE vloc_mod,      ONLY : vloc_of_g, init_tab_vloc
  USE Coul_cut_2D,   ONLY : do_cutoff_2D
  USE uspp,          ONLY : nlcc_any
  USE d3com,         ONLY : d3v, d3c
  USE mp,            ONLY : mp_barrier
  USE kplus3q,       ONLY : write_igkq_d3, nksq, kplusq, tot_nks, nbnd_max
  USE pwcom,         ONLY : lsda, ef
  USE control_lr,    ONLY : alpha_pv, nbnd_occ
  USE klist,         ONLY : lgauss, nelec
  USE wvfct,         ONLY : et, nbnd
  USE d3_debug,      ONLY : dbg_full_bands

  IMPLICIT NONE
  ! local vars:
  INTEGER :: ik, nt, ig, ierr
  INTEGER :: iq, ibnd, ipol
  REAL(DP) :: qmax
  REAL(DP),ALLOCATABLE :: qg(:)
  !
  CHARACTER(len=7),PARAMETER :: sub = 'd3_init'
  !
  ! ==============================================================================================
  ! Compute the number of occupated bands for each k point
  !
  CALL start_clock('d3_init')
  !
  IF(ALLOCATED(nbnd_occ))  DEALLOCATE(nbnd_occ)
  !
  CALL setup_nbnd_occ()
  !
  IF(dbg_full_bands)THEN
    WRITE(stdout,*) "WARNING!",&
                    "Solving the Sternheimer equation with all empty bands."
    nbnd_occ(:) = nbnd
  ENDIF
  !
  IF(lgauss)THEN
    nbnd_max = nbnd
  ELSE
    nbnd_max = NINT(nelec/degspin)
  ENDIF
  !
  CALL setup_alpha_pv()
  !
  WRITE(stdout,'(5x,"alpha_pv:",1f12.4)') alpha_pv
  !
  ! ===========================================================================================
  !
  ! NOTE: allocation has to be done in advance, or in the following loop pointers
  !       could point to yet-unallocated arrays
  ALLOCATE(d3v(-3:3))
  ALLOCATE(d3c(-3:3))
  !
  DO iq = -3,3
    NULLIFY(d3v(iq)%loc)
    NULLIFY(d3c(iq)%drc)
    IF (kplusq(iq)%lstored) THEN
      ALLOCATE(d3v(iq)%loc(ngm, ntyp))
      d3v(iq)%loc = 0._dp
      IF ( nlcc_any ) THEN
        ALLOCATE(d3c(iq)%drc(ngm, ntyp))
        d3c(iq)%drc = 0._dp
      ENDIF
    ENDIF
  ENDDO
  !
  ! Make sure that the interpolation table of the local potential
  ! is large enough for all the |q+G| we are going to need
  qmax = 0._dp
  DO iq = -3,3
    IF (kplusq(iq)%lstored) &
      qmax = MAX(qmax, SQRT(tpiba2*SUM(kplusq(iq)%xq**2)))
  ENDDO
  qmax = qmax + SQRT(ecutrho)
  CALL init_tab_vloc(qmax, do_cutoff_2D, omega, intra_bgrp_comm, ierr)
  IF ( ierr == 1 ) THEN
     CALL errore(sub, 'Coulomb or GTH PPs incompatible with 2D cutoff &
             & (see upflib/vloc_mod.f90)', ierr)
  ELSE IF ( ierr == -1 ) THEN
     CALL infomsg(sub, 'Interpolation table for Vloc re-allocated')
  END IF
  !
  ALLOCATE(qg(ngm))
  DO iq = -3,3
    IF (kplusq(iq)%lstored) THEN
      !
      IF ( nlcc_any ) CALL set_drhoc(kplusq(iq)%xq, d3c(iq)%drc)
      !
      ! Fourier transform of the local potential at q+G
      DO ig = 1, ngm
        qg(ig) = SUM( (kplusq(iq)%xq(:)+g(:,ig))**2 )
      ENDDO
      DO nt = 1, ntyp
        CALL vloc_of_g(nt, ngm, qg, tpiba2, do_cutoff_2D, omega, d3v(iq)%loc(:,nt))
      END DO
      !
    ELSE
      !
      IF(.not. ASSOCIATED(d3v(kplusq(iq)%copy_of)%loc)) &
        CALL errore('d3_init', 'wrong order of init', 1)
      d3v(iq)%loc => d3v(kplusq(iq)%copy_of)%loc
      d3c(iq)%drc => d3c(kplusq(iq)%copy_of)%drc
      !
    ENDIF
  ENDDO
  DEALLOCATE(qg)
  !
  ! END: code imported from phq_init.
  !
  ! Writes to file the plane-wave ordering of each k (including k+q_x) point.
  !
  IF(nksq<=0) CALL errore('d3_init', 'nksq is zero: are you using more pools than k-points?', 1)
  !
  ! FIXME: The next subroutine compute the k+q+G lists for all q and k points,
  ! this has already been done somewhere during the nscf calculation
  ! hence doing it again here is in principle dangerous (different sort would
  ! cause wrong results)
  CALL write_igkq_d3()
  !
  CALL mp_barrier(world_comm)
  !
  CALL stop_clock('d3_init')
  !
  RETURN
  !
  !-----------------------------------------------------------------------
END SUBROUTINE d3_init
!-----------------------------------------------------------------------
!
!-----------------------------------------------------------------------
END MODULE d3_init_module
!-----------------------------------------------------------------------

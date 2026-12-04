!/ ------------------------------------------------------------------- /
!> @file w3kokkos_ulevmd.F90
!> @brief ww3-gpu wiring unit ulev (PATCH.md section 46): W3ULEV on the
!>        resident VA, avoiding a whole-spectrum host copy on water-level
!>        update steps.
!>
!> Binds ww_ulev_va of kokkos/src/fortran_iface/ulev_c.hpp of
!> h0ffmann/ww3-gpu. Covers W3ULEV (w3updtmd.F90:2066-2614) under W3_SHRD
!> and W3_MPI with W3_DIST; refuses W3_PDLIB, W3_REF1, W3_TIDE, W3_SETUP,
!> and trace/test switches W3_S, W3_T, W3_T2, W3_T3. Opt-in:
!> WW_KOKKOS_ULEV=1; WW_KOKKOS_ALL does not turn it on.
!>
!> SPDX-License-Identifier: LGPL-3.0-or-later
!/ ------------------------------------------------------------------- /
MODULE W3KOKKOS_ULEVMD
  USE ISO_C_BINDING, ONLY: C_INT, C_FLOAT
  USE W3KOKKOSMD, ONLY: KOKKOS_PART, W3KOKKOS_REGISTER
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: KOKKOS_ULEV, W3KOKKOS_ULEV, W3KOKKOS_ULEV_SETUP
  !
  INTEGER, PARAMETER :: NIPAR = 14
  INTEGER, PARAMETER :: NRPAR = 3
  !
  !> WW_KOKKOS_ULEV=1 on a supported build.
  LOGICAL :: KOKKOS_ULEV = .FALSE.
  !
  INTERFACE
    INTEGER(C_INT) FUNCTION WW_ULEV_VA ( IGRID, IPAR, NIPAR_IN, RPAR,   &
         NRPAR_IN, TLEV, TLN, VA, NSPEC, NSEALM, MAPSF, MAPSTA, MAPST2, &
         ZB, WLEV, WLV, DW, WN, CG, UST, SIG, DSIP, MAPWN, EWN1, ECG1,  &
         NK_ERR ) BIND(C, NAME='ww_ulev_va')
      IMPORT :: C_INT, C_FLOAT
      INTEGER(C_INT), VALUE         :: IGRID, NIPAR_IN, NRPAR_IN,       &
                                       NSPEC, NSEALM
      INTEGER(C_INT), INTENT(IN)    :: IPAR(*), TLN(*), MAPSF(*),       &
                                       MAPWN(*)
      REAL(C_FLOAT),  INTENT(IN)    :: RPAR(*), ZB(*), WLEV(*), SIG(*), &
                                       DSIP(*), EWN1(*), ECG1(*)
      INTEGER(C_INT), INTENT(INOUT) :: TLEV(*), MAPSTA(*), MAPST2(*)
      REAL(C_FLOAT),  INTENT(INOUT) :: VA(*), WLV(*), DW(*), WN(*),     &
                                       CG(*), UST(*)
      INTEGER(C_INT), INTENT(OUT)   :: NK_ERR
    END FUNCTION WW_ULEV_VA
  END INTERFACE
  !
CONTAINS
  !/ ------------------------------------------------------------------- /
  SUBROUTINE W3KOKKOS_ULEV_SETUP ( IMOD )
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: IMOD
    LOGICAL             :: OK
    IF ( IMOD < 1 ) RETURN
    OK = .FALSE.
#if defined(W3_SHRD) || (defined(W3_MPI) && defined(W3_DIST))
    OK = .TRUE.
#endif
#if defined(W3_PDLIB) || defined(W3_REF1) || defined(W3_TIDE) || defined(W3_SETUP) || defined(W3_S) || defined(W3_T) || defined(W3_T2) || defined(W3_T3)
    OK = .FALSE.
#endif
    KOKKOS_ULEV = KOKKOS_PART ( 'ULEV', OK )
    CALL W3KOKKOS_REGISTER ( 'ULEV', KOKKOS_ULEV )
  END SUBROUTINE W3KOKKOS_ULEV_SETUP
  !/ ------------------------------------------------------------------- /
  SUBROUTINE W3KOKKOS_ULEV ( )
    USE W3GDATMD, ONLY: IGRID, NK, NTH, NSPEC, NX, NY, NSEA, GTYPE,     &
         DMIN, FACHFA, MAPSF, MAPSTA, MAPST2, ZB, SIG, DSIP, MAPWN
    USE W3ADATMD, ONLY: DW, WN, CG, NSEALM
    USE W3WDATMD, ONLY: TLEV, WLV, UST, VA
    USE W3IDATMD, ONLY: TLN, WLEV
    USE W3ODATMD, ONLY: IAPROC, NAPROC, NAPERR, NDSE
    USE W3DISPMD, ONLY: NAR1D, N1MAX, EWN1, ECG1, DSIE
    USE W3SERVMD, ONLY: EXTCDE
!$  USE OMP_LIB, ONLY: OMP_IN_PARALLEL
    IMPLICIT NONE
    INTEGER(C_INT) :: IPAR(NIPAR), IERR, NK_ERR
    REAL(C_FLOAT)  :: RPAR(NRPAR)
    !
!$  IF ( OMP_IN_PARALLEL() ) THEN
!$    WRITE (NDSE,'(A)') '*** WAVEWATCH III ERROR IN W3KOKKOS_ULEVMD : '// &
!$         'VA SYNC CALLED INSIDE AN OPENMP PARALLEL REGION'
!$    CALL EXTCDE ( 1 )
!$  END IF
    !
    IF ( SIZE(WN,1).NE.NK+2 .OR. SIZE(CG,1).NE.NK+2 .OR.                &
         SIZE(WN,2).NE.NSEA+1 .OR. SIZE(CG,2).NE.NSEA+1 .OR.            &
         SIZE(DW).NE.NSEA+1 .OR. SIZE(WLV).NE.NSEA .OR.                 &
         SIZE(MAPSTA,1).NE.NY .OR. SIZE(MAPSTA,2).NE.NX .OR.            &
         SIZE(MAPST2,1).NE.NY .OR. SIZE(MAPST2,2).NE.NX .OR.            &
         SIZE(WLEV,1).NE.NX .OR. SIZE(WLEV,2).NE.NY .OR.                &
         SIZE(SIG).NE.NK+2 .OR. SIZE(DSIP).NE.NK+2 .OR.                 &
         SIZE(MAPWN).LT.NSPEC+NTH ) THEN
      WRITE (NDSE,'(A)') '*** WAVEWATCH III ERROR IN W3KOKKOS_ULEVMD : '// &
           'AN ARRAY W3ULEV READS HAS AN UNEXPECTED SHAPE'
      CALL EXTCDE ( 1 )
    END IF
    !
    IPAR(1)  = NK
    IPAR(2)  = NTH
    IPAR(3)  = NSPEC
    IPAR(4)  = NX
    IPAR(5)  = NY
    IPAR(6)  = NSEA
    IPAR(7)  = SIZE(MAPSF, 1)
    IPAR(8)  = UBOUND(VA, 2)
    IPAR(9)  = UBOUND(UST, 1)
    IPAR(10) = IAPROC
    IPAR(11) = NAPROC
    IPAR(12) = GTYPE
    IPAR(13) = N1MAX
    IPAR(14) = NAR1D
    RPAR(1)  = DMIN
    RPAR(2)  = FACHFA
    RPAR(3)  = DSIE
    NK_ERR   = 0_C_INT
    !
    IERR = WW_ULEV_VA ( INT(IGRID, C_INT), IPAR, INT(NIPAR, C_INT),     &
         RPAR, INT(NRPAR, C_INT), TLEV, TLN, VA, INT(SIZE(VA, 1), C_INT), &
         INT(UBOUND(VA, 2), C_INT), MAPSF, MAPSTA, MAPST2, ZB, WLEV,    &
         WLV, DW(0:NSEA), WN(0:NK+1,0:NSEA), CG(0:NK+1,0:NSEA),         &
         UST(0:UBOUND(UST,1)), SIG(0:NK+1), DSIP(0:NK+1),               &
         MAPWN(1:NSPEC+NTH), EWN1(0:NAR1D), ECG1(0:NAR1D), NK_ERR )
    IF ( IERR /= 0_C_INT ) THEN
      WRITE (NDSE,'(A,I0)') '*** WAVEWATCH III ERROR IN W3KOKKOS_ULEVMD : '// &
           'KOKKOS W3ULEV FAILED, CODE ', IERR
      CALL EXTCDE ( 1 )
    END IF
    IF ( NK_ERR /= 0_C_INT ) THEN
      IF ( IAPROC .EQ. NAPERR ) WRITE (NDSE, 1000)
      CALL EXTCDE ( 1 )
    END IF
    !
1000 FORMAT (/' *** ERROR W3ULEV *** '/                                 &
              '     NUMBER OF FREQUENCIES TOO SMALL (< 2)'/)
  END SUBROUTINE W3KOKKOS_ULEV
END MODULE W3KOKKOS_ULEVMD

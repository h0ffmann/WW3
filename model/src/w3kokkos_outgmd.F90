!/ ------------------------------------------------------------------- /
!> @file w3kokkos_outgmd.F90
!> @brief ww3-gpu wiring unit outg (WFIP-0005 unit 5): W3OUTG's integrals on
!>        the device copy of VA.
!>
!> Binds kokkos/src/fortran_iface/outg_c.hpp of h0ffmann/ww3-gpu; PATCH.md
!> section 15 there is the caller side. Nothing is computed here but the packing
!> of what W3OUTG (w3iogomd.F90) reads. W3KOKKOS_OUTG replaces CALL W3OUTG
!> (VA, FLPFLD, FLOUTG, FLOUTG2) of W3WAVE section 4.b: the Kokkos translation
!> (iogo_w3outg.hpp) reads the resident VA, so a field-output time copies no
!> VA to the host for it. The partition fields of section 6 (FLPART) come
!> from W3CPRT's table (ICPRT, DTPRT) through ww_outg_part, which reads no
!> VA (PATCH.md section 27). When a field the translation leaves to the
!> Fortran is requested, CALC_U3STOKES (FLOLOC(6,8), (6,12)), SKEWNESS
!> (FLOLOC(8,7:9)) or CALC_WBT (FLOLOC(2,17)), or a requested 3-D field is not
!> allocated, it calls the Fortran W3OUTG whole, after a host read of VA.
!> That call goes through KOKKOS_FALLBACK (PATCH.md sections 24 and 31): it
!> stops under WW_KOKKOS_STRICT=1, otherwise it counts one OUTG call left on
!> the Fortran in the line the shim prints at exit.
!> Opt-in: WW_KOKKOS_OUTG=1; WW_KOKKOS_ALL does not turn it on.
!>
!> SPDX-License-Identifier: LGPL-3.0-or-later
!/ ------------------------------------------------------------------- /
MODULE W3KOKKOS_OUTGMD
  USE ISO_C_BINDING, ONLY: C_INT, C_FLOAT, C_PTR, C_LOC, C_NULL_PTR,   &
       C_NULL_CHAR
  USE W3KOKKOSMD, ONLY: KOKKOS_PART, W3KOKKOS_REGISTER, KOKKOS_FALLBACK, &
       WW_KOKKOS_FALLBACK_SLOT
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: KOKKOS_OUTG, W3KOKKOS_OUTG, W3KOKKOS_OUTG_SETUP
  !
  !> WW_KOKKOS_OUTG=1 on a build the translation covers (W3KOKKOS_OUTG_SETUP).
  LOGICAL :: KOKKOS_OUTG = .FALSE.
  !
  !> outg_c.hpp: WW_OUTG_NIPAR, WW_OUTG_NRPAR, WW_OUTG_NFIELD, WW_OUTG_N1D.
  INTEGER, PARAMETER :: NIPAR = 27, NRPAR = 10, NFIELD = 46, N1D = 40
  !> outg_c.hpp: WW_OUTGP_NIPAR, WW_OUTGP_NRPAR, WW_OUTGP_NFIELD.
  INTEGER, PARAMETER :: NIPARP = 13, NRPARP = 2, NFIELDP = 17
  !
  INTERFACE
    INTEGER(C_INT) FUNCTION WW_OUTG_VA ( IGRID, IPAR, NIPAR, RPAR,      &
         NRPAR, FLOGRD, FLOGR2, FLOGRR, VA, NSPEC, NSEALM, CG, WN, DW,  &
         SIG, DDEN, DSII, ECOS, ESIN, EC2, ES2, ESC, MAPSF, MAPSTA,     &
         FIELDS, NFIELDS ) BIND(C, NAME='ww_outg_va')
      IMPORT :: C_INT, C_FLOAT, C_PTR
      INTEGER(C_INT), VALUE        :: IGRID, NIPAR, NRPAR, NSPEC,       &
           NSEALM, NFIELDS
      INTEGER(C_INT), INTENT(IN)   :: IPAR(*), FLOGRD(*), FLOGR2(*),    &
           FLOGRR(*), MAPSF(*), MAPSTA(*)
      REAL(C_FLOAT), INTENT(IN)    :: RPAR(*), CG(*), WN(*), DW(*),     &
           SIG(*), DDEN(*), DSII(*), ECOS(*), ESIN(*), EC2(*), ES2(*),  &
           ESC(*)
      REAL(C_FLOAT), INTENT(INOUT) :: VA(*)
      TYPE(C_PTR), INTENT(IN)      :: FIELDS(*)
    END FUNCTION WW_OUTG_VA
    INTEGER(C_INT) FUNCTION WW_OUTG_PART ( IPAR, NIPAR, RPAR, NRPAR,    &
         FLOGRD, FLOGR2, MAPSF, MAPSTA, ICPRT, DTPRT, FIELDS, NFIELDS ) &
         BIND(C, NAME='ww_outg_part')
      IMPORT :: C_INT, C_FLOAT, C_PTR
      INTEGER(C_INT), VALUE        :: NIPAR, NRPAR, NFIELDS
      INTEGER(C_INT), INTENT(IN)   :: IPAR(*), FLOGRD(*), FLOGR2(*),    &
           MAPSF(*), MAPSTA(*), ICPRT(*)
      REAL(C_FLOAT), INTENT(IN)    :: RPAR(*), DTPRT(*)
      TYPE(C_PTR), INTENT(IN)      :: FIELDS(*)
    END FUNCTION WW_OUTG_PART
  END INTERFACE
  !
CONTAINS
  !/ ------------------------------------------------------------------- /
  !> The flag. The translation covers W3OUTG as W3_SHRD compiles it, with or
  !> without W3_OMPG, and W3_MPI with W3_DIST (not W3_PDLIB). The local JSEA
  !> to global ISEA map is the same INIT_GET_ISEA map used by the Fortran.
  !> IG1, O8, O9 and T still have statements this translation does not hold.
  SUBROUTINE W3KOKKOS_OUTG_SETUP ( IMOD )
    IMPLICIT NONE
    INTEGER, INTENT(IN)     :: IMOD
    LOGICAL                 :: OK
    INTEGER(C_INT)          :: SLOT
    IF ( IMOD < 1 ) RETURN
    OK = .FALSE.
#if defined(W3_SHRD) || (defined(W3_MPI) && defined(W3_DIST))
    OK = .TRUE.
#endif
#if defined(W3_MPI) && !defined(W3_DIST)
    OK = .FALSE.
#endif
#if defined(W3_IG1) || defined(W3_O8) || defined(W3_O9) || defined(W3_T) || defined(W3_PDLIB)
    OK = .FALSE.
#endif
    KOKKOS_OUTG = KOKKOS_PART ( 'OUTG', OK )
    CALL W3KOKKOS_REGISTER ( 'OUTG', KOKKOS_OUTG )
    ! The counter made here, so the line at exit shows OUTG=0 when no output
    ! time fell back.
    IF ( KOKKOS_OUTG ) SLOT = WW_KOKKOS_FALLBACK_SLOT ( 'OUTG'//C_NULL_CHAR )
  END SUBROUTINE W3KOKKOS_OUTG_SETUP
  !/ ------------------------------------------------------------------- /
  !> CALL W3OUTG ( VA, FLPART, FLOUTG, FLOUTG2 ) of W3WAVE, on Kokkos when the
  !> requested fields allow it, else the Fortran W3OUTG after a host read of VA.
  SUBROUTINE W3KOKKOS_OUTG ( FLPART, FLOUTG, FLOUTG2 )
    USE W3GDATMD, ONLY: NK, NTH, NSEAL, DTH, XFR, FTE, FTWL, FTTR,      &
         STEXU, STEYU, STEDU, E3DF, P2MSF, SIG, DDEN, DSII, ECOS, ESIN, &
         EC2, ES2, ESC, MAPSF, MAPSTA, IGRID
    USE W3WDATMD, ONLY: VA
    USE W3ADATMD, ONLY: CG, WN, DW, HS, WLM, T02, T0M1, T01, FP0, THM,  &
         THS, THP0, HSIG, QKK, QP, WBT, STMAXE, STMAXD, HCMAXE, HMAXE,  &
         HCMAXD, HMAXD, ABA, ABD, UBA, UBD, SXX, SYY, SXY, USSX, USSY,  &
         TUSX, TUSY, MSSX, MSSY, MSSD, MSCX, MSCY, MSCD, PRMS, TPMS,    &
         BHD, CGE, EF, TH1M, STH1M, TH2M, STH2M, P2SMS, PHS, PTP, PLP,  &
         PDIR, PSI, PWS, PTHP0, PQP, PPE, PGW, PSW, PTM1, PT1, PT2, PEP, &
         PWST, PNR
    USE W3ODATMD, ONLY: UNDEF, WSCUT, FLOGRD, FLOGR2, FLOGRR, NOGRP,    &
         NGRPP, NDSE, NOSWLL, ICPRT, DTPRT, DIMP, IAPROC, NAPROC
    USE W3IORSMD, ONLY: OARST
    USE W3IOGOMD, ONLY: W3OUTG
    USE W3KOKKOS_RESIDENTMD, ONLY: W3KOKKOS_VA_HOST_READ
    USE W3SERVMD, ONLY: EXTCDE
    IMPLICIT NONE
    LOGICAL, INTENT(IN)     :: FLPART, FLOUTG, FLOUTG2
    LOGICAL                 :: FLOLOC(NOGRP,NGRPP), FORT
    INTEGER                 :: I, J, K
    INTEGER(C_INT)          :: IPAR(NIPAR), IERR
    INTEGER(C_INT)          :: LGRD(NOGRP*NGRPP), LGR2(NOGRP*NGRPP),    &
         LGRR(NOGRP*NGRPP)
    REAL(C_FLOAT)           :: RPAR(NRPAR)
    TYPE(C_PTR)             :: FPTR(NFIELD), PPTR(NFIELDP)
    INTEGER(C_INT)          :: IPARP(NIPARP)
    REAL(C_FLOAT)           :: RPARP(NRPARP)
    !
    ! W3OUTG's FLOLOC (w3iogomd.F90:1381-1386).
    DO I=1, NOGRP
      DO J=1, NGRPP
        FLOLOC(I,J) = (FLOUTG.AND.FLOGRD(I,J)).OR.(FLOUTG2.AND.FLOGR2(I,J))
      END DO
    END DO
    FORT = FLOLOC(6,8) .OR. FLOLOC(6,12) .OR. FLOLOC(8,7)               &
         .OR. FLOLOC(8,8) .OR. FLOLOC(8,9) .OR. FLOLOC(2,17)
    DO K=1, 5
      FORT = FORT .OR. ( FLOLOC(3,K) .AND. E3DF(1,K).LE.0 )
    END DO
    FORT = FORT .OR. ( FLOLOC(6,9) .AND. P2MSF(1).LE.0 )
    IF ( FORT ) THEN
      IF ( FLOLOC(6,8) .OR. FLOLOC(6,12) ) THEN
        CALL KOKKOS_FALLBACK ( 'OUTG', 'A U3 STOKES FIELD IS REQUESTED '// &
             '(FLOLOC(6,8) OR (6,12), CALC_U3STOKES), WHICH THE '//         &
             'TRANSLATION LEAVES TO THE FORTRAN W3OUTG' )
      ELSE IF ( FLOLOC(8,7) .OR. FLOLOC(8,8) .OR. FLOLOC(8,9) ) THEN
        CALL KOKKOS_FALLBACK ( 'OUTG', 'A SKEWNESS FIELD IS REQUESTED '//  &
             '(FLOLOC(8,7:9), SKEWNESS), WHICH THE TRANSLATION LEAVES '//   &
             'TO THE FORTRAN W3OUTG' )
      ELSE IF ( FLOLOC(2,17) ) THEN
        CALL KOKKOS_FALLBACK ( 'OUTG', 'THE WBT FIELD IS REQUESTED '//     &
             '(FLOLOC(2,17), CALC_WBT), WHICH THE TRANSLATION LEAVES '//    &
             'TO THE FORTRAN W3OUTG' )
      ELSE
        CALL KOKKOS_FALLBACK ( 'OUTG', 'A REQUESTED 3-D OR P2SMS FIELD '// &
             'IS NOT ALLOCATED (E3DF(1,K) OR P2MSF(1) <= 0), WHICH THE '//  &
             'TRANSLATION LEAVES TO THE FORTRAN W3OUTG' )
      END IF
      CALL W3KOKKOS_VA_HOST_READ
      CALL W3OUTG ( VA, FLPART, FLOUTG, FLOUTG2 )
      RETURN
    END IF
    !
    DO J=1, NGRPP
      DO I=1, NOGRP
        K = I + (J-1)*NOGRP
        LGRD(K) = MERGE ( 1_C_INT, 0_C_INT, FLOGRD(I,J) )
        LGR2(K) = MERGE ( 1_C_INT, 0_C_INT, FLOGR2(I,J) )
        LGRR(K) = MERGE ( 1_C_INT, 0_C_INT, FLOGRR(I,J) )
      END DO
    END DO
    IPAR = 0
    IPAR(1)  = NK
    IPAR(2)  = NTH
    IPAR(3)  = NSEAL
    IPAR(4)  = SIZE(MAPSF,1)
    IPAR(5)  = SIZE(MAPSTA,2)
    IPAR(6)  = SIZE(MAPSTA,1)
    IPAR(7)  = SIZE(HS)
    IPAR(8)  = NOGRP
    IPAR(9)  = NGRPP
    IPAR(10) = MERGE ( 1, 0, FLOUTG )
    IPAR(11) = MERGE ( 1, 0, FLOUTG2 )
    IPAR(12) = MERGE ( 1, 0, OARST )
#ifdef W3_OMPG
    IPAR(13) = 1
#endif
    IPAR(14) = P2MSF(2)
    IPAR(15) = P2MSF(3)
    IPAR(16:20) = E3DF(2,1:5)
    IPAR(21:25) = E3DF(3,1:5)
    IPAR(26) = 1
    IPAR(27) = 1
#ifdef W3_DIST
    IPAR(26) = IAPROC
    IPAR(27) = NAPROC
#endif
    RPAR = (/ DTH, XFR, FTE, FTWL, FTTR, UNDEF, STEXU, STEYU, STEDU,    &
         WSCUT /)
    !
    ! CG and WN are (0:NK+1,0:NSEA), DW (0:NSEA): the C side reads them so.
    IF ( SIZE(CG,1).NE.NK+2 .OR. SIZE(WN,1).NE.NK+2 .OR.                 &
         SIZE(CG,2).NE.SIZE(MAPSF,1)+1 .OR. SIZE(WN,2).NE.SIZE(MAPSF,1)+1 &
         .OR. SIZE(DW).NE.SIZE(MAPSF,1)+1 ) THEN
      WRITE (NDSE,'(A)') '*** WAVEWATCH III ERROR IN W3KOKKOS_OUTGMD : '// &
           'CG, WN OR DW IS NOT (0:NK+1,0:NSEA)'
      CALL EXTCDE ( 1 )
    END IF
    !
    ! The fields, in the order of WwOutgField (outg_c.hpp).
    FPTR = C_NULL_PTR
    FPTR(1)  = C_LOC(HS(1))
    FPTR(2)  = C_LOC(WLM(1))
    FPTR(3)  = C_LOC(T02(1))
    FPTR(4)  = C_LOC(T0M1(1))
    FPTR(5)  = C_LOC(T01(1))
    FPTR(6)  = C_LOC(FP0(1))
    FPTR(7)  = C_LOC(THM(1))
    FPTR(8)  = C_LOC(THS(1))
    FPTR(9)  = C_LOC(THP0(1))
    FPTR(10) = C_LOC(HSIG(1))
    FPTR(11) = C_LOC(QKK(1))
    FPTR(12) = C_LOC(QP(1))
    FPTR(13) = C_LOC(WBT(1))
    FPTR(14) = C_LOC(STMAXE(1))
    FPTR(15) = C_LOC(STMAXD(1))
    FPTR(16) = C_LOC(HCMAXE(1))
    FPTR(17) = C_LOC(HMAXE(1))
    FPTR(18) = C_LOC(HCMAXD(1))
    FPTR(19) = C_LOC(HMAXD(1))
    FPTR(20) = C_LOC(ABA(1))
    FPTR(21) = C_LOC(ABD(1))
    FPTR(22) = C_LOC(UBA(1))
    FPTR(23) = C_LOC(UBD(1))
    FPTR(24) = C_LOC(SXX(1))
    FPTR(25) = C_LOC(SYY(1))
    FPTR(26) = C_LOC(SXY(1))
    FPTR(27) = C_LOC(USSX(1))
    FPTR(28) = C_LOC(USSY(1))
    FPTR(29) = C_LOC(TUSX(1))
    FPTR(30) = C_LOC(TUSY(1))
    FPTR(31) = C_LOC(MSSX(1))
    FPTR(32) = C_LOC(MSSY(1))
    FPTR(33) = C_LOC(MSSD(1))
    FPTR(34) = C_LOC(MSCX(1))
    FPTR(35) = C_LOC(MSCY(1))
    FPTR(36) = C_LOC(MSCD(1))
    FPTR(37) = C_LOC(PRMS(1))
    FPTR(38) = C_LOC(TPMS(1))
    FPTR(39) = C_LOC(BHD(1))
    FPTR(40) = C_LOC(CGE(1))
    ! W3DIMA allocates a 3-D field only when E3DF(1,K) > 0 (w3adatmd.F90:1072-1101).
    IF ( E3DF(1,1).GT.0 ) FPTR(N1D+1) = C_LOC(EF(1,E3DF(2,1)))
    IF ( E3DF(1,2).GT.0 ) FPTR(N1D+2) = C_LOC(TH1M(1,E3DF(2,2)))
    IF ( E3DF(1,3).GT.0 ) FPTR(N1D+3) = C_LOC(STH1M(1,E3DF(2,3)))
    IF ( E3DF(1,4).GT.0 ) FPTR(N1D+4) = C_LOC(TH2M(1,E3DF(2,4)))
    IF ( E3DF(1,5).GT.0 ) FPTR(N1D+5) = C_LOC(STH2M(1,E3DF(2,5)))
    IF ( P2MSF(1).GT.0 )  FPTR(N1D+6) = C_LOC(P2SMS(1,P2MSF(2)))
    !
    IERR = WW_OUTG_VA ( IGRID, IPAR, INT(NIPAR,C_INT), RPAR,             &
         INT(NRPAR,C_INT), LGRD, LGR2, LGRR, VA, SIZE(VA,1),             &
         UBOUND(VA,2), CG, WN, DW, SIG, DDEN, DSII, ECOS, ESIN, EC2, ES2,&
         ESC, MAPSF, MAPSTA, FPTR, INT(NFIELD,C_INT) )
    IF ( IERR /= 0_C_INT ) THEN
      WRITE (NDSE,'(A,I0)') '*** WAVEWATCH III ERROR IN W3KOKKOS_OUTGMD : '// &
           'KOKKOS W3OUTG FAILED, CODE ', IERR
      CALL EXTCDE ( 1 )
    END IF
    !
    ! Section 6 (w3iogomd.F90:2242-2340) after ww_outg_va, which ran it with
    ! FLPART false: it reads ICPRT and DTPRT, left on the host by W3CPRT or
    ! W3KOKKOS_CPRT, and no VA; no other section reads what it writes.
    IF ( FLPART ) THEN
      IF ( SIZE(PHS,1).NE.SIZE(PWST) .OR. LBOUND(PHS,2).NE.0 .OR.        &
           UBOUND(PHS,2).NE.NOSWLL .OR. SIZE(DTPRT,1).NE.DIMP ) THEN
        WRITE (NDSE,'(A)') '*** WAVEWATCH III ERROR IN W3KOKKOS_OUTGMD : '// &
             'A PARTITION FIELD OR DTPRT HAS AN UNEXPECTED SHAPE'
        CALL EXTCDE ( 1 )
      END IF
      IPARP = (/ NSEAL, SIZE(MAPSF,1), SIZE(MAPSTA,2), SIZE(MAPSTA,1),   &
           SIZE(PWST), NOSWLL, SIZE(ICPRT,1), SIZE(DTPRT,2), DIMP, NOGRP, &
           NGRPP, MERGE ( 1, 0, FLOUTG ), MERGE ( 1, 0, FLOUTG2 ) /)
      RPARP = (/ UNDEF, WSCUT /)
      ! The fields, in the order of WwOutgPartField (outg_c.hpp).
      PPTR(1)  = C_LOC(PHS(1,0))
      PPTR(2)  = C_LOC(PTP(1,0))
      PPTR(3)  = C_LOC(PLP(1,0))
      PPTR(4)  = C_LOC(PDIR(1,0))
      PPTR(5)  = C_LOC(PSI(1,0))
      PPTR(6)  = C_LOC(PWS(1,0))
      PPTR(7)  = C_LOC(PTHP0(1,0))
      PPTR(8)  = C_LOC(PQP(1,0))
      PPTR(9)  = C_LOC(PPE(1,0))
      PPTR(10) = C_LOC(PGW(1,0))
      PPTR(11) = C_LOC(PSW(1,0))
      PPTR(12) = C_LOC(PTM1(1,0))
      PPTR(13) = C_LOC(PT1(1,0))
      PPTR(14) = C_LOC(PT2(1,0))
      PPTR(15) = C_LOC(PEP(1,0))
      PPTR(16) = C_LOC(PWST(1))
      PPTR(17) = C_LOC(PNR(1))
      IERR = WW_OUTG_PART ( IPARP, INT(NIPARP,C_INT), RPARP,             &
           INT(NRPARP,C_INT), LGRD, LGR2, MAPSF, MAPSTA, ICPRT, DTPRT,    &
           PPTR, INT(NFIELDP,C_INT) )
      IF ( IERR /= 0_C_INT ) THEN
        WRITE (NDSE,'(A,I0)') '*** WAVEWATCH III ERROR IN W3KOKKOS_OUTGMD : '// &
             'KOKKOS W3OUTG PARTITION FIELDS FAILED, CODE ', IERR
        CALL EXTCDE ( 1 )
      END IF
    END IF
  END SUBROUTINE W3KOKKOS_OUTG
  !/ ------------------------------------------------------------------- /
END MODULE W3KOKKOS_OUTGMD

!/ ------------------------------------------------------------------- /
!> @file w3kokkos_pdlibmd.F90
!> @brief ww3-gpu wiring unit pdlib (units M6 and M6b of
!>        docs/plans/2026-11-01-002-mpi-kokkos-plan.md): the implicit block solver
!>        PDLIB_JACOBI_GAUSS_SEIDEL_BLOCK, the explicit block PDLIB_EXPLICIT_BLOCK and the
!>        per-component explicit driver PDLIB_W3XYPUG (FSN / FSPSI), on Kokkos, with every MPI
!>        call of the solvers kept here, running in the Fortran's order.
!>
!> Binds ww_pdlib_jgs_setup and ww_pdlib_jgs_solve of
!> kokkos/src/fortran_iface/pdlib_c.hpp of h0ffmann/ww3-gpu; PATCH.md section 39 there is the
!> call-site hunk in w3wavemd.F90. The C++ runs the translation of w3profsmd_pdlib.F90:5463-6406
!> (kokkos/src/ww_kokkos/pdlib_jgs_block.hpp) on the Fortran's own arrays, host-wrapped: no VA
!> copy is made anywhere (under W3_PDLIB the spectrum is not resident; W3SRCE stays Fortran and
!> fills B_JAC/ASPAR_JAC through LSLOC, w3srcemd.F90:1601-1654). The hooks below are exactly the
!> statements the Fortran solver runs at the same points: PDLIB_exchange2DREAL_zero(VA) at
!> :5712, :5792, :6086; PDLIB_exchange2DREAL(U_JAC) at :6088 - U_JAC is the Fortran module array
!> (:7607), aliased by the C++ sweep, and the copy of its columns into VA at :6089 is the
!> jgs_copy_u_jac kernel, so the U_JAC contract of the plan holds with dry nodes and the columns'
!> old contents included; MPI_ALLREDUCE at :6108 and :6190; the iteration line at :6115.
!> Opt-in: WW_KOKKOS_PDLIB=1; WW_KOKKOS_ALL does not turn it on. Refused unless the build is
!> W3_PDLIB with W3_MPI and defines none of WEIGHTS, NOCGTABLE, W3_MGP, and: B_JGS_USE_JACOBI
!> (else the Fortran block implicit stops, :2809-2811), not (B_JGS_TERMINATE_NORM with
!> FSFREQSHIFT and FreqShiftMethod /= 1) (there the Fortran reads the unallocated CAS_SIG,
!> :6160), not (FLSOU with B_JGS_LIMITER) (W3SPR4 per node is not wired under PDLIB). The
!> matrix-building hooks (calcARRAY_JACOBI_VEC :5767, calcARRAY_JACOBI_SPECTRAL_1 :5783,
!> APPLY_BOUNDARY_CONDITION :5788) run their own translations inside the shim.
!>
!> SPDX-License-Identifier: LGPL-3.0-or-later
!/ ------------------------------------------------------------------- /
MODULE W3KOKKOS_PDLIBMD
  USE ISO_C_BINDING, ONLY: C_INT, C_FLOAT, C_DOUBLE, C_PTR, C_NULL_PTR, C_LOC, C_ASSOCIATED
  USE W3KOKKOSMD, ONLY: KOKKOS_PART, W3KOKKOS_REGISTER
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: KOKKOS_PDLIB, W3KOKKOS_PDLIB_SETUP
#ifdef W3_PDLIB
  PUBLIC :: W3KOKKOS_PDLIB_JGS, W3KOKKOS_PDLIB_XYPUG, W3KOKKOS_PDLIB_EXPL
#endif
  !
  !> WW_KOKKOS_PDLIB=1 on a PDLIB-MPI switch this unit covers (W3KOKKOS_PDLIB_SETUP; the mesh
  !> and size checks of ww_pdlib_jgs_setup run at the first solver call).
  LOGICAL :: KOKKOS_PDLIB = .FALSE.
  !
  !> False until ww_pdlib_jgs_setup has run: the YOW pools and the Jacobi arrays are allocated
  !> by PDLIB_INIT and JACOBI_INIT (w3profsmd_pdlib.F90:262, :7563), not yet done at the set-up
  !> call of W3INIT, so the first W3WAVE solver call binds.
  LOGICAL :: LBOUND_ = .FALSE.
  !
  !> False until ww_pdlib_explicit_setup has run (unit M6b). The explicit-block module
  !> arrays (w3profsmd_pdlib.F90:119-123) are allocated by BLOCK_SOLVER_EXPLICIT_INIT
  !> (w3initmd.F90:945, FSTOTALEXP only), so the bind runs at the first solver call.
  LOGICAL :: LBOUND_E = .FALSE.
  !
  !> The exchange buffers of the explicit paths (M6b): AC of PDLIB_W3XYPUG
  !> (w3profsmd_pdlib.F90:729, automatic REAL AC(npa)) and U of PDLIB_EXPLICIT_BLOCK
  !> (:6493, automatic REAL U(NTH,NPA)). The Fortran statements that exchange them
  !> (PDLIB_exchange1DREAL :1188, PDLIB_exchange2DREAL :6626, :6670) run here on these
  !> arrays; the kernels alias the same storage (no copy).
  REAL, ALLOCATABLE, TARGET :: KK_AC(:), KK_U(:,:)
  !
  !> iplg and ipgl_npa are allocatable without TARGET (PDLIB/yownodepool.F90:116,
  !> PDLIB/yowrankModule.F90:70); these copies are what the shim reads. The mesh does not
  !> change after PDLIB_INIT, so they are filled once.
  INTEGER, ALLOCATABLE, TARGET :: KK_IPLG(:), KK_IPGL(:)
  !
  !> Packet lengths of ww_pdlib_jgs_setup: the enum of kokkos/src/fortran_iface/pdlib_c.hpp
  !> (the shim refuses other lengths).
  INTEGER(C_INT), PARAMETER :: WW_PDLIB_JGS_NIPAR = 20, WW_PDLIB_JGS_NRPAR = 5,               &
       WW_PDLIB_JGS_NDPAR = 3
  !
  !> Packet lengths of ww_pdlib_explicit_setup (unit M6b; the table in pdlib_shim.cpp).
  INTEGER(C_INT), PARAMETER :: WW_PDLIB_EXPL_NIPAR = 14, WW_PDLIB_EXPL_NRPAR = 1
  !
  ABSTRACT INTERFACE
    SUBROUTINE HK_VOID () BIND(C)
    END SUBROUTINE
    SUBROUTINE HK_I1 ( V ) BIND(C)
      IMPORT :: C_INT
      INTEGER(C_INT) :: V(*)
    END SUBROUTINE
    SUBROUTINE HK_R4 ( V ) BIND(C)
      IMPORT :: C_FLOAT
      REAL(C_FLOAT) :: V(*)
    END SUBROUTINE
    SUBROUTINE HK_R8 ( V ) BIND(C)
      IMPORT :: C_DOUBLE
      REAL(C_DOUBLE) :: V(*)
    END SUBROUTINE
    SUBROUTINE HK_REP ( NB, IC, PC ) BIND(C)
      IMPORT :: C_INT, C_DOUBLE
      INTEGER(C_INT), VALUE :: NB, IC
      REAL(C_DOUBLE), VALUE :: PC
    END SUBROUTINE
  END INTERFACE
  !
  INTERFACE
    !> The argument table is in kokkos/src/fortran_iface/pdlib_c.hpp and pdlib_shim.cpp.
    INTEGER(C_INT) FUNCTION WW_PDLIB_JGS_SETUP ( IGRID, IPAR, NIPAR, RPAR, NRPAR, DPAR,       &
         NDPAR, INE, IEN, SI, CCON, IPLG, IPGL_NPA, IOBP_LOC, IOBPD_LOC, IOBDP_LOC,            &
         IOBPA_LOC, MAPSF, CLATS, ECOS, ESIN, MAPFS, IA_P, JA, I_DIAG, JXTOJSEA, LISPPREV,      &
         LISPNEXT, SIG, DSIP, CG, WN, VA, VAOLD, ASPAR_JAC, B_JAC, U_JAC, CAD_THE, CAS_SIG,    &
         CWNB_SIG_M2, TRIA03, POSI, IE_CELL, POS_CELL, CX, CY, MAPWN, EC2, ESC, ES2, CTHG0S,   &
         DW, DDDX, DDDY, DCXDX, DCXDY, DCYDX, DCYDY, ISBPI, BBPI0, BBPIN, FLBPI, NBI )          &
         BIND(C, NAME='ww_pdlib_jgs_setup')
      IMPORT :: C_INT, C_FLOAT, C_DOUBLE, C_PTR
      INTEGER(C_INT), VALUE      :: IGRID, NIPAR, NRPAR, NDPAR, FLBPI, NBI
      INTEGER(C_INT), INTENT(IN) :: IPAR(*)
      REAL(C_FLOAT), INTENT(IN)  :: RPAR(*)
      REAL(C_DOUBLE), INTENT(IN) :: DPAR(*)
      TYPE(C_PTR), VALUE :: INE, IEN, SI, CCON, IPLG, IPGL_NPA, IOBP_LOC, IOBPD_LOC,          &
           IOBDP_LOC, IOBPA_LOC, MAPSF, CLATS, ECOS, ESIN, MAPFS, IA_P, JA, I_DIAG, JXTOJSEA,  &
           LISPPREV, LISPNEXT, SIG, DSIP, CG, WN, VA, VAOLD, ASPAR_JAC, B_JAC, U_JAC, CAD_THE, &
           CAS_SIG, CWNB_SIG_M2, TRIA03, POSI, IE_CELL, POS_CELL, CX, CY, MAPWN, EC2, ESC,     &
           ES2, CTHG0S, DW, DDDX, DDDY, DCXDX, DCXDY, DCYDX, DCYDY, ISBPI, BBPI0, BBPIN
    END FUNCTION WW_PDLIB_JGS_SETUP
    !> The solver with its Fortran hooks; see pdlib_c.hpp for the call order.
    INTEGER(C_INT) FUNCTION WW_PDLIB_JGS_SOLVE ( IGRID, EXCHANGE_VA_ZERO, EXCHANGE_U_JAC,      &
         ALLREDUCE_INT, ALLREDUCE_NORM, REPORT, DTG, FACX, FACY, VGX, VGY, RD10, RD20 )         &
         BIND(C, NAME='ww_pdlib_jgs_solve')
      IMPORT :: C_INT, C_FLOAT, HK_VOID, HK_I1, HK_R8, HK_REP
      INTEGER(C_INT), VALUE :: IGRID
      REAL(C_FLOAT), VALUE  :: DTG, FACX, FACY, VGX, VGY, RD10, RD20
      PROCEDURE(HK_VOID)    :: EXCHANGE_VA_ZERO
      PROCEDURE(HK_VOID)    :: EXCHANGE_U_JAC
      PROCEDURE(HK_I1)      :: ALLREDUCE_INT
      PROCEDURE(HK_R8)      :: ALLREDUCE_NORM
      PROCEDURE(HK_REP)     :: REPORT
    END FUNCTION WW_PDLIB_JGS_SOLVE
    !> Bind the explicit-path mesh and arrays (unit M6b). The argument table is in
    !> kokkos/src/fortran_iface/pdlib_c.hpp and pdlib_shim.cpp. iter_ad/cflxymax are the
    !> W3ADATMD pointers (ITER(NK,NTH), CFLXYMAX); kelem1 .. iterx are the PDLIB_W3PROFSMD
    !> module arrays of :119-123 (TARGET, declaration-only), null on the per-component path,
    !> where BLOCK_SOLVER_EXPLICIT_INIT never ran.
    INTEGER(C_INT) FUNCTION WW_PDLIB_EXPL_SETUP ( IGRID, IPAR, NIPAR, RPAR, NRPAR,            &
         INE, IEN, SI, CCON, IPLG, IPGL_NPA, IE_CELL, POS_CELL, IOBP_LOC, IOBPD_LOC,            &
         IOBDP_LOC, IOBPA_LOC, MAPSF, CLATS, ECOS, ESIN, MAPFS, SIG, CG, VA, CX, CY, DW,         &
         ISBPI, BBPI0, BBPIN, KK_ACP, KK_UP, ITER_AD, CFLXYMAX, KELEM1, KELEM2, KELEM3,          &
         FLALL1, FLALL2, FLALL3, NMBUF, DTSI8, ITERX, FLBPI, NBI )                               &
         BIND(C, NAME='ww_pdlib_explicit_setup')
      IMPORT :: C_INT, C_FLOAT, C_PTR
      INTEGER(C_INT), VALUE      :: IGRID, NIPAR, NRPAR, FLBPI, NBI
      INTEGER(C_INT), INTENT(IN) :: IPAR(*)
      REAL(C_FLOAT), INTENT(IN)  :: RPAR(*)
      TYPE(C_PTR), VALUE :: INE, IEN, SI, CCON, IPLG, IPGL_NPA, IE_CELL, POS_CELL, IOBP_LOC,     &
           IOBPD_LOC, IOBDP_LOC, IOBPA_LOC, MAPSF, CLATS, ECOS, ESIN, MAPFS, SIG, CG, VA, CX,    &
           CY, DW, ISBPI, BBPI0, BBPIN, KK_ACP, KK_UP, ITER_AD, CFLXYMAX, KELEM1, KELEM2,        &
           KELEM3, FLALL1, FLALL2, FLALL3, NMBUF, DTSI8, ITERX
    END FUNCTION WW_PDLIB_EXPL_SETUP
    !> PDLIB_W3XYPUG(ISP, FACX, FACY, DTG, VGX, VGY, LCALC) for one spectral component
    !> (w3profsmd_pdlib.F90:626-866, FSN / FSPSI; PATCH.md section 42).
    INTEGER(C_INT) FUNCTION WW_PDLIB_XYPUG ( IGRID, ISP, BOUNDARY_TIMES, ALLREDUCE_MIN,        &
         EXCHANGE_AC, FACX, FACY, DTG, LCALC ) BIND(C, NAME='ww_pdlib_xypug')
      IMPORT :: C_INT, C_FLOAT, HK_VOID, HK_R4
      INTEGER(C_INT), VALUE :: IGRID, ISP, LCALC
      REAL(C_FLOAT), VALUE  :: FACX, FACY, DTG
      PROCEDURE(HK_R4)      :: BOUNDARY_TIMES
      PROCEDURE(HK_R4)      :: ALLREDUCE_MIN
      PROCEDURE(HK_VOID)    :: EXCHANGE_AC
    END FUNCTION WW_PDLIB_XYPUG
    !> PDLIB_EXPLICIT_BLOCK(IMOD, FACX, FACY, RD10, RD20, DTG, VGX, VGY, LCALC)
    !> (w3profsmd_pdlib.F90:6408-6685; PATCH.md section 42).
    INTEGER(C_INT) FUNCTION WW_PDLIB_EXPL_BLOCK ( IGRID, ALLREDUCE_MIN, EXCHANGE_U,            &
         FACX, FACY, RD10, RD20, DTG, LCALC ) BIND(C, NAME='ww_pdlib_expl_block')
      IMPORT :: C_INT, C_FLOAT, HK_VOID, HK_R4
      INTEGER(C_INT), VALUE :: IGRID, LCALC
      REAL(C_FLOAT), VALUE  :: FACX, FACY, RD10, RD20, DTG
      PROCEDURE(HK_R4)      :: ALLREDUCE_MIN
      PROCEDURE(HK_VOID)    :: EXCHANGE_U
    END FUNCTION WW_PDLIB_EXPL_BLOCK
  END INTERFACE
  !
CONTAINS
  !/ ------------------------------------------------------------------- /
  !> The flag. Only a W3_PDLIB build with W3_MPI can run this unit: the exchanges of the
  !> solver are the YOW ones of the DIST mesh decomposition (the plan refuses the rest);
  !> W3_SHRD has no YOW pools. Every other build keeps the Fortran, and WW_KOKKOS_PDLIB is
  !> opt-in (parts.d/pdlib.txt).
  SUBROUTINE W3KOKKOS_PDLIB_SETUP ( IMOD )
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: IMOD
    LOGICAL             :: OK
    IF ( IMOD < 1 ) RETURN
    OK = .FALSE.
#ifdef W3_PDLIB
    CALL PDLIB_SUPPORT ( OK )
#endif
    KOKKOS_PDLIB = KOKKOS_PART ( 'PDLIB', OK )
    CALL W3KOKKOS_REGISTER ( 'PDLIB', KOKKOS_PDLIB )
    LBOUND_ = .FALSE.
  END SUBROUTINE W3KOKKOS_PDLIB_SETUP
  !/ ------------------------------------------------------------------- /
  !> The statement CALL PDLIB_exchange2DREAL_zero(VA) of the solver (:5712, :5792, :6086).
  !> VA is the Fortran array the kernels wrote in place, so this is the Fortran's own call on
  !> the Fortran's own bits.
#ifdef W3_PDLIB
  SUBROUTINE PDLIB_SUPPORT ( OK )
    USE W3GDATMD, ONLY: B_JGS_USE_JACOBI, B_JGS_LIMITER, B_JGS_TERMINATE_NORM, FLSOU,          &
         FSFREQSHIFT, FSTOTALIMP, FSTOTALEXP, FSN, FSPSI, FSFCT, FSNIMP
    USE PDLIB_W3PROFSMD, ONLY: FreqShiftMethod
    IMPLICIT NONE
    LOGICAL, INTENT(OUT) :: OK
    LOGICAL :: LIMP, LEXP
    OK = .FALSE.
#if defined(W3_MPI) && !defined(WEIGHTS) && !defined(NOCGTABLE) && !defined(W3_MGP)
    ! Which propagation branch W3WAVE takes on this run (w3wavemd.F90:2004-2041): exactly
    ! one of the three, and this unit supports one part of it per run.
    LIMP = FSTOTALIMP
    LEXP = FSTOTALEXP .AND. .NOT. LIMP
    IF ( LIMP ) THEN
      ! The M6 block solver.
      OK = B_JGS_USE_JACOBI
      IF ( OK .AND. B_JGS_TERMINATE_NORM .AND. FSFREQSHIFT .AND. FreqShiftMethod /= 1 )        &
           OK = .FALSE.
      IF ( OK .AND. FLSOU .AND. B_JGS_LIMITER ) OK = .FALSE.
    ELSE IF ( LEXP ) THEN
      ! The M6b explicit block (PDLIB_EXPLICIT_BLOCK, w3profsmd_pdlib.F90:6408-6685).
      ! ⚠ With LCALC false the Fortran reads the stale heap CGSIG / DTMAXGL, which no
      ! C++ can reproduce bit for bit (PDLIB_EXPLICIT_BLOCK_KOKKOS.md); the kernel keeps
      ! its own last LCALC values. Wired as translated; the caveat is recorded.
      OK = .TRUE.
    ELSE
      ! The M6b per-component driver (PDLIB_W3XYPUG, :626-866) with the FSN / FSPSI
      ! schemes. FSFCT is refused: the translation bounds the WII loop to min(NE,npa),
      ! a departure from the Fortran awaiting the owner (PDLIB_W3XYPFSFCT2_KOKKOS.md);
      ! FSNIMP is the Fortran's own STOP (:837), which the Fortran still reaches.
      OK = ( FSN .OR. FSPSI ) .AND. .NOT. FSFCT .AND. .NOT. FSNIMP
    END IF
#endif
  END SUBROUTINE PDLIB_SUPPORT
#endif
  !/ ------------------------------------------------------------------- /
#ifdef W3_PDLIB
  SUBROUTINE HK_EXCHANGE_VA_ZERO () BIND(C)
    USE W3WDATMD, ONLY: VA
    USE yowExchangeModule, ONLY: PDLIB_exchange2Dreal_zero
    IMPLICIT NONE
    CALL PDLIB_exchange2DREAL_zero ( VA )
  END SUBROUTINE HK_EXCHANGE_VA_ZERO
  !/ ------------------------------------------------------------------- /
  !> The statement CALL PDLIB_exchange2DREAL(U_JAC) of the Jacobi branch (:6088).
  SUBROUTINE HK_EXCHANGE_U_JAC () BIND(C)
    USE PDLIB_W3PROFSMD, ONLY: U_JAC
    USE yowExchangeModule, ONLY: PDLIB_exchange2Dreal
    IMPLICIT NONE
    CALL PDLIB_exchange2Dreal ( U_JAC )
  END SUBROUTINE HK_EXCHANGE_U_JAC
  !/ ------------------------------------------------------------------- /
  !> The statement CALL MPI_ALLREDUCE(is_converged, itmp, 1, MPI_INT, MPI_SUM,
  !> MPI_COMM_WCMP, ierr) and its read-back (:6108-6109).
  SUBROUTINE HK_ALLREDUCE_INT ( V ) BIND(C)
    USE W3ADATMD, ONLY: MPI_COMM_WCMP
    use mpi_f08, only : MPI_SUM, MPI_INT, MPI_ALLREDUCE
    IMPLICIT NONE
    INTEGER(C_INT) :: V(*)
    INTEGER    :: I_IN, ITMP, IERR
    I_IN = INT(V(1))
    CALL MPI_ALLREDUCE(I_IN, ITMP, 1, MPI_INT, MPI_SUM, MPI_COMM_WCMP, IERR)
    V(1) = INT(ITMP, C_INT)
  END SUBROUTINE HK_ALLREDUCE_INT
  !/ ------------------------------------------------------------------- /
  !> The statement CALL MPI_ALLREDUCE(Sum_L2, Sum_L2_GL, 1, rtype, MPI_SUM, MPI_COMM_WCMP,
  !> ierr) of the norm branch (:6190). rtype is the YOW type hub: the Fortran passes a REAL(8)
  !> as that kind, which is why the driver refuses TERMINATE_NORM outside the method-1 path.
  SUBROUTINE HK_ALLREDUCE_NORM ( V ) BIND(C)
    USE W3ADATMD, ONLY: MPI_COMM_WCMP
    use yowDatapool, only : rtype
    use mpi_f08, only : MPI_SUM, MPI_ALLREDUCE
    IMPLICIT NONE
    REAL(C_DOUBLE) :: V(*)
    REAL(8)        :: S
    REAL(8)        :: SG
    INTEGER        :: IERR
    S = V(1)
    CALL MPI_ALLREDUCE(S, SG, 1, rtype, MPI_SUM, MPI_COMM_WCMP, IERR)
    V(1) = REAL(SG, C_DOUBLE)
  END SUBROUTINE HK_ALLREDUCE_NORM
  !/ ------------------------------------------------------------------- /
  !> The iteration line of :6115: IF (myrank == 0) WRITE(*,*) ..., run with the same
  !> MPI_COMM_RANK (:5656) the solver itself uses.
  SUBROUTINE HK_REPORT ( NB, IC, PC ) BIND(C)
    USE W3ADATMD, ONLY: MPI_COMM_WCMP
    USE W3GDATMD, ONLY: B_JGS_PMIN
    use mpi_f08, only : MPI_COMM_RANK
    IMPLICIT NONE
    INTEGER(C_INT), VALUE :: NB, IC
    REAL(C_DOUBLE), VALUE :: PC
    INTEGER :: MYRANK, IERR
    CALL MPI_COMM_RANK(MPI_COMM_WCMP, MYRANK, IERR)
    IF ( MYRANK == 0 ) WRITE (*,*) 'No. of solver iterations', INT(NB), INT(IC),               &
         REAL(PC, 8), B_JGS_PMIN
  END SUBROUTINE HK_REPORT
  !/ ------------------------------------------------------------------- /
  !> The statement CALL PDLIB_exchange1DREAL(AC) of the explicit schemes (FSN :1188,
  !> FSPSI :1488), on the module buffer the kernels alias.
  SUBROUTINE HK_EXCHANGE_AC () BIND(C)
    USE yowExchangeModule, ONLY: PDLIB_exchange1Dreal
    IMPLICIT NONE
    CALL PDLIB_exchange1DREAL ( KK_AC )
  END SUBROUTINE HK_EXCHANGE_AC
  !/ ------------------------------------------------------------------- /
  !> The statement CALL PDLIB_exchange2DREAL(U) of PDLIB_EXPLICIT_BLOCK (:6626, :6670).
  SUBROUTINE HK_EXCHANGE_U () BIND(C)
    USE yowExchangeModule, ONLY: PDLIB_exchange2Dreal
    IMPLICIT NONE
    CALL PDLIB_exchange2DREAL ( KK_U )
  END SUBROUTINE HK_EXCHANGE_U
  !/ ------------------------------------------------------------------- /
  !> The statement FIN(1)=x; CALL MPI_ALLREDUCE(FIN,FOUT,1,rtype,MPI_MIN,MPI_COMM_WCMP,
  !> ierr); DTMAX_GL=FOUT(1) of the schemes (:1062-1064, :1385-1386) and of the explicit
  !> block (:6598-6600).
  SUBROUTINE HK_ALLREDUCE_MIN ( V ) BIND(C)
    USE W3ADATMD, ONLY: MPI_COMM_WCMP
    use yowDatapool, only : rtype
    use mpi_f08, only : MPI_MIN, MPI_ALLREDUCE
    IMPLICIT NONE
    REAL(C_FLOAT) :: V(*)
    REAL          :: FIN(1), FOUT(1)
    INTEGER       :: IERR
    FIN(1) = V(1)
    CALL MPI_ALLREDUCE ( FIN, FOUT, 1, rtype, MPI_MIN, MPI_COMM_WCMP, IERR )
    V(1) = FOUT(1)
  END SUBROUTINE HK_ALLREDUCE_MIN
  !/ ------------------------------------------------------------------- /
  !> RD1 = DSEC21(TBPI0,TIME), RD2 = DSEC21(TBPI0,TBPIN) of PDLIB_W3XYPUG (:807-809);
  !> the shim calls this only when FLBPI, leaving 1.0/0.0 otherwise as :811-812 does.
  SUBROUTINE HK_BOUNDARY_TIMES ( V ) BIND(C)
    USE W3WDATMD, ONLY: TIME
    USE W3ODATMD, ONLY: TBPI0, TBPIN
    USE W3TIMEMD, ONLY: DSEC21
    IMPLICIT NONE
    REAL(C_FLOAT) :: V(*)
    V(1) = DSEC21 ( TBPI0, TIME )
    V(2) = DSEC21 ( TBPI0, TBPIN )
  END SUBROUTINE HK_BOUNDARY_TIMES
  !/ ------------------------------------------------------------------- /
  !> Hand the mesh, the solver state and the per-step arrays to the shim, once. The C++
  !> aliases these addresses until the process ends; every one of them is module storage that
  !> lives through the run (the YOW pools, W3ADATMD/W3WDATMD/W3ODATMD, the Jacobi allocatables
  !> of PDLIB_W3PROFSMD).
  SUBROUTINE PDLIB_BIND ( IMOD )
    USE W3GDATMD, ONLY: NK, NK2, NTH, NSPEC, NX, NSEA, NSEAL, CLATS, ECOS, ESIN, EC2, ESC,      &
         ES2, MAPFS, MAPSF, SIG, DSIP, IGRID, MAPWN, CTHG0S, DMIN, DTH, CTMAX, FACHFA,          &
         IOBP_LOC, IOBPD_LOC, IOBDP_LOC, IOBPA_LOC, B_JGS_MAXITER, B_JGS_PMIN,                  &
         B_JGS_DIFF_THR, B_JGS_NORM_THR, B_JGS_BLOCK_GAUSS_SEIDEL, B_JGS_TERMINATE_MAXITER,     &
         B_JGS_TERMINATE_DIFFERENCE, B_JGS_TERMINATE_NORM, B_JGS_LIMITER, FLSOU,                &
         FSREFRACTION, FSFREQSHIFT
#ifdef W3_REF1
    USE W3GDATMD, ONLY: REFPARS
#endif
#ifdef W3_TRNK
    USE W3GDATMD, ONLY: B_JGS_TRUNK_DIGITS
#endif
    USE W3IDATMD, ONLY: FLCUR, FLLEV
    USE W3WDATMD, ONLY: VA, VAOLD
    USE W3ADATMD, ONLY: CG, CX, CY, DW, WN, NSEALM, DDDX, DDDY, DCXDX, DCXDY, DCYDX, DCYDY
    USE W3ODATMD, ONLY: ISBPI, BBPI0, BBPIN, FLBPI, NBI
    USE W3PARALL, ONLY: JX_TO_JSEA, ListISPprevDir, ListISPnextDir
    USE PDLIB_W3PROFSMD, ONLY: ASPAR_JAC, B_JAC, CAD_THE, CAS_SIG, CWNB_SIG_M2, U_JAC,         &
         FreqShiftMethod, FSGEOADVECT
    USE yowNodepool, ONLY: PDLIB_IA_P, PDLIB_JA, PDLIB_I_DIAG, PDLIB_SI, PDLIB_CCON,            &
         PDLIB_TRIA03, PDLIB_POSI, PDLIB_IE_CELL, PDLIB_POS_CELL, PDLIB_IEN, PDLIB_NNZ,         &
         iplg, np, npa, np_global
    USE yowRankModule, ONLY: ipgl_npa
    USE yowElementpool, ONLY: INE, ne
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: IMOD
    INTEGER(C_INT)  :: IPAR(WW_PDLIB_JGS_NIPAR)
    REAL(C_FLOAT)   :: RPAR(WW_PDLIB_JGS_NRPAR)
    REAL(C_DOUBLE)  :: DPAR(WW_PDLIB_JGS_NDPAR)
    INTEGER         :: IFGR
    INTEGER(C_INT)  :: IERR
    TYPE(C_PTR)     :: PUA, PCA, PCW
    ! (gfortran's C_LOC demands a POINTER or TARGET argument, so the allocatables the shim
    !  aliases carry TARGET in their modules: w3profsmd_pdlib.F90:114-117, w3parall.F90:83, :86.)
    !
    IPAR = 0
    IPAR(1)  = INT(NTH,  C_INT)
    IPAR(2)  = INT(NK,   C_INT)
    IPAR(3)  = INT(NSPEC, C_INT)
    IPAR(4)  = INT(NK2,  C_INT)
    IPAR(5)  = INT(np,   C_INT)
    IPAR(6)  = INT(npa,  C_INT)
    IPAR(7)  = INT(ne,   C_INT)
    IPAR(8)  = INT(NSEAL, C_INT)
    IPAR(9)  = INT(NSEALM, C_INT)
    IPAR(10) = INT(NSEA, C_INT)
    IPAR(11) = INT(np_global, C_INT)
    IPAR(12) = INT(NX,  C_INT)
    IPAR(13) = INT(PDLIB_NNZ, C_INT)
    IPAR(14) = INT(SIZE(PDLIB_POSI,2), C_INT)
    IPAR(15) = INT(FreqShiftMethod, C_INT)
#ifdef W3_TRNK
    IPAR(16) = INT(B_JGS_TRUNK_DIGITS, C_INT)
#endif
    IPAR(17) = INT(B_JGS_MAXITER, C_INT)
    IFGR = 0
    IF ( B_JGS_BLOCK_GAUSS_SEIDEL )      IFGR = IFGR + 1
    IF ( B_JGS_TERMINATE_MAXITER )       IFGR = IFGR + 2
    IF ( B_JGS_TERMINATE_DIFFERENCE )    IFGR = IFGR + 4
    IF ( B_JGS_TERMINATE_NORM )          IFGR = IFGR + 8
    IF ( B_JGS_LIMITER )                 IFGR = IFGR + 16
    IF ( FSREFRACTION )                  IFGR = IFGR + 32
    IF ( FSFREQSHIFT )                   IFGR = IFGR + 64
    IF ( FLCUR )                         IFGR = IFGR + 128
    IF ( FLSOU )                         IFGR = IFGR + 256
    IF ( FSGEOADVECT )                   IFGR = IFGR + 512
#ifdef W3_REF1
    IFGR = IFGR + 1024
#endif
#ifdef W3_TRNK
    IFGR = IFGR + 2048
#endif
    IF ( FLLEV )                         IFGR = IFGR + 4096
#ifdef W3_ST4
    IFGR = IFGR + 8192
#endif
    IPAR(18) = INT(IFGR, C_INT)
    IPAR(19) = INT(IMOD, C_INT)
    !
    RPAR(1) = 0.
#ifdef W3_REF1
    RPAR(1) = REFPARS(3)
#endif
    RPAR(2) = DMIN
    RPAR(3) = DTH
    RPAR(4) = FACHFA
    RPAR(5) = CTMAX
    !
    DPAR(1) = B_JGS_PMIN
    DPAR(2) = B_JGS_DIFF_THR
    DPAR(3) = B_JGS_NORM_THR
    !
    IF (.NOT. ALLOCATED(KK_IPLG)) THEN
      ALLOCATE ( KK_IPLG(MAX(npa,1)), KK_IPGL(MAX(np_global,1)) )
    END IF
    IF ( npa > 0 )        KK_IPLG(1:npa) = iplg(1:npa)
    IF ( np_global > 0 )  KK_IPGL(1:np_global) = ipgl_npa(1:np_global)
    !
    IF ( ALLOCATED(U_JAC) )  THEN
      PUA = C_LOC(U_JAC)
    ELSE
      ! Block Gauss-Seidel: the Fortran does not allocate U_JAC (:7606-7608); the shim
      ! never reads a null u_jac on that branch.
      PUA = C_NULL_PTR
    END IF
    IF ( ALLOCATED(CAS_SIG) ) THEN
      PCA = C_LOC(CAS_SIG)
    ELSE
      PCA = C_NULL_PTR
    END IF
    IF ( ALLOCATED(CWNB_SIG_M2) ) THEN
      PCW = C_LOC(CWNB_SIG_M2)
    ELSE
      PCW = C_NULL_PTR
    END IF
    !
    IERR = WW_PDLIB_JGS_SETUP ( INT(IGRID, C_INT), IPAR, WW_PDLIB_JGS_NIPAR, RPAR,              &
         WW_PDLIB_JGS_NRPAR, DPAR, WW_PDLIB_JGS_NDPAR,                                          &
         C_LOC(INE), C_LOC(PDLIB_IEN), C_LOC(PDLIB_SI), C_LOC(PDLIB_CCON), C_LOC(KK_IPLG),      &
         C_LOC(KK_IPGL), C_LOC(IOBP_LOC), C_LOC(IOBPD_LOC), C_LOC(IOBDP_LOC), C_LOC(IOBPA_LOC), &
         C_LOC(MAPSF), C_LOC(CLATS), C_LOC(ECOS), C_LOC(ESIN), C_LOC(MAPFS),                     &
         C_LOC(PDLIB_IA_P), C_LOC(PDLIB_JA), C_LOC(PDLIB_I_DIAG), C_LOC(JX_TO_JSEA),            &
         C_LOC(ListISPprevDir), C_LOC(ListISPnextDir), C_LOC(SIG), C_LOC(DSIP), C_LOC(CG),       &
         C_LOC(WN), C_LOC(VA), C_LOC(VAOLD), C_LOC(ASPAR_JAC), C_LOC(B_JAC),                     &
         PUA, C_LOC(CAD_THE), PCA, PCW,                                                          &
         C_LOC(PDLIB_TRIA03), C_LOC(PDLIB_POSI), C_LOC(PDLIB_IE_CELL), C_LOC(PDLIB_POS_CELL),    &
         C_LOC(CX), C_LOC(CY), C_LOC(MAPWN), C_LOC(EC2), C_LOC(ESC), C_LOC(ES2),                 &
         C_LOC(CTHG0S), C_LOC(DW), C_LOC(DDDX), C_LOC(DDDY), C_LOC(DCXDX), C_LOC(DCXDY),         &
         C_LOC(DCYDX), C_LOC(DCYDY), C_LOC(ISBPI), C_LOC(BBPI0), C_LOC(BBPIN),                   &
         INT(MERGE(1,0,FLBPI), C_INT), INT(NBI, C_INT) )
    IF ( IERR /= 0_C_INT ) CALL FAILED ( IERR )
    LBOUND_ = .TRUE.
  END SUBROUTINE PDLIB_BIND
  !/ ------------------------------------------------------------------- /
  !> Bind the mesh, the fields and the explicit-path arrays to the shim once (unit M6b).
  !> The ipar/rpar table is in kokkos/src/fortran_iface/pdlib_c.hpp; the exchange buffers
  !> KK_AC/KK_U are this module's (the Fortran statements above run on them), the
  !> PDLIB_W3PROFSMD module arrays of :119-123 are aliased in place, and on the
  !> per-component path they were never allocated (BLOCK_SOLVER_EXPLICIT_INIT is
  !> FSTOTALEXP-only, w3initmd.F90:944-946) and go as null.
  SUBROUTINE PDLIB_EXPL_BIND ( IMOD )
    USE W3GDATMD, ONLY: NK, NTH, NSPEC, NSEA, NSEAL, CLATS, ECOS, ESIN, SIG, MAPSF, MAPFS,     &
         IOBP_LOC, IOBPD_LOC, IOBDP_LOC, IOBPA_LOC, FSN, FSPSI, FSFCT, FSNIMP, FSBCCFL,        &
         FSTOTALEXP, IGRID
#ifdef W3_REF1
    USE W3GDATMD, ONLY: REFPARS
#endif
    USE W3IDATMD, ONLY: FLCUR
    USE W3WDATMD, ONLY: VA
    USE W3ADATMD, ONLY: CG, CX, CY, DW, NSEALM, ITER, CFLXYMAX
    USE W3ODATMD, ONLY: ISBPI, BBPI0, BBPIN, FLBPI, NBI
    USE PDLIB_W3PROFSMD, ONLY: KELEM1, KELEM2, KELEM3, FLALL1, FLALL2, FLALL3, NM, DTSI,       &
         ITERX => ITER
    USE yowNodepool, ONLY: PDLIB_IEN, PDLIB_SI, PDLIB_CCON, PDLIB_IE_CELL, PDLIB_POS_CELL,      &
         PDLIB_POSI, iplg, np, npa, np_global
    USE yowRankModule, ONLY: ipgl_npa
    USE yowElementpool, ONLY: INE, ne
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: IMOD
    INTEGER(C_INT)  :: IPAR(WW_PDLIB_EXPL_NIPAR)
    REAL(C_FLOAT)   :: RPAR(WW_PDLIB_EXPL_NRPAR)
    INTEGER(C_INT)  :: IERR, ISF, IGF
    TYPE(C_PTR)     :: PK(11)
    !
    ! gfortran's C_LOC demands a POINTER or TARGET argument (PDLIB_BIND note); the W3ADATMD
    ! ITER/CFLXYMAX are POINTERs, the PDLIB_W3PROFSMD arrays of :119-123 carry TARGET since
    ! this unit (declaration only). MERGE would evaluate C_LOC on an unallocated array, so
    ! each optional pointer is taken with ALLOCATED / ASSOCIATED, as PDLIB_BIND does.
    PK(1:11) = C_NULL_PTR
    IF ( ASSOCIATED(ITER) ) THEN
      PK(1) = C_LOC(ITER)
    ELSE
      PK(1) = C_NULL_PTR
    END IF
    IF ( ASSOCIATED(CFLXYMAX) ) THEN
      PK(2) = C_LOC(CFLXYMAX)
    ELSE
      PK(2) = C_NULL_PTR
    END IF
    PK(3:10) = C_NULL_PTR
    IF ( ALLOCATED(KELEM1) )  PK(3)  = C_LOC(KELEM1)
    IF ( ALLOCATED(KELEM2) )  PK(4)  = C_LOC(KELEM2)
    IF ( ALLOCATED(KELEM3) )  PK(5)  = C_LOC(KELEM3)
    IF ( ALLOCATED(FLALL1) )  PK(6)  = C_LOC(FLALL1)
    IF ( ALLOCATED(FLALL2) )  PK(7)  = C_LOC(FLALL2)
    IF ( ALLOCATED(FLALL3) )  PK(8)  = C_LOC(FLALL3)
    IF ( ALLOCATED(NM) )      PK(9)  = C_LOC(NM)
    IF ( ALLOCATED(DTSI) )    PK(10) = C_LOC(DTSI)
    IF ( ALLOCATED(ITERX) )   PK(11) = C_LOC(ITERX)
    !
    IPAR = 0
    IPAR(1)  = INT(NTH,  C_INT)
    IPAR(2)  = INT(NK,   C_INT)
    IPAR(3)  = INT(NSPEC, C_INT)
    IPAR(4)  = INT(np,   C_INT)
    IPAR(5)  = INT(npa,  C_INT)
    IPAR(6)  = INT(ne,   C_INT)
    IPAR(7)  = INT(NSEAL, C_INT)
    IPAR(8)  = INT(NSEALM, C_INT)
    IPAR(9)  = INT(NSEA, C_INT)
    IPAR(10) = INT(np_global, C_INT)
    IPAR(11) = INT(IMOD, C_INT)
    ISF = 0
    IF ( FSN )         ISF = ISF + 1
    IF ( FSPSI )       ISF = ISF + 2
    IF ( FSFCT )       ISF = ISF + 4
    IF ( FSNIMP )      ISF = ISF + 8
    IF ( FLCUR )       ISF = ISF + 16
    IF ( FSTOTALEXP )  ISF = ISF + 32
    IPAR(12) = INT(ISF, C_INT)
    IGF = 0
    IF ( FSBCCFL )     IGF = IGF + 1
#ifdef W3_REF1
    IGF = IGF + 1024
#endif
    IPAR(13) = INT(IGF, C_INT)
    IPAR(14) = INT(SIZE(PDLIB_POSI,2), C_INT)
    !
    RPAR(1) = 0.
#ifdef W3_REF1
    RPAR(1) = REFPARS(3)
#endif
    !
    IF (.NOT. ALLOCATED(KK_IPLG)) THEN
      ALLOCATE ( KK_IPLG(MAX(npa,1)), KK_IPGL(MAX(np_global,1)) )
    END IF
    IF ( npa > 0 )        KK_IPLG(1:npa) = iplg(1:npa)
    IF ( np_global > 0 )  KK_IPGL(1:np_global) = ipgl_npa(1:np_global)
    !
    IF (.NOT. ALLOCATED(KK_AC)) ALLOCATE ( KK_AC(npa), KK_U(NTH,npa) )
    KK_AC = 0.
    KK_U  = 0.
    !
    IERR = WW_PDLIB_EXPL_SETUP ( INT(IGRID, C_INT), IPAR, WW_PDLIB_EXPL_NIPAR, RPAR,             &
         WW_PDLIB_EXPL_NRPAR,                                                                   &
         C_LOC(INE), C_LOC(PDLIB_IEN), C_LOC(PDLIB_SI), C_LOC(PDLIB_CCON), C_LOC(KK_IPLG),      &
         C_LOC(KK_IPGL), C_LOC(PDLIB_IE_CELL), C_LOC(PDLIB_POS_CELL),                            &
         C_LOC(IOBP_LOC), C_LOC(IOBPD_LOC), C_LOC(IOBDP_LOC), C_LOC(IOBPA_LOC),                  &
         C_LOC(MAPSF), C_LOC(CLATS), C_LOC(ECOS), C_LOC(ESIN), C_LOC(MAPFS), C_LOC(SIG),         &
         C_LOC(CG), C_LOC(VA), C_LOC(CX), C_LOC(CY), C_LOC(DW), C_LOC(ISBPI), C_LOC(BBPI0),      &
         C_LOC(BBPIN), C_LOC(KK_AC), C_LOC(KK_U),                                               &
         PK(1), PK(2), PK(3), PK(4), PK(5), PK(6), PK(7), PK(8), PK(9), PK(10), PK(11),         &
         INT(MERGE(1,0,FLBPI), C_INT), INT(NBI, C_INT) )
    IF ( IERR /= 0_C_INT ) CALL FAILED ( IERR )
    LBOUND_E = .TRUE.
  END SUBROUTINE PDLIB_EXPL_BIND
  !/ ------------------------------------------------------------------- /
  !> The statement CALL PDLIB_W3XYPUG(ISPEC, FACX, FACY, DTG, VGX, VGY, UGDTUPDATE) of
  !> W3WAVE (w3wavemd.F90:2008) with its FSN / FSPSI schemes on Kokkos. The loop over
  !> ISPEC stays in W3WAVE, as in the Fortran.
  SUBROUTINE W3KOKKOS_PDLIB_XYPUG ( IMOD, ISP, FACX, FACY, DTG, VGX, VGY, LCALC )
    USE W3GDATMD, ONLY: IGRID
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: IMOD, ISP
    REAL, INTENT(IN)    :: FACX, FACY, DTG, VGX, VGY
    LOGICAL, INTENT(IN) :: LCALC
    INTEGER(C_INT)      :: IERR
    IF (.NOT. LBOUND_E) CALL PDLIB_EXPL_BIND ( IMOD )
    IERR = WW_PDLIB_XYPUG ( INT(IGRID, C_INT), INT(ISP, C_INT), HK_BOUNDARY_TIMES,              &
         HK_ALLREDUCE_MIN, HK_EXCHANGE_AC, FACX, FACY, DTG, INT(MERGE(1,0,LCALC), C_INT) )
    IF ( IERR /= 0_C_INT ) CALL FAILED ( IERR )
  END SUBROUTINE W3KOKKOS_PDLIB_XYPUG
  !/ ------------------------------------------------------------------- /
  !> The statement CALL PDLIB_W3XYPUG_BLOCK_EXPLICIT(IMOD, FACX, FACY, DTG, VGX, VGY,
  !> UGDTUPDATE) of W3WAVE (w3wavemd.F90:2038). RD1/RD2 are the dummies
  !> PDLIB_W3XYPUG_BLOCK_EXPLICIT passes to PDLIB_EXPLICIT_BLOCK (:2873-2879).
  SUBROUTINE W3KOKKOS_PDLIB_EXPL ( IMOD, FACX, FACY, DTG, VGX, VGY, LCALC )
    USE W3GDATMD, ONLY: IGRID
    USE W3WDATMD, ONLY: TIME
    USE W3ODATMD, ONLY: TBPI0, TBPIN, FLBPI
    USE W3TIMEMD, ONLY: DSEC21
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: IMOD
    REAL, INTENT(IN)    :: FACX, FACY, DTG, VGX, VGY
    LOGICAL, INTENT(IN) :: LCALC
    REAL                :: RD1, RD2
    INTEGER(C_INT)      :: IERR
    IF (.NOT. LBOUND_E) CALL PDLIB_EXPL_BIND ( IMOD )
    IF ( FLBPI ) THEN
      RD1  = DSEC21 ( TBPI0, TIME )
      RD2  = DSEC21 ( TBPI0, TBPIN )
    ELSE
      RD1  = 1.
      RD2  = 0.
    END IF
    IERR = WW_PDLIB_EXPL_BLOCK ( INT(IGRID, C_INT), HK_ALLREDUCE_MIN, HK_EXCHANGE_U,            &
         FACX, FACY, RD1, RD2, DTG, INT(MERGE(1,0,LCALC), C_INT) )
    IF ( IERR /= 0_C_INT ) CALL FAILED ( IERR )
  END SUBROUTINE W3KOKKOS_PDLIB_EXPL
  !/ ------------------------------------------------------------------- /
  !> The statement CALL PDLIB_W3XYPUG_BLOCK_IMPLICIT(IMOD, FACX, FACY, DTG, VGX, VGY, LCALC)
  !> of W3WAVE (w3wavemd.F90:2021) with its solver on Kokkos. LCALC is not read by
  !> PDLIB_JACOBI_GAUSS_SEIDEL_BLOCK (:5463-6406, read in the module); the boundary weights
  !> RD10, RD20 are DSEC21's as APPLY_BOUNDARY_CONDITION computes them (:5251-5253).
  SUBROUTINE W3KOKKOS_PDLIB_JGS ( IMOD, FACX, FACY, DTG, VGX, VGY, LCALC )
    USE W3GDATMD, ONLY: IGRID
    USE W3WDATMD, ONLY: TIME
    USE W3ODATMD, ONLY: TBPI0, TBPIN, FLBPI
    USE W3TIMEMD, ONLY: DSEC21
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: IMOD
    REAL, INTENT(IN)    :: FACX, FACY, DTG, VGX, VGY
    LOGICAL, INTENT(IN) :: LCALC
    REAL                :: RD10, RD20
    INTEGER(C_INT)      :: IERR
    IF (.NOT. LBOUND_) CALL PDLIB_BIND ( IMOD )
    RD10 = 1.
    RD20 = 0.
    IF ( FLBPI ) THEN
      RD10 = DSEC21 ( TBPI0, TIME )
      RD20 = DSEC21 ( TBPI0, TBPIN )
    END IF
    IERR = WW_PDLIB_JGS_SOLVE ( INT(IGRID, C_INT), HK_EXCHANGE_VA_ZERO,                         &
         HK_EXCHANGE_U_JAC, HK_ALLREDUCE_INT, HK_ALLREDUCE_NORM, HK_REPORT,                     &
         DTG, FACX, FACY, VGX, VGY, RD10, RD20 )
    IF ( IERR /= 0_C_INT ) CALL FAILED ( IERR )
  END SUBROUTINE W3KOKKOS_PDLIB_JGS
  !/ ------------------------------------------------------------------- /
  !> A failed binding or solve stops the model (the driver's branches and the Fortran's are
  !> one; a mismatch is a defect, not a fallback).
#endif
  !/ ------------------------------------------------------------------- /
  SUBROUTINE FAILED ( CODE )
    USE W3ODATMD, ONLY: NDSE
    USE W3SERVMD, ONLY: EXTCDE
    IMPLICIT NONE
    INTEGER(C_INT), INTENT(IN) :: CODE
    WRITE (NDSE,'(A,I0)') '*** WAVEWATCH III ERROR IN W3KOKKOS_PDLIBMD : '//                     &
         'KOKKOS PDLIB SOLVER FAILED, CODE ', CODE
    CALL EXTCDE ( 1 )
  END SUBROUTINE FAILED
END MODULE W3KOKKOS_PDLIBMD

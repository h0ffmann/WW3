!/ ------------------------------------------------------------------- /
!> @file w3kokkosmd.F90
!> @brief WAVEWATCH III's interface to the C++/Kokkos source-term port.
!>
!> Binds kokkos/src/fortran_iface/ww_kokkos_c.hpp, one INTERFACE block per
!> declaration in that header. Nothing is computed here: the module is a contract,
!> plus the one switch the model reads.
!>
!> Written to be dropped into WW3/model/src unchanged -- see
!> kokkos/src/fortran_iface/PATCH.md for the caller side (w3srcemd.F90, w3initmd.F90,
!> src_list.cmake, switches.json). Hence the WW3 house style, the LGPL header and
!> the absence of any dependency on the rest of this lab.
!>
!> Calling order:
!>
!>     CALL WW_KOKKOS_LOCAL_RANK ( RANK, NRANKS )
!>                                           ! under MPI, before WW_KOKKOS_INIT:
!>                                           ! the node-local rank and size
!>     IERR = WW_KOKKOS_INIT ( -1 )          ! once per process, W3INIT
!>     CALL W3KOKKOS_SETUP                   ! sets KOKKOS_SNL1
!>     IERR = WW_SNL1_INIT ( NK, NTH, ..., SIG(1) )
!>                                           ! once per process -- ONE grid; note
!>                                           ! SIG(1), not SIG (see remark 4)
!>     CALL WW_SNL1 ( NPTS, A, CG, KDMEAN, S, D )   ! per source-term call
!>     ...
!>     CALL WW_KOKKOS_FINALIZE               ! once, at W3WAVE teardown
!>
!> Error handling: WW_SNL1 is a SUBROUTINE because a Fortran CALL cannot inspect a
!> return value; its status is WW_SNL1_LAST_ERROR(), 0 for success. The C++ side
!> guarantees that no exception ever crosses the boundary, so a non-zero code is
!> the only way a failure is reported and it must not be ignored.
!>
!> Precision: every REAL here is REAL(C_FLOAT), matching WW3's default REAL. A WW3
!> built with an 8-byte default REAL needs a different ABI, not a KIND change.
!>
!> SPDX-License-Identifier: LGPL-3.0-or-later
!>
! The switch sets each W3WAVE support translation covers (ww3-gpu,
! docs/W3WAVE_SUPPORT_KOKKOS_PLAN_202610.md): outside them the flag stays off.
#ifdef W3_SHRD
#define W3KOKKOS_HAS_GATH
#endif
#if defined(W3_WNT1) && !defined(W3_WNT0) && !defined(W3_WNT2) && !defined(W3_OASACM) && !defined(W3_MGW) && !defined(W3_SMC) && !defined(W3_WCOR) && !defined(W3_STAB2)
#define W3KOKKOS_HAS_UWND
#endif
#ifdef W3_IC0
#define W3KOKKOS_HAS_UTRN
#endif
#ifdef W3_PR3
#define W3KOKKOS_HAS_PR3
#endif
MODULE W3KOKKOSMD
  !/
  !/                  +-----------------------------------+
  !/                  | WAVEWATCH III           NOAA/NCEP |
  !/                  |          Kokkos port              |
  !/                  |                        FORTRAN 90 |
  !/                  | Last update :         15-Sep-2026 |
  !/                  +-----------------------------------+
  !/
  !/    15-Sep-2026 : Origination.                        ( version 7.14 )
  !/
  !  1. Purpose :
  !
  !     ISO_C_BINDING interface to the Kokkos port of the source terms, and the
  !     run-time switch that selects it.
  !
  !  2. Variables and types :
  !
  !      Name        Type  Scope    Description
  !     ----------------------------------------------------------------
  !      KOKKOS_SNL1 Log.  Public   Use the Kokkos DIA instead of W3SNL1.
  !     ----------------------------------------------------------------
  !
  !  3. Subroutines and functions :
  !
  !      Name              Type  Scope    Description
  !     ----------------------------------------------------------------
  !      W3KOKKOS_SETUP    Subr. Public   Read the switches from the shim.
  !      W3KOKKOS_REGISTER Subr. Public   Add a unit's part to the parts line.
  !      WW_KOKKOS_INIT    Func. Public   bind(C) ww_kokkos_init
  !      WW_KOKKOS_FINALIZE Subr. Public  bind(C) ww_kokkos_finalize
  !      WW_SNL1_INIT      Func. Public   bind(C) ww_snl1_init
  !      WW_SNL1           Subr. Public   bind(C) ww_snl1
  !      WW_SNL1_ENABLED   Func. Public   bind(C) ww_snl1_enabled
  !      WW_SNL1_LAST_ERROR Func. Public  bind(C) ww_snl1_last_error
  !     ----------------------------------------------------------------
  !
  !  4. Remarks :
  !
  !     The arrays passed to WW_SNL1 are assumed-size, so what reaches C is the
  !     address of the first element and the Fortran column-major order is kept.
  !     A(NSPEC,NPTS), CG(NK,NPTS), KDMEAN(NPTS), S(NSPEC,NPTS), D(NSPEC,NPTS).
  !
  !     Assumed-size dummies also mean the *lower bound of the actual argument is
  !     lost*. W3GDATMD allocates SIG(0:MK+1) (w3gdatmd.F90:2066), so passing the
  !     bare name SIG to WW_SNL1_INIT hands over SIG(0) and builds every
  !     quadruplet one frequency bin low. Pass SIG(1), which is WW3's own idiom.
  !     The same applies to any array whose lower bound is not 1; CG1 inside
  !     W3SRCE is declared CG1(NK) and is safe.
  !
  !     Three properties of the shim's contexts:
  !
  !       a) One context per grid. The shim keeps its tables in a map keyed by
  !          the grid index (snl1_shim.cpp, contexts()); W3INIT calls
  !          WW_SNL1_INIT with IMOD, so each grid of a ww3_multi run gets its
  !          own NK*NTH tables and adding a grid moves no other grid's context.
  !       b) One caller at a time. Nothing in the shim is locked, so concurrent
  !          WW_SNL1 calls are undefined behaviour. W3SRCE is called from inside
  !          !$OMP PARALLEL regions under W3_OMPG and W3_OMP0, so a phase-1
  !          caller either serialises the call (!$OMP CRITICAL) or runs without
  !          those switches. See PATCH.md.
  !       c) Every call copies host->device and back, so calling it once per sea
  !          point pays that cost once per sea point. Phase 2 removes it.
  !
  !/ ------------------------------------------------------------------- /
  USE, INTRINSIC :: ISO_C_BINDING, ONLY: C_INT, C_FLOAT, C_DOUBLE, C_INT8_T, &
       C_CHAR, C_NULL_CHAR, C_PTR, C_LOC, C_NULL_PTR
  !
  IMPLICIT NONE
  !
  PUBLIC
  !
  !/ ------------------------------------------------------------------- /
  !/ Parameter list
  !/
  !> Use the Kokkos DIA in place of W3SNL1. Set by W3KOKKOS_SETUP from the
  !> environment variable WW_KOKKOS_SNL1 as read by WW_KOKKOS_INIT; .FALSE. until
  !> then, so a model that never calls the set-up keeps its Fortran source terms.
  !> Every flag is resolved by ww_kokkos_flag (part_flags.cpp): WW_KOKKOS_<PART>
  !> when set, else WW_KOKKOS_ALL=1 for all, else off. The "parity:" note on each
  !> is a judgement (⚠) unless it names a measurement; PATCH.md has the reasoning.
  !> parity: measured on CPU (v, bit-identical, smoke, full, 100-entry matrix,
  !> 2026-10-15); GPU ⚠ never run.
  LOGICAL :: KOKKOS_SNL1 = .FALSE.
  !> Kokkos W3SDS4, W3SIN4, W3SPR4: WW_KOKKOS_SDS4/SIN4/SPR4=1, read likewise.
  !> parity: measured on CPU (v, smoke 2026-10-16, with ST4_TABLES, byte-identical,
  !> 2339/6838/6660 spectra); GPU ⚠ libdevice expf/logf/tanhf/powf are not glibc's.
  LOGICAL :: KOKKOS_SDS4 = .FALSE., KOKKOS_SIN4 = .FALSE.,             &
             KOKKOS_SPR4 = .FALSE.
  !> Kokkos W3SRCE (with every source term it calls): WW_KOKKOS_SRCE=1.
  !> parity: measured on CPU (v, WW_KOKKOS_ALL=1 2026-10-16, byte-identical, smoke 2161
  !> and full 230100 spectra); GPU ⚠ logf/tanhf/sincosf from libdevice.
  LOGICAL :: KOKKOS_SRCE = .FALSE.
  !> WW_KOKKOS_STRICT=1 (PATCH.md section 24): a part asked on Kokkos that would
  !> run the Fortran stops the model (KOKKOS_FALLBACK). Set by W3KOKKOS_SETUP.
  LOGICAL, SAVE :: KOKKOS_STRICT = .FALSE.
  !> The shim's counter of W3SRCE steps left on the Fortran by W3KOKKOS_SRCE_STEP.
  INTEGER(C_INT), SAVE :: KOKKOS_SRCE_SLOT = -1_C_INT
  !> W3WAVE's support routines, WW_KOKKOS_<NAME>=1 (W3KOKKOS_SETUP); each stays
  !> off on a switch file its translation does not cover.
  !> GATH, SCAT: measured on CPU (v, full 2026-10-16, 13824 calls each, byte-identical);
  !>   pure copies, no arithmetic, so any backend; GPU ⚠ never run.
  !> UWND: measured on CPU (v, smoke and full 2026-10-16, byte-identical, 2161 and 25
  !>   calls); GPU ⚠
  !>   atan2f/fmodf/sincosf from libdevice.
  !> UTRN: likely ⚠ judgement (expf, minss/maxss order kept); smoke and full ran
  !>   only TRFLAG = 0 (1 call each, byte-identical); GPU ⚠ expf.
  !> DZXY: measured on CPU (v, full 2026-10-16, 1 call, byte-identical); no libm call;
  !>   GPU ⚠ never run (needs --fmad=false; NaN payload order, port report).
  !> MAP3, MAPT: measured on CPU (v, full 2026-10-16, 1 call each, 120x80, byte-identical);
  !>   integers and minss only; GPU ⚠ never run.
  !> DISTAB: measured on CPU (v, smoke 2026-10-16, 0 of 246 table values differ);
  !>   GPU ⚠ tanhf/coshf/sinhf from libdevice.
  LOGICAL :: KOKKOS_GATH = .FALSE., KOKKOS_SCAT = .FALSE.,             &
             KOKKOS_UWND = .FALSE., KOKKOS_UTRN = .FALSE.,             &
             KOKKOS_DZXY = .FALSE., KOKKOS_MAP3 = .FALSE.,             &
             KOKKOS_MAPT = .FALSE., KOKKOS_DISTAB = .FALSE.
#ifdef W3_KOKKOS
#ifdef W3KOKKOS_HAS_GATH
  LOGICAL, PARAMETER, PRIVATE :: HAS_GATH = .TRUE.
#else
  LOGICAL, PARAMETER, PRIVATE :: HAS_GATH = .FALSE.
#endif
#ifdef W3KOKKOS_HAS_UWND
  LOGICAL, PARAMETER, PRIVATE :: HAS_UWND = .TRUE.
#else
  LOGICAL, PARAMETER, PRIVATE :: HAS_UWND = .FALSE.
#endif
#ifdef W3KOKKOS_HAS_UTRN
  LOGICAL, PARAMETER, PRIVATE :: HAS_UTRN = .TRUE.
#else
  LOGICAL, PARAMETER, PRIVATE :: HAS_UTRN = .FALSE.
#endif
#ifdef W3KOKKOS_HAS_PR3
  LOGICAL, PARAMETER, PRIVATE :: HAS_PR3 = .TRUE.
#else
  LOGICAL, PARAMETER, PRIVATE :: HAS_PR3 = .FALSE.
#endif
  !/
  !/ The part registry (kokkos/src/fortran_iface/PATCH.md, section 9). A wiring
  !/ unit in its own module w3kokkos_<unit>md.F90 calls W3KOKKOS_REGISTER once per
  !/ part from its W3KOKKOS_<UNIT>_SETUP, and W3KOKKOS_REPORT prints every
  !/ registered part after the parts of this module, so a new unit edits no
  !/ shared list. Registering a name again (W3INIT runs once per grid) updates it.
  !/
  INTEGER, PARAMETER, PRIVATE :: KOKKOS_MAXREG = 128
  INTEGER, SAVE, PRIVATE      :: KOKKOS_NREG = 0
  CHARACTER(LEN=24), SAVE, PRIVATE :: KOKKOS_REGNAME(KOKKOS_MAXREG) = ''
  LOGICAL, SAVE, PRIVATE      :: KOKKOS_REGON(KOKKOS_MAXREG) = .FALSE.
#endif
#ifdef W3_ST0
  !> Kokkos W3SPR0: WW_KOKKOS_SPR0=1, read by W3KOKKOS_SETUP.
  !> parity: likely on CPU ⚠ judgement (sqrtf only, sums in Fortran order); not run.
  LOGICAL :: KOKKOS_SPR0 = .FALSE.
  !/
  !/ ST0 packet indices and array ids, 0-based as WwSt0Rpar, WwSt0Ipar and
  !/ WwSt0Array of ww_kokkos_c.hpp.
  !/
  INTEGER, PARAMETER :: R0_FTE = 0, R0_FTF = 1, R0_FTWN = 2, NR0PAR = 3
  INTEGER, PARAMETER :: I0_NK = 0, I0_NTH = 1, I0_NSPEC = 2, NI0PAR = 3
  INTEGER, PARAMETER :: A0_SIG = 0, A0_DDEN = 1
#endif
#if defined(W3_FLX1) || defined(W3_FLX2) || defined(W3_FLX3) || defined(W3_FLX4) || defined(W3_FLX5)
  !> Kokkos W3FLX1..W3FLX5: WW_KOKKOS_FLX1..FLX5=1. Only the flag of the
  !> compiled W3_FLXn has an effect.
  !> parity: ⚠ judgement, CPU likely (expf/logf/powf/tanhf glibc, libmvec loops
  !> reproduced, __powisf2 kept); GPU unlikely (libdevice); not run.
  LOGICAL :: KOKKOS_FLX1 = .FALSE., KOKKOS_FLX2 = .FALSE.,             &
             KOKKOS_FLX3 = .FALSE., KOKKOS_FLX4 = .FALSE.,             &
             KOKKOS_FLX5 = .FALSE.
#endif
#ifdef W3_ST6
  !> Kokkos W3SWL6: WW_KOKKOS_SWL6=1, read by W3KOKKOS_SETUP.
  !> parity: likely on CPU ⚠ judgement (sqrtf, libmvec loop reproduced); not run.
  LOGICAL :: KOKKOS_SWL6 = .FALSE.
  !/
  !/ SWL packet indices and array ids, 0-based as WwSwlRpar, WwSwlIpar and
  !/ WwSwlArray of ww_kokkos_c.hpp.
  !/
  INTEGER, PARAMETER :: SWL_R_DTH = 0, SWL_R_SWL6B1 = 1, SWL_NRPAR = 2
  INTEGER, PARAMETER :: SWL_I_NK = 0, SWL_I_NTH = 1, SWL_I_NSPEC = 2,  &
       SWL_I_SWL6CSTB1 = 3, SWL_NIPAR = 4
  INTEGER, PARAMETER :: SWL_A_SIG = 0, SWL_A_DDEN = 1
#endif
  !/
  !/ W3SRCE packet indices, 0-based as in ww_kokkos/srce_params.hpp.
  !/
  INTEGER, PARAMETER :: RS_DMIN = 0, RS_DTMAX = 1, RS_DTMIN = 2,       &
       RS_FACTI1 = 3, RS_FACTI2 = 4, RS_FACHFA = 5, RS_FACP = 6,        &
       RS_XFLT = 7, RS_XREL = 8, RS_FHMAX = 9, RS_FFXFM = 10,           &
       RS_FFXPM = 11, RS_FFXFA = 12, RS_ICESCALES = 13,                 &
       RS_SLNC1 = RS_ICESCALES + 4, RS_FSPM = RS_SLNC1 + 1,             &
       RS_FSHF = RS_SLNC1 + 2, RS_SBTC1 = RS_SLNC1 + 3,                 &
       RS_SDBC1 = RS_SLNC1 + 4, RS_SDBC2 = RS_SLNC1 + 5,                &
       RS_FACSD = RS_SLNC1 + 6, RS_FTTR = RS_SLNC1 + 7,                 &
       RS_FLDALPHA = RS_SLNC1 + 8, RS_TAIL_LEV = RS_SLNC1 + 9,          &
       RS_TAIL_TRAN1 = RS_SLNC1 + 10, RS_TAIL_TRAN2 = RS_SLNC1 + 11,    &
       NRSPAR = RS_SLNC1 + 12
  INTEGER, PARAMETER :: IS_NK = 0, IS_NTH = 1, IS_NSPEC = 2,           &
       IS_IQTPE = 3, IS_IICEDISP = 4, IS_IC_NUMERICS = 5, IS_FDONLY = 6, &
       IS_LAB_SWITCH = 7, IS_LN1 = 8, IS_SEED = 9, IS_FLD2 = 10,        &
       IS_TAIL_ID = 11, NISPAR = 12
  INTEGER, PARAMETER :: REF1_R_SX = 0, REF1_R_SY = 1, REF1_R_REFPARS = 2, &
       REF1_NRPAR = 12
  INTEGER, PARAMETER :: REF1_I_NK = 0, REF1_I_NTH = 1, REF1_I_NSPEC = 2, &
       REF1_I_GTYPE = 3, REF1_I_FLAGLL = 4, REF1_NIPAR = 5
  !/
  !/ WW_SRCE_BATCH packet rows, 0-based as WwSrceBatchIn and WwSrceBatchScal
  !/ in ww_kokkos_c.hpp: PIN(SRCEB_I_X+1, IP), PSC(SRCEB_S_X+1, IP).
  !/
  INTEGER, PARAMETER :: SRCEB_I_D_INP = 0, SRCEB_I_U10ABS = 1,         &
       SRCEB_I_U10DIR = 2, SRCEB_I_AS = 3, SRCEB_I_ICE = 4,             &
       SRCEB_I_DAIR = 5, SRCEB_I_COEF = 6, SRCEB_NPIN = 7
  INTEGER, PARAMETER :: SRCEB_S_USTAR = 0, SRCEB_S_USTDIR = 1,         &
       SRCEB_S_TAUWX = 2, SRCEB_S_TAUWY = 3, SRCEB_S_DTDYN = 4,         &
       SRCEB_S_FCUT = 5, SRCEB_S_TAUOX = 6, SRCEB_S_TAUOY = 7,          &
       SRCEB_S_TAUWIX = 8, SRCEB_S_TAUWIY = 9, SRCEB_S_TAUWNX = 10,     &
       SRCEB_S_TAUWNY = 11, SRCEB_S_PHIAW = 12, SRCEB_S_CHARN = 13,     &
       SRCEB_S_TWS = 14, SRCEB_S_PHIOC = 15, SRCEB_S_PHIBBL = 16,       &
       SRCEB_S_PHICE = 17, SRCEB_S_TAUOCX = 18, SRCEB_S_TAUOCY = 19,    &
       SRCEB_S_WNMEAN = 20, SRCEB_S_FPI = 21, SRCEB_NPSC = 22
  !/
  !/ ST4 packet indices, 0-based as in ww_kokkos/st4_params.hpp and
  !/ st4_arrays.hpp: Fortran RPAR(R_X+1). Change them only with those headers.
  !/
  INTEGER, PARAMETER :: R_DTH = 0, R_XFR = 1, R_FTE = 2, R_FTF = 3,    &
       R_AAIRCMIN = 4, R_AAIRGB = 5, R_IGPARS5 = 6,                    &
       R_WWNMEANPTAIL = 7, R_SSTXFTFTAIL = 8, R_AALPHA = 9,            &
       R_BBETA = 10, R_ZZ0MAX = 11, R_ZZ0RAT = 12, R_ZZALP = 13,       &
       R_SSINTHP = 14, R_TTAUWSHELTER = 15, R_SSWELLF = 16,            &
       R_SSDSC = R_SSWELLF + 7, R_SSDSBR = R_SSDSC + 21,               &
       R_SINTAILPAR = R_SSDSBR + 1, R_SSDSP = R_SINTAILPAR + 5,        &
       R_WWNMEANP = R_SSDSP + 1, R_SSTXFTWN = R_SSDSP + 2,             &
       R_SSDSBRF1 = R_SSDSP + 3, R_SSDSBINT = R_SSDSP + 4,             &
       R_SSDSBCK = R_SSDSP + 5, R_SSDSHCK = R_SSDSP + 6,               &
       R_SSDSABK = R_SSDSP + 7, R_SSDSPBK = R_SSDSP + 8,               &
       R_CAPCHNK = R_SSDSP + 9, R_ZZWND = R_CAPCHNK + 10,              &
       R_SSDSCOS = R_ZZWND + 1, R_SSDSDTH = R_ZZWND + 2,               &
       R_SSDSBT = R_ZZWND + 3, R_SSDSBM = R_ZZWND + 4,                 &
       R_DELUST = R_SSDSBM + 5, R_DELALP = R_DELUST + 1,               &
       R_DELTAUW = R_DELUST + 2, R_DELU = R_DELUST + 3,                &
       R_DELTAIL = R_DELUST + 4, R_DELAB = R_DELUST + 5,               &
       NRPAR = R_DELUST + 6
  INTEGER, PARAMETER :: I_NK = 0, I_NTH = 1, I_NSPEC = 2, I_MK = 3,    &
       I_MTH = 4, I_MSPEC = 5, I_STAB3 = 6, I_IG1 = 7, I_FLX5 = 8,     &
       NIPAR = 9
  INTEGER, PARAMETER :: A_SIG = 0, A_SIG2 = 1, A_DSIP = 2, A_DDEN = 3, &
       A_DDEN2 = 4, A_ESIN = 5, A_ECOS = 6, A_TH = 7,                  &
       A_SATWEIGHTS = 8, A_CUMULW = 9, A_DCKI = 10, A_QBI = 11,        &
       A_SATINDICES = 12, A_IKTAB = 13, A_TAUT = 14, A_TAUHFT = 15,    &
       A_TAUHFT2 = 16, A_FWTABLE = 17, NARRAYS = 18
  !/
#if defined(W3_FLX1) || defined(W3_FLX2) || defined(W3_FLX3) || defined(W3_FLX4) || defined(W3_FLX5)
  !/ FLX packet indices, 0-based as WwFlxRpar, WwFlxIpar, WwFlxArray in
  !/ ww_kokkos_c.hpp ("FLX"): Fortran RPAR(FR_X+1).
  !/
  INTEGER, PARAMETER :: FR_CINXSI = 0, FR_CD_MAX = 1, FR_FLX4A0 = 2,   &
       FR_DSIE = 3, NFRPAR = 4
  INTEGER, PARAMETER :: FI_FLX = 0, FI_NITTIN = 1, FI_CAP_ID = 2,      &
       FI_N1MAX = 3, NFIPAR = 4
  INTEGER, PARAMETER :: FA_EWN1 = 0
  !/
#endif
  !/ ------------------------------------------------------------------- /
  !/ The C ABI. One block per declaration of ww_kokkos_c.hpp.
  !/
  ! Matches ww_srce_ref1_point in resident_c.hpp.
  TYPE, BIND(C), PRIVATE :: SRCE_REF1_POINT
    REAL(C_DOUBLE) :: SI
    REAL(C_FLOAT)  :: REFLC(4), CLATS, HPFAC, HQFAC, TRNX, TRNY, BERG
    INTEGER(C_INT) :: REFLD(6), IOBP, RESERVED
  END TYPE SRCE_REF1_POINT

  INTERFACE
     !
     !> Start the Kokkos runtime. COMM_F is an MPI_Comm_c2f handle or -1;
     !> it is ignored: the device comes from WW_KOKKOS_DEVICE_ID, else from
     !> the node-local rank of WW_KOKKOS_LOCAL_RANK, else 0.
     !> Idempotent. Returns 0 on success.
     INTEGER(C_INT) FUNCTION WW_KOKKOS_INIT ( COMM_F )                  &
          BIND(C, NAME='ww_kokkos_init')
       IMPORT :: C_INT
       INTEGER(C_INT), VALUE :: COMM_F
     END FUNCTION WW_KOKKOS_INIT
     !
     !> The node-local rank and size, from MPI_COMM_SPLIT_TYPE of
     !> MPI_COMM_WORLD with MPI_COMM_TYPE_SHARED in W3INIT. Call before
     !> WW_KOKKOS_INIT; without it the rank is 0 of 1. An out-of-range pair
     !> is reported and ignored.
     SUBROUTINE WW_KOKKOS_LOCAL_RANK ( RANK, NRANKS )                   &
          BIND(C, NAME='ww_kokkos_local_rank')
       IMPORT :: C_INT
       INTEGER(C_INT), VALUE :: RANK, NRANKS
     END SUBROUTINE WW_KOKKOS_LOCAL_RANK
     !
     !> Release the shim's buffers and shut Kokkos down if, and only if,
     !> WW_KOKKOS_INIT started it.
     SUBROUTINE WW_KOKKOS_FINALIZE ( ) BIND(C, NAME='ww_kokkos_finalize')
     END SUBROUTINE WW_KOKKOS_FINALIZE
     !
     !> Build the INSNL1 quadruplet tables for one spectral grid. SIG is
     !> SIG(1:NK) -- pass SIG(1), not SIG, when the actual argument's lower
     !> bound is 0 -- and is copied. One grid per process in phase 1: a second
     !> call replaces the first grid's tables. Returns 0 on success.
     INTEGER(C_INT) FUNCTION WW_SNL1_INIT                                &
          ( IGRID, NK, NTH, XFR, DTH, LAM, SNLC1, KDCON, KDMN,           &
            SNLS1, SNLS2, SNLS3, FACHFE, SIG )                           &
          BIND(C, NAME='ww_snl1_init')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NK, NTH
       REAL(C_FLOAT),  VALUE           :: XFR, DTH, LAM, SNLC1, KDCON,   &
                                          KDMN, SNLS1, SNLS2, SNLS3,     &
                                          FACHFE
       REAL(C_FLOAT),  INTENT(IN)      :: SIG(*)
     END FUNCTION WW_SNL1_INIT
     !
     !> W3SNL1 for NPTS sea points in one launch. S and D are overwritten, not
     !> accumulated. Status in WW_SNL1_LAST_ERROR().
     SUBROUTINE WW_SNL1 ( IGRID, NPTS, A, CG, KDMEAN, S, D )             &
          BIND(C, NAME='ww_snl1')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NPTS
       REAL(C_FLOAT),  INTENT(IN)      :: A(*), CG(*), KDMEAN(*)
       REAL(C_FLOAT),  INTENT(OUT)     :: S(*), D(*)
     END SUBROUTINE WW_SNL1
     !
     !> 1 if WW_KOKKOS_SNL1=1 was set when WW_KOKKOS_INIT ran, else 0.
     INTEGER(C_INT) FUNCTION WW_SNL1_ENABLED ( )                         &
          BIND(C, NAME='ww_snl1_enabled')
       IMPORT :: C_INT
     END FUNCTION WW_SNL1_ENABLED
     !
     !> Status of the last WW_SNL1_INIT or WW_SNL1 call; 0 means success.
     INTEGER(C_INT) FUNCTION WW_SNL1_LAST_ERROR ( )                      &
          BIND(C, NAME='ww_snl1_last_error')
       IMPORT :: C_INT
     END FUNCTION WW_SNL1_LAST_ERROR
     !
     !> ST4. Every per-point scalar is an array of NPTS; every OUT array is
     !> copied in as well (INTENT(INOUT)); LLWS crosses as INTEGER 0/1.
     INTEGER(C_INT) FUNCTION WW_ST4_INIT ( IGRID, RPAR, NR, IPAR, NI )   &
          BIND(C, NAME='ww_st4_init')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NR, NI
       REAL(C_FLOAT),  INTENT(IN)      :: RPAR(*)
       INTEGER(C_INT), INTENT(IN)      :: IPAR(*)
     END FUNCTION WW_ST4_INIT
     !
     INTEGER(C_INT) FUNCTION WW_ST4_SET_REAL ( IGRID, ID, X, RANK, LB,   &
          EXT ) BIND(C, NAME='ww_st4_set_real')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, ID, RANK
       REAL(C_FLOAT),  INTENT(IN)      :: X(*)
       INTEGER(C_INT), INTENT(IN)      :: LB(*), EXT(*)
     END FUNCTION WW_ST4_SET_REAL
     !
     INTEGER(C_INT) FUNCTION WW_ST4_SET_INT ( IGRID, ID, X, RANK, LB,    &
          EXT ) BIND(C, NAME='ww_st4_set_int')
       IMPORT :: C_INT
       INTEGER(C_INT), VALUE           :: IGRID, ID, RANK
       INTEGER(C_INT), INTENT(IN)      :: X(*), LB(*), EXT(*)
     END FUNCTION WW_ST4_SET_INT
     !
     INTEGER(C_INT) FUNCTION WW_ST4_COMMIT ( IGRID )                     &
          BIND(C, NAME='ww_st4_commit')
       IMPORT :: C_INT
       INTEGER(C_INT), VALUE           :: IGRID
     END FUNCTION WW_ST4_COMMIT
     !
     SUBROUTINE WW_SDS4 ( IGRID, NPTS, A, K, CG, USTAR, USDIR, DEPTH,    &
          DAIR, DLWMEAN, FLOGRD57, FLOGRD58, SRHS, DDIAG, BRLAMBDA,      &
          WHITECAP ) BIND(C, NAME='ww_sds4')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NPTS, FLOGRD57, FLOGRD58
       REAL(C_FLOAT),  INTENT(IN)      :: A(*), K(*), CG(*), USTAR(*),   &
                                          USDIR(*), DEPTH(*), DAIR(*),   &
                                          DLWMEAN(*)
       REAL(C_FLOAT),  INTENT(INOUT)   :: SRHS(*), DDIAG(*),             &
                                          BRLAMBDA(*), WHITECAP(*)
     END SUBROUTINE WW_SDS4
     !
     SUBROUTINE WW_SIN4 ( IGRID, NPTS, A, CG, K, U, USTAR, DRAT, AS,     &
          USDIR, Z0, CD, TAUWX, TAUWY, TAUWNX, TAUWNY, S, D, LLWS )      &
          BIND(C, NAME='ww_sin4')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NPTS
       REAL(C_FLOAT),  INTENT(IN)      :: A(*), CG(*), K(*), U(*),       &
                                          USTAR(*), DRAT(*), AS(*),      &
                                          USDIR(*), Z0(*), CD(*)
       REAL(C_FLOAT),  INTENT(INOUT)   :: TAUWX(*), TAUWY(*), TAUWNX(*), &
                                          TAUWNY(*), S(*), D(*)
       INTEGER(C_INT), INTENT(INOUT)   :: LLWS(*)
     END SUBROUTINE WW_SIN4
     !
     SUBROUTINE WW_SPR4 ( IGRID, NPTS, A, CG, WN, U, UDIR, TAUWX, TAUWY, &
          LLWS, USTAR, USDIR, EMEAN, FMEAN, FMEAN1, WNMEAN, AMAX, CD,    &
          Z0, CHARN, FMEANWS, DLWMEAN ) BIND(C, NAME='ww_spr4')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NPTS
       REAL(C_FLOAT),  INTENT(IN)      :: A(*), CG(*), WN(*), U(*),      &
                                          UDIR(*), TAUWX(*), TAUWY(*)
       INTEGER(C_INT), INTENT(IN)      :: LLWS(*)
       REAL(C_FLOAT),  INTENT(INOUT)   :: USTAR(*), USDIR(*), EMEAN(*),  &
                                          FMEAN(*), FMEAN1(*), WNMEAN(*),&
                                          AMAX(*), CD(*), Z0(*),         &
                                          CHARN(*), FMEANWS(*),          &
                                          DLWMEAN(*)
     END SUBROUTINE WW_SPR4
     !
     !> W3SRCE. Needs WW_SNL1_INIT and WW_ST4_COMMIT done for IGRID. SIG,
     !> DDEN are (1:NK), ECOS, ESIN, MAPWN (1:NSPEC); copied.
     INTEGER(C_INT) FUNCTION WW_SRCE_INIT ( IGRID, RPAR, NR, IPAR, NI,  &
          SIG, DDEN, ECOS, ESIN, MAPWN ) BIND(C, NAME='ww_srce_init')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NR, NI
       REAL(C_FLOAT),  INTENT(IN)      :: RPAR(*), SIG(*), DDEN(*),      &
                                          ECOS(*), ESIN(*)
       INTEGER(C_INT), INTENT(IN)      :: IPAR(*), MAPWN(*)
     END FUNCTION WW_SRCE_INIT
     INTEGER(C_INT) FUNCTION WW_SRCE_REF1_INIT ( IGRID, RPAR, NR, IPAR, NI, SIG ) &
          BIND(C, NAME='ww_srce_ref1_init')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NR, NI
       REAL(C_FLOAT), INTENT(IN)       :: RPAR(*), SIG(*)
       INTEGER(C_INT), INTENT(IN)      :: IPAR(*)
     END FUNCTION WW_SRCE_REF1_INIT
     !
     !> W3SRCE(srce_direct, ...) for one point, the arguments the lab switch
     !> reads. SHAVE crosses as INTEGER 0/1. Status in WW_SRCE_LAST_ERROR().
     SUBROUTINE WW_SRCE ( IGRID, IT, INFLAGS24, FLOGRD57, FLOGRD58,      &
          SPEC, WN1, CG1, D_INP, U10ABS, U10DIR, AS, ICE, DTG, DAIR,     &
          COEF, USTAR, USTDIR, TAUWX, TAUWY, DTDYN, FCUT, TAUOX, TAUOY,  &
          TAUWIX, TAUWIY, TAUWNX, TAUWNY, PHIAW, CHARN, TWS, PHIOC,      &
          WHITECAP, PHIBBL, TAUBBL, TAUICE, PHICE, TAUOCX, TAUOCY,       &
          WNMEAN, FPI, SHAVE ) BIND(C, NAME='ww_srce')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, IT, INFLAGS24,          &
                                          FLOGRD57, FLOGRD58
       REAL(C_FLOAT),  VALUE           :: D_INP, U10ABS, U10DIR, AS,     &
                                          ICE, DTG, DAIR, COEF
       REAL(C_FLOAT),  INTENT(IN)      :: WN1(*), CG1(*)
       REAL(C_FLOAT),  INTENT(INOUT)   :: SPEC(*), USTAR, USTDIR, TAUWX, &
                                          TAUWY, DTDYN, FCUT, TAUOX,     &
                                          TAUOY, TAUWIX, TAUWIY, TAUWNX, &
                                          TAUWNY, PHIAW, CHARN, TWS,     &
                                          PHIOC, WHITECAP(*), PHIBBL,    &
                                          TAUBBL(*), TAUICE(*), PHICE,   &
                                          TAUOCX, TAUOCY, WNMEAN, FPI
       INTEGER(C_INT), INTENT(INOUT)   :: SHAVE
     END SUBROUTINE WW_SRCE
     !
     !> W3SRCE(srce_direct, ...) for one point with its W3SREF inputs.
     SUBROUTINE WW_SRCE_REF1 ( IGRID, IT, INFLAGS24, FLOGRD57, FLOGRD58, &
          SPEC, WN1, CG1, D_INP, U10ABS, U10DIR, AS, ICE, DTG, DAIR,     &
          COEF, USTAR, USTDIR, TAUWX, TAUWY, DTDYN, FCUT, TAUOX, TAUOY,  &
          TAUWIX, TAUWIY, TAUWNX, TAUWNY, PHIAW, CHARN, TWS, PHIOC,      &
          WHITECAP, PHIBBL, TAUBBL, TAUICE, PHICE, TAUOCX, TAUOCY,       &
          WNMEAN, FPI, SHAVE, REFLC, REFLD, CLATS, HPFAC, HQFAC, SI,    &
          IOBP, IOBPD, TRNX, TRNY, BERG ) BIND(C, NAME='ww_srce_ref1')
       IMPORT :: C_INT, C_FLOAT, C_DOUBLE, C_INT8_T
       INTEGER(C_INT), VALUE           :: IGRID, IT, INFLAGS24,          &
                                          FLOGRD57, FLOGRD58
       REAL(C_FLOAT),  VALUE           :: D_INP, U10ABS, U10DIR, AS,     &
                                          ICE, DTG, DAIR, COEF
       REAL(C_FLOAT),  INTENT(IN)      :: WN1(*), CG1(*)
       REAL(C_FLOAT),  INTENT(INOUT)   :: SPEC(*), USTAR, USTDIR, TAUWX, &
                                          TAUWY, DTDYN, FCUT, TAUOX,     &
                                          TAUOY, TAUWIX, TAUWIY, TAUWNX, &
                                          TAUWNY, PHIAW, CHARN, TWS,     &
                                          PHIOC, WHITECAP(*), PHIBBL,    &
                                          TAUBBL(*), TAUICE(*), PHICE,   &
                                          TAUOCX, TAUOCY, WNMEAN, FPI
       INTEGER(C_INT), INTENT(INOUT)   :: SHAVE
       REAL(C_FLOAT), INTENT(IN)       :: REFLC(*)
       REAL(C_FLOAT), VALUE            :: CLATS, HPFAC, HQFAC, TRNX, TRNY, BERG
       INTEGER(C_INT), INTENT(IN)      :: REFLD(*)
       INTEGER(C_INT), VALUE           :: IOBP
       REAL(C_DOUBLE), VALUE           :: SI
       INTEGER(C_INT8_T), INTENT(IN)   :: IOBPD(*)
     END SUBROUTINE WW_SRCE_REF1
     !
     !> W3SRCE(srce_direct, ...) for NPTS points packed column by column
     !> (W3KOKKOS_SRCE_BATCH): SPEC(NSPEC,NPTS), WN1, CG1 (NK,NPTS),
     !> PIN(SRCEB_NPIN,NPTS), PSC(SRCEB_NPSC,NPTS), WHITECAP(4,NPTS),
     !> TAUBBL, TAUICE (2,NPTS), SHAVE(NPTS). Status in WW_SRCE_LAST_ERROR().
     SUBROUTINE WW_SRCE_BATCH ( IGRID, IT, INFLAGS24, FLOGRD57,          &
          FLOGRD58, DTG, NPTS, SPEC, WN1, CG1, PIN, PSC, WHITECAP,       &
          TAUBBL, TAUICE, SHAVE ) BIND(C, NAME='ww_srce_batch')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, IT, INFLAGS24,          &
                                          FLOGRD57, FLOGRD58, NPTS
       REAL(C_FLOAT),  VALUE           :: DTG
       REAL(C_FLOAT),  INTENT(IN)      :: WN1(*), CG1(*), PIN(*)
       REAL(C_FLOAT),  INTENT(INOUT)   :: SPEC(*), PSC(*), WHITECAP(*),  &
                                          TAUBBL(*), TAUICE(*)
       INTEGER(C_INT), INTENT(OUT)     :: SHAVE(*)
     END SUBROUTINE WW_SRCE_BATCH
     !
     !> WW_SRCE_BATCH on the resident spectrum (ww_kokkos 0.5, resident_c.hpp):
     !> the spectra are the columns JSEA(1:NPTS) of VA(NSPEC,0:NSEALM), read
     !> and written in the shim's device copy of VA; the host VA is left to the
     !> sync calls of W3KOKKOS_RESIDENTMD. Status in WW_SRCE_LAST_ERROR().
     SUBROUTINE WW_SRCE_BATCH_VA ( IGRID, IT, INFLAGS24, FLOGRD57,       &
          FLOGRD58, DTG, VA, NSPEC, NSEALM, NPTS, JSEA, WN1, CG1, PIN,   &
          PSC, WHITECAP, TAUBBL, TAUICE, SHAVE )                         &
          BIND(C, NAME='ww_srce_batch_va')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, IT, INFLAGS24,          &
                                          FLOGRD57, FLOGRD58, NSPEC,     &
                                          NSEALM, NPTS
       REAL(C_FLOAT),  VALUE           :: DTG
       REAL(C_FLOAT),  INTENT(INOUT)   :: VA(*)
       INTEGER(C_INT), INTENT(IN)      :: JSEA(*)
       REAL(C_FLOAT),  INTENT(IN)      :: WN1(*), CG1(*), PIN(*)
       REAL(C_FLOAT),  INTENT(INOUT)   :: PSC(*), WHITECAP(*),           &
                                          TAUBBL(*), TAUICE(*)
       INTEGER(C_INT), INTENT(OUT)     :: SHAVE(*)
     END SUBROUTINE WW_SRCE_BATCH_VA
     SUBROUTINE WW_SRCE_BATCH_REF1_VA ( IGRID, IT, INFLAGS24, FLOGRD57,       &
          FLOGRD58, DTG, VA, NSPEC, NSEALM, NPTS, JSEA, WN1, CG1, PIN,   &
          PSC, WHITECAP, TAUBBL, TAUICE, SHAVE, REF1, IOBPD )                         &
          BIND(C, NAME='ww_srce_batch_ref1_va')
       IMPORT :: C_INT, C_FLOAT, C_INT8_T, SRCE_REF1_POINT
       INTEGER(C_INT), VALUE           :: IGRID, IT, INFLAGS24,          &
                                          FLOGRD57, FLOGRD58, NSPEC,     &
                                          NSEALM, NPTS
       REAL(C_FLOAT),  VALUE           :: DTG
       REAL(C_FLOAT),  INTENT(INOUT)   :: VA(*)
       INTEGER(C_INT), INTENT(IN)      :: JSEA(*)
       REAL(C_FLOAT),  INTENT(IN)      :: WN1(*), CG1(*), PIN(*)
       REAL(C_FLOAT),  INTENT(INOUT)   :: PSC(*), WHITECAP(*),           &
                                          TAUBBL(*), TAUICE(*)
       INTEGER(C_INT), INTENT(OUT)     :: SHAVE(*)
       TYPE(SRCE_REF1_POINT), INTENT(IN) :: REF1(*)
       INTEGER(C_INT8_T), INTENT(IN)    :: IOBPD(*)
     END SUBROUTINE WW_SRCE_BATCH_REF1_VA
     SUBROUTINE WW_SRCE_BATCH_ICE_VA ( IGRID, IT, INFLAGS24, FLOGRD57,       &
          FLOGRD58, DTG, VA, NSPEC, NSEALM, NPTS, JSEA, WN1, CG1, PIN,   &
          PSC, WHITECAP, TAUBBL, TAUICE, SHAVE, REF1, IOBPD, IC4, ICE_FLAGS )                         &
          BIND(C, NAME='ww_srce_batch_ice_va')
       IMPORT :: C_INT, C_FLOAT, C_PTR
       INTEGER(C_INT), VALUE           :: IGRID, IT, INFLAGS24,          &
                                          FLOGRD57, FLOGRD58, NSPEC,     &
                                          NSEALM, NPTS, ICE_FLAGS
       REAL(C_FLOAT),  VALUE           :: DTG
       REAL(C_FLOAT),  INTENT(INOUT)   :: VA(*)
       INTEGER(C_INT), INTENT(IN)      :: JSEA(*)
       REAL(C_FLOAT),  INTENT(IN)      :: WN1(*), CG1(*), PIN(*)
       REAL(C_FLOAT),  INTENT(INOUT)   :: PSC(*), WHITECAP(*),           &
                                          TAUBBL(*), TAUICE(*)
       INTEGER(C_INT), INTENT(OUT)     :: SHAVE(*)
       TYPE(C_PTR), VALUE             :: REF1, IOBPD
       REAL(C_FLOAT), INTENT(IN)      :: IC4(*)
     END SUBROUTINE WW_SRCE_BATCH_ICE_VA
     INTEGER(C_INT) FUNCTION WW_SRCE_TR1_INIT ( IGRID ) BIND(C, NAME='ww_srce_tr1_init')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE :: IGRID
     END FUNCTION WW_SRCE_TR1_INIT
     INTEGER(C_INT) FUNCTION WW_SRCE_IC4_INIT ( IGRID, METHOD, KI, FC, CN, FMIN, KIBK, SIG0, SIGN ) &
          BIND(C, NAME='ww_srce_ic4_init')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE :: IGRID, METHOD
       REAL(C_FLOAT), VALUE :: FMIN, KIBK, SIG0, SIGN
       REAL(C_FLOAT), INTENT(IN) :: KI(*), FC(*), CN(*)
     END FUNCTION WW_SRCE_IC4_INIT
     INTEGER(C_INT) FUNCTION WW_SRCE_BT4_INIT ( IGRID, SBTCX, DELAB, FWTABLE ) &
          BIND(C, NAME='ww_srce_bt4_init')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE :: IGRID
       REAL(C_FLOAT), VALUE :: DELAB
       REAL(C_FLOAT), INTENT(IN) :: SBTCX(*), FWTABLE(*)
     END FUNCTION WW_SRCE_BT4_INIT
     INTEGER(C_INT) FUNCTION WW_SRCE_IC1_INIT ( IGRID ) &
          BIND(C, NAME='ww_srce_ic1_init')
       IMPORT :: C_INT
       INTEGER(C_INT), VALUE :: IGRID
     END FUNCTION WW_SRCE_IC1_INIT
     INTEGER(C_INT) FUNCTION WW_SRCE_IS1_INIT ( IGRID, IS1C1, IS1C2 ) &
          BIND(C, NAME='ww_srce_is1_init')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE :: IGRID
       REAL(C_FLOAT), VALUE :: IS1C1, IS1C2
     END FUNCTION WW_SRCE_IS1_INIT
     SUBROUTINE WW_SRCE_BATCH_EXT_VA ( IGRID, IT, INFLAGS24, FLOGRD57,       &
          FLOGRD58, DTG, VA, NSPEC, NSEALM, NPTS, JSEA, WN1, CG1, PIN,       &
          PSC, WHITECAP, TAUBBL, TAUICE, SHAVE, REF1, IOBPD, IC4, ICE_FLAGS, &
          BT4_IN, BEDFORM, IC1_IN, IC1_INFLAG )                              &
          BIND(C, NAME='ww_srce_batch_ext_va')
       IMPORT :: C_INT, C_FLOAT, C_PTR
       INTEGER(C_INT), VALUE           :: IGRID, IT, INFLAGS24,              &
                                          FLOGRD57, FLOGRD58, NSPEC,         &
                                          NSEALM, NPTS, ICE_FLAGS, IC1_INFLAG
       REAL(C_FLOAT),  VALUE           :: DTG
       REAL(C_FLOAT),  INTENT(INOUT)   :: VA(*)
       INTEGER(C_INT), INTENT(IN)      :: JSEA(*)
       REAL(C_FLOAT),  INTENT(IN)      :: WN1(*), CG1(*), PIN(*)
       REAL(C_FLOAT),  INTENT(INOUT)   :: PSC(*), WHITECAP(*),               &
                                          TAUBBL(*), TAUICE(*)
       INTEGER(C_INT), INTENT(OUT)     :: SHAVE(*)
       TYPE(C_PTR), VALUE              :: REF1, IOBPD, IC4, BT4_IN, BEDFORM, &
                                          IC1_IN
     END SUBROUTINE WW_SRCE_BATCH_EXT_VA

     !
     INTEGER(C_INT) FUNCTION WW_SRCE_ENABLED ( )                         &
          BIND(C, NAME='ww_srce_enabled')
       IMPORT :: C_INT
     END FUNCTION WW_SRCE_ENABLED
     !
     INTEGER(C_INT) FUNCTION WW_SRCE_LAST_ERROR ( )                      &
          BIND(C, NAME='ww_srce_last_error')
       IMPORT :: C_INT
     END FUNCTION WW_SRCE_LAST_ERROR
     !
     !> WHICH = 1 SDS4, 2 SIN4, 3 SPR4, 4 ST4_TABLES.
     INTEGER(C_INT) FUNCTION WW_ST4_ENABLED ( WHICH )                    &
          BIND(C, NAME='ww_st4_enabled')
       IMPORT :: C_INT
       INTEGER(C_INT), VALUE           :: WHICH
     END FUNCTION WW_ST4_ENABLED
     !
     INTEGER(C_INT) FUNCTION WW_ST4_LAST_ERROR ( )                       &
          BIND(C, NAME='ww_st4_last_error')
       IMPORT :: C_INT
     END FUNCTION WW_ST4_LAST_ERROR
     !
#ifdef W3_ST0
     !> ST0 configuration of grid IGRID (W3INIT's IMOD): scalars, then each
     !> array with its LBOUND and SHAPE, then the commit.
     INTEGER(C_INT) FUNCTION WW_ST0_INIT ( IGRID, RPAR, NR, IPAR, NI )   &
          BIND(C, NAME='ww_st0_init')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NR, NI
       REAL(C_FLOAT),  INTENT(IN)      :: RPAR(*)
       INTEGER(C_INT), INTENT(IN)      :: IPAR(*)
     END FUNCTION WW_ST0_INIT
     !
     INTEGER(C_INT) FUNCTION WW_ST0_SET_REAL ( IGRID, ID, X, RANK, LB,   &
          EXT ) BIND(C, NAME='ww_st0_set_real')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, ID, RANK
       REAL(C_FLOAT),  INTENT(IN)      :: X(*)
       INTEGER(C_INT), INTENT(IN)      :: LB(*), EXT(*)
     END FUNCTION WW_ST0_SET_REAL
     !
     INTEGER(C_INT) FUNCTION WW_ST0_COMMIT ( IGRID )                     &
          BIND(C, NAME='ww_st0_commit')
       IMPORT :: C_INT
       INTEGER(C_INT), VALUE           :: IGRID
     END FUNCTION WW_ST0_COMMIT
     !
     !> W3SPR0. A (NSPEC,NPTS); CG, WN (NK,NPTS); the four results (NPTS).
     SUBROUTINE WW_SPR0 ( IGRID, NPTS, A, CG, WN, EMEAN, FMEAN, WNMEAN,  &
          AMAX ) BIND(C, NAME='ww_spr0')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NPTS
       REAL(C_FLOAT),  INTENT(IN)      :: A(*), CG(*), WN(*)
       REAL(C_FLOAT),  INTENT(OUT)     :: EMEAN(*), FMEAN(*), WNMEAN(*), &
                                          AMAX(*)
     END SUBROUTINE WW_SPR0
     !
     !> WHICH = 1 SPR0.
     INTEGER(C_INT) FUNCTION WW_ST0_ENABLED ( WHICH )                    &
          BIND(C, NAME='ww_st0_enabled')
       IMPORT :: C_INT
       INTEGER(C_INT), VALUE           :: WHICH
     END FUNCTION WW_ST0_ENABLED
     !
     INTEGER(C_INT) FUNCTION WW_ST0_LAST_ERROR ( )                       &
          BIND(C, NAME='ww_st0_last_error')
       IMPORT :: C_INT
     END FUNCTION WW_ST0_LAST_ERROR
#endif
     !
#if defined(W3_FLX1) || defined(W3_FLX2) || defined(W3_FLX3) || defined(W3_FLX4) || defined(W3_FLX5)
     !> FLX. Every per-point scalar is an array of NPTS; every OUT argument is
     !> copied in as well (INTENT(INOUT)). IEXT is the code of the EXTCDE the
     !> Fortran would call (ZWND not 10 m), 0 otherwise.
     INTEGER(C_INT) FUNCTION WW_FLX_INIT ( IGRID, RPAR, NR, IPAR, NI )   &
          BIND(C, NAME='ww_flx_init')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NR, NI
       REAL(C_FLOAT),  INTENT(IN)      :: RPAR(*)
       INTEGER(C_INT), INTENT(IN)      :: IPAR(*)
     END FUNCTION WW_FLX_INIT
     !
     INTEGER(C_INT) FUNCTION WW_FLX_SET_REAL ( IGRID, ID, X, RANK, LB,   &
          EXT ) BIND(C, NAME='ww_flx_set_real')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, ID, RANK
       REAL(C_FLOAT),  INTENT(IN)      :: X(*)
       INTEGER(C_INT), INTENT(IN)      :: LB(*), EXT(*)
     END FUNCTION WW_FLX_SET_REAL
     !
     INTEGER(C_INT) FUNCTION WW_FLX_COMMIT ( IGRID )                     &
          BIND(C, NAME='ww_flx_commit')
       IMPORT :: C_INT
       INTEGER(C_INT), VALUE           :: IGRID
     END FUNCTION WW_FLX_COMMIT
     !
     SUBROUTINE WW_FLX1 ( IGRID, NPTS, ZWND, U10, U10D, UST, USTD, Z0,   &
          CD, IEXT ) BIND(C, NAME='ww_flx1')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NPTS
       REAL(C_FLOAT),  INTENT(IN)      :: ZWND(*), U10(*), U10D(*)
       REAL(C_FLOAT),  INTENT(INOUT)   :: UST(*), USTD(*), Z0(*), CD(*)
       INTEGER(C_INT), INTENT(INOUT)   :: IEXT(*)
     END SUBROUTINE WW_FLX1
     !
     SUBROUTINE WW_FLX2 ( IGRID, NPTS, ZWIND, DEPTH, FP, U, UDIR, UST,   &
          USTD, Z0, CD ) BIND(C, NAME='ww_flx2')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NPTS
       REAL(C_FLOAT),  INTENT(IN)      :: ZWIND(*), DEPTH(*), FP(*),     &
                                          U(*), UDIR(*)
       REAL(C_FLOAT),  INTENT(INOUT)   :: UST(*), USTD(*), Z0(*), CD(*)
     END SUBROUTINE WW_FLX2
     !
     SUBROUTINE WW_FLX3 ( IGRID, NPTS, ZWIND, DEPTH, FP, U, UDIR, UST,   &
          USTD, Z0, CD ) BIND(C, NAME='ww_flx3')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NPTS
       REAL(C_FLOAT),  INTENT(IN)      :: ZWIND(*), DEPTH(*), FP(*),     &
                                          U(*), UDIR(*)
       REAL(C_FLOAT),  INTENT(INOUT)   :: UST(*), USTD(*), Z0(*), CD(*)
     END SUBROUTINE WW_FLX3
     !
     SUBROUTINE WW_FLX4 ( IGRID, NPTS, ZWND, U10, U10D, UST, USTD, Z0,   &
          CD, IEXT ) BIND(C, NAME='ww_flx4')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NPTS
       REAL(C_FLOAT),  INTENT(IN)      :: ZWND(*), U10(*), U10D(*)
       REAL(C_FLOAT),  INTENT(INOUT)   :: UST(*), USTD(*), Z0(*), CD(*)
       INTEGER(C_INT), INTENT(INOUT)   :: IEXT(*)
     END SUBROUTINE WW_FLX4
     !
     SUBROUTINE WW_FLX5 ( IGRID, NPTS, ZWND, U10, U10D, TAUA, TAUADIR,   &
          RHOAIR, UST, USTD, Z0, CD, CHARN, IEXT )                       &
          BIND(C, NAME='ww_flx5')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NPTS
       REAL(C_FLOAT),  INTENT(IN)      :: ZWND(*), U10(*), U10D(*),      &
                                          TAUA(*), TAUADIR(*), RHOAIR(*)
       REAL(C_FLOAT),  INTENT(INOUT)   :: UST(*), USTD(*), Z0(*), CD(*), &
                                          CHARN(*)
       INTEGER(C_INT), INTENT(INOUT)   :: IEXT(*)
     END SUBROUTINE WW_FLX5
     !
     !> WHICH = 1..5 FLX1..FLX5, 6 FLX_TABLES.
     INTEGER(C_INT) FUNCTION WW_FLX_ENABLED ( WHICH )                    &
          BIND(C, NAME='ww_flx_enabled')
       IMPORT :: C_INT
       INTEGER(C_INT), VALUE           :: WHICH
     END FUNCTION WW_FLX_ENABLED
     !
     INTEGER(C_INT) FUNCTION WW_FLX_LAST_ERROR ( )                       &
          BIND(C, NAME='ww_flx_last_error')
       IMPORT :: C_INT
     END FUNCTION WW_FLX_LAST_ERROR
#endif
#ifdef W3_ST6
     !> SWL configuration of grid IGRID (W3INIT's IMOD): scalars, then each
     !> array with its LBOUND and SHAPE, then the commit.
     INTEGER(C_INT) FUNCTION WW_SWL_INIT ( IGRID, RPAR, NR, IPAR, NI )   &
          BIND(C, NAME='ww_swl_init')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NR, NI
       REAL(C_FLOAT),  INTENT(IN)      :: RPAR(*)
       INTEGER(C_INT), INTENT(IN)      :: IPAR(*)
     END FUNCTION WW_SWL_INIT
     !
     INTEGER(C_INT) FUNCTION WW_SWL_SET_REAL ( IGRID, ID, X, RANK, LB,   &
          EXT ) BIND(C, NAME='ww_swl_set_real')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, ID, RANK
       REAL(C_FLOAT),  INTENT(IN)      :: X(*)
       INTEGER(C_INT), INTENT(IN)      :: LB(*), EXT(*)
     END FUNCTION WW_SWL_SET_REAL
     !
     INTEGER(C_INT) FUNCTION WW_SWL_COMMIT ( IGRID )                     &
          BIND(C, NAME='ww_swl_commit')
       IMPORT :: C_INT
       INTEGER(C_INT), VALUE           :: IGRID
     END FUNCTION WW_SWL_COMMIT
     !
     !> W3SWL6. A, S, D (NSPEC,NPTS); CG, WN (NK,NPTS). Returns 0, or 2
     !> where W3SWL6 stops in EXTCDE(2), with NIKN = SIZE(IKN).
     INTEGER(C_INT) FUNCTION WW_SWL6 ( IGRID, NPTS, A, CG, WN, S, D,     &
          NIKN ) BIND(C, NAME='ww_swl6')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NPTS
       REAL(C_FLOAT),  INTENT(IN)      :: A(*), CG(*), WN(*)
       REAL(C_FLOAT),  INTENT(OUT)     :: S(*), D(*)
       INTEGER(C_INT), INTENT(OUT)     :: NIKN
     END FUNCTION WW_SWL6
     !
     !> WHICH = 1 SWL6.
     INTEGER(C_INT) FUNCTION WW_SWL_ENABLED ( WHICH )                    &
          BIND(C, NAME='ww_swl_enabled')
       IMPORT :: C_INT
       INTEGER(C_INT), VALUE           :: WHICH
     END FUNCTION WW_SWL_ENABLED
     !
     INTEGER(C_INT) FUNCTION WW_SWL_LAST_ERROR ( )                       &
          BIND(C, NAME='ww_swl_last_error')
       IMPORT :: C_INT
     END FUNCTION WW_SWL_LAST_ERROR
#endif
  END INTERFACE
#ifdef W3_ST1
  !/
  !> Kokkos W3SPR1, W3SIN1, W3SDS1: WW_KOKKOS_SPR1/SIN1/SDS1=1. Set by
  !> W3KOKKOS_ST1_SETUP, .FALSE. until then.
  !> parity: ⚠ judgement, CPU likely (sincosf, libmvec loops reproduced); GPU
  !> unlikely (libdevice sincosf); not run.
  LOGICAL :: KOKKOS_SPR1 = .FALSE., KOKKOS_SIN1 = .FALSE.,             &
             KOKKOS_SDS1 = .FALSE.
  !/
  !/ ST1 packet indices and array ids, 0-based as in ww_kokkos_c.hpp
  !/ ("ST1"): Fortran RPAR(ST1_R_X+1).
  !/
  INTEGER, PARAMETER :: ST1_R_FTE = 0, ST1_R_FTF = 1, ST1_R_FTWN = 2,  &
       ST1_R_SINC1 = 3, ST1_R_SDSC1 = 4, ST1_NRPAR = 5
  INTEGER, PARAMETER :: ST1_I_NK = 0, ST1_I_NTH = 1, ST1_I_NSPEC = 2,  &
       ST1_NIPAR = 3
  INTEGER, PARAMETER :: ST1_A_SIG = 0, ST1_A_DDEN = 1, ST1_A_SIG2 = 2, &
       ST1_A_ECOS = 3, ST1_A_ESIN = 4
  !/
  INTERFACE
     !
     INTEGER(C_INT) FUNCTION WW_ST1_INIT ( IGRID, RPAR, NR, IPAR, NI )   &
          BIND(C, NAME='ww_st1_init')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NR, NI
       REAL(C_FLOAT),  INTENT(IN)      :: RPAR(*)
       INTEGER(C_INT), INTENT(IN)      :: IPAR(*)
     END FUNCTION WW_ST1_INIT
     !
     INTEGER(C_INT) FUNCTION WW_ST1_SET_REAL ( IGRID, ID, X, RANK, LB,   &
          EXT ) BIND(C, NAME='ww_st1_set_real')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, ID, RANK
       REAL(C_FLOAT),  INTENT(IN)      :: X(*)
       INTEGER(C_INT), INTENT(IN)      :: LB(*), EXT(*)
     END FUNCTION WW_ST1_SET_REAL
     !
     INTEGER(C_INT) FUNCTION WW_ST1_COMMIT ( IGRID )                     &
          BIND(C, NAME='ww_st1_commit')
       IMPORT :: C_INT
       INTEGER(C_INT), VALUE           :: IGRID
     END FUNCTION WW_ST1_COMMIT
     !
     SUBROUTINE WW_SPR1 ( IGRID, NPTS, A, CG, WN, EMEAN, FMEAN, WNMEAN,  &
          AMAX ) BIND(C, NAME='ww_spr1')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NPTS
       REAL(C_FLOAT),  INTENT(IN)      :: A(*), CG(*), WN(*)
       REAL(C_FLOAT),  INTENT(OUT)     :: EMEAN(*), FMEAN(*), WNMEAN(*), &
                                          AMAX(*)
     END SUBROUTINE WW_SPR1
     !
     SUBROUTINE WW_SIN1 ( IGRID, NPTS, A, K, USTAR, USDIR, S, D )        &
          BIND(C, NAME='ww_sin1')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NPTS
       REAL(C_FLOAT),  INTENT(IN)      :: A(*), K(*), USTAR(*), USDIR(*)
       REAL(C_FLOAT),  INTENT(OUT)     :: S(*), D(*)
     END SUBROUTINE WW_SIN1
     !
     SUBROUTINE WW_SDS1 ( IGRID, NPTS, A, K, EMEAN, FMEAN, WNMEAN, S, D ) &
          BIND(C, NAME='ww_sds1')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NPTS
       REAL(C_FLOAT),  INTENT(IN)      :: A(*), K(*), EMEAN(*), FMEAN(*),&
                                          WNMEAN(*)
       REAL(C_FLOAT),  INTENT(OUT)     :: S(*), D(*)
     END SUBROUTINE WW_SDS1
     !
     !> WHICH = 1 SPR1, 2 SIN1, 3 SDS1.
     INTEGER(C_INT) FUNCTION WW_ST1_ENABLED ( WHICH )                    &
          BIND(C, NAME='ww_st1_enabled')
       IMPORT :: C_INT
       INTEGER(C_INT), VALUE           :: WHICH
     END FUNCTION WW_ST1_ENABLED
     !
     INTEGER(C_INT) FUNCTION WW_ST1_LAST_ERROR ( )                       &
          BIND(C, NAME='ww_st1_last_error')
       IMPORT :: C_INT
     END FUNCTION WW_ST1_LAST_ERROR
     !
  END INTERFACE
#endif
#ifdef W3_ST2
  !/
  !> Kokkos W3SPR2, W3SIN2, W3SDS2: WW_KOKKOS_SPR2/SIN2/SDS2=1, read by
  !> W3KOKKOS_ST2_SETUP. .FALSE. until then: the Fortran runs.
  !> parity: ⚠ judgement, CPU likely (logf, sincosf, powf, x87 fprem MOD, libmvec);
  !> GPU unlikely (libdevice); not run.
  LOGICAL :: KOKKOS_SPR2 = .FALSE., KOKKOS_SIN2 = .FALSE.,             &
             KOKKOS_SDS2 = .FALSE.
  !/
  !/ ST2 packet indices, 0-based as WwSt2Rpar, WwSt2Ipar and WwSt2Array in
  !/ ww_kokkos_c.hpp: Fortran RPAR(ST2_R_X+1). Change them only with it.
  !/
  INTEGER, PARAMETER :: ST2_R_DTH = 0, ST2_R_XFR = 1, ST2_R_FTE = 2,   &
       ST2_R_FTF = 3, ST2_R_FTWN = 4, ST2_R_FTTR = 5,                   &
       ST2_R_FPIMIN = 6, ST2_R_ZWIND = 7, ST2_R_FSWELL = 8,             &
       ST2_R_FACTI1 = 9, ST2_R_FACTI2 = 10, ST2_R_XF1 = 11,             &
       ST2_R_XF2 = 12, ST2_R_XFH = 13, ST2_R_SDSALN = 14,               &
       ST2_R_CDSA0 = 15, ST2_R_CDSA1 = 16, ST2_R_CDSA2 = 17,            &
       ST2_R_CDSB0 = 18, ST2_R_CDSB1 = 19, ST2_R_CDSB2 = 20,            &
       ST2_R_CDSB3 = 21, ST2_NRPAR = 22
  INTEGER, PARAMETER :: ST2_I_NK = 0, ST2_I_NTH = 1, ST2_I_NSPEC = 2,  &
       ST2_NIPAR = 3
  INTEGER, PARAMETER :: ST2_A_SIG = 0, ST2_A_SIG2 = 1, ST2_A_DDEN = 2, &
       ST2_A_ECOS = 3, ST2_A_ESIN = 4, ST2_NARRAYS = 5
  !/
  INTERFACE
     INTEGER(C_INT) FUNCTION WW_ST2_INIT ( IGRID, RPAR, NR, IPAR, NI )   &
          BIND(C, NAME='ww_st2_init')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NR, NI
       REAL(C_FLOAT),  INTENT(IN)      :: RPAR(*)
       INTEGER(C_INT), INTENT(IN)      :: IPAR(*)
     END FUNCTION WW_ST2_INIT
     INTEGER(C_INT) FUNCTION WW_ST2_SET_REAL ( IGRID, ID, X, RANK, LB,   &
          EXT ) BIND(C, NAME='ww_st2_set_real')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, ID, RANK
       REAL(C_FLOAT),  INTENT(IN)      :: X(*)
       INTEGER(C_INT), INTENT(IN)      :: LB(*), EXT(*)
     END FUNCTION WW_ST2_SET_REAL
     INTEGER(C_INT) FUNCTION WW_ST2_COMMIT ( IGRID )                     &
          BIND(C, NAME='ww_st2_commit')
       IMPORT :: C_INT
       INTEGER(C_INT), VALUE           :: IGRID
     END FUNCTION WW_ST2_COMMIT
     SUBROUTINE WW_SPR2 ( IGRID, NPTS, A, CG, WN, DEPTH, FPI, U, USTAR,  &
          EMEAN, FMEAN, WNMEAN, AMAX, ALFA, FP ) BIND(C, NAME='ww_spr2')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NPTS
       REAL(C_FLOAT),  INTENT(IN)      :: A(*), CG(*), WN(*), DEPTH(*),  &
                                          FPI(*), U(*), USTAR(*)
       REAL(C_FLOAT),  INTENT(OUT)     :: EMEAN(*), FMEAN(*), WNMEAN(*), &
                                          AMAX(*), ALFA(*), FP(*)
     END SUBROUTINE WW_SPR2
     SUBROUTINE WW_SIN2 ( IGRID, NPTS, A, CG, K, U, UDIR, CD, Z0, FPI,   &
          S, D ) BIND(C, NAME='ww_sin2')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NPTS
       REAL(C_FLOAT),  INTENT(IN)      :: A(*), CG(*), K(*), U(*),       &
                                          UDIR(*), CD(*), Z0(*)
       REAL(C_FLOAT),  INTENT(OUT)     :: FPI(*), S(*), D(*)
     END SUBROUTINE WW_SIN2
     SUBROUTINE WW_SDS2 ( IGRID, NPTS, A, CG, K, FPI, USTAR, ALFA, S, D ) &
          BIND(C, NAME='ww_sds2')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NPTS
       REAL(C_FLOAT),  INTENT(IN)      :: A(*), CG(*), K(*), FPI(*),     &
                                          USTAR(*), ALFA(*)
       REAL(C_FLOAT),  INTENT(OUT)     :: S(*), D(*)
     END SUBROUTINE WW_SDS2
     INTEGER(C_INT) FUNCTION WW_ST2_ENABLED ( WHICH )                    &
          BIND(C, NAME='ww_st2_enabled')
       IMPORT :: C_INT
       INTEGER(C_INT), VALUE           :: WHICH
     END FUNCTION WW_ST2_ENABLED
     INTEGER(C_INT) FUNCTION WW_ST2_LAST_ERROR ( )                       &
          BIND(C, NAME='ww_st2_last_error')
       IMPORT :: C_INT
     END FUNCTION WW_ST2_LAST_ERROR
  END INTERFACE
#endif
#ifdef W3_ST3
  !/
  !> Kokkos W3SPR3, W3SIN3, W3SDS3: WW_KOKKOS_SPR3/SIN3/SDS3=1, read by
  !> W3KOKKOS_ST3_SETUP. .FALSE. until then: the Fortran runs.
  !> parity: ⚠ judgement, CPU likely (expf, logf, powf, sincosf, libmvec); GPU
  !> unlikely (libdevice); not run.
  LOGICAL :: KOKKOS_SPR3 = .FALSE., KOKKOS_SIN3 = .FALSE.,             &
             KOKKOS_SDS3 = .FALSE.
  !/
  !/ ST3 packet indices, 0-based as WwSt3Rpar, WwSt3Ipar and WwSt3Array in
  !/ ww_kokkos_c.hpp: Fortran RPAR(ST3_R_X+1). Change them only with it.
  !/
  INTEGER, PARAMETER :: ST3_R_DTH = 0, ST3_R_ZZWND = 1,                 &
       ST3_R_AALPHA = 2, ST3_R_BBETA = 3, ST3_R_ZZ0MAX = 4,             &
       ST3_R_ZZALP = 5, ST3_R_SSINTHP = 6, ST3_R_SSWELLF1 = 7,          &
       ST3_R_SSDSC1 = 8, ST3_R_DDELTA1 = 9, ST3_R_DDELTA2 = 10,         &
       ST3_R_WWNMEANP = 11, ST3_R_WWNMEANPTAIL = 12, ST3_R_FTE = 13,    &
       ST3_R_SSTXFTF = 14, ST3_R_SSTXFTWN = 15,                         &
       ST3_R_SSTXFTFTAIL = 16, ST3_NRPAR = 17
  INTEGER, PARAMETER :: ST3_I_NK = 0, ST3_I_NTH = 1, ST3_I_NSPEC = 2,  &
       ST3_I_STAB3 = 3, ST3_NIPAR = 4
  INTEGER, PARAMETER :: ST3_A_SIG = 0, ST3_A_SIG2 = 1, ST3_A_DDEN = 2, &
       ST3_A_DDEN2 = 3, ST3_A_ECOS = 4, ST3_A_ESIN = 5, ST3_NARRAYS = 6
  !/
  INTERFACE
     INTEGER(C_INT) FUNCTION WW_ST3_INIT ( IGRID, RPAR, NR, IPAR, NI )   &
          BIND(C, NAME='ww_st3_init')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NR, NI
       REAL(C_FLOAT),  INTENT(IN)      :: RPAR(*)
       INTEGER(C_INT), INTENT(IN)      :: IPAR(*)
     END FUNCTION WW_ST3_INIT
     INTEGER(C_INT) FUNCTION WW_ST3_SET_REAL ( IGRID, ID, X, RANK, LB,   &
          EXT ) BIND(C, NAME='ww_st3_set_real')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, ID, RANK
       REAL(C_FLOAT),  INTENT(IN)      :: X(*)
       INTEGER(C_INT), INTENT(IN)      :: LB(*), EXT(*)
     END FUNCTION WW_ST3_SET_REAL
     INTEGER(C_INT) FUNCTION WW_ST3_COMMIT ( IGRID )                     &
          BIND(C, NAME='ww_st3_commit')
       IMPORT :: C_INT
       INTEGER(C_INT), VALUE           :: IGRID
     END FUNCTION WW_ST3_COMMIT
     SUBROUTINE WW_SPR3 ( IGRID, NPTS, A, CG, WN, EMEAN, FMEAN, FMEANS,  &
          WNMEAN, AMAX, U, UDIR, USTAR, USDIR, TAUWX, TAUWY, CD, Z0,     &
          CHARN, LLWS, FMEANWS ) BIND(C, NAME='ww_spr3')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NPTS
       REAL(C_FLOAT),  INTENT(IN)      :: A(*), CG(*), WN(*), U(*),      &
                                          UDIR(*), TAUWX(*), TAUWY(*)
       INTEGER(C_INT), INTENT(IN)      :: LLWS(*)
       REAL(C_FLOAT),  INTENT(INOUT)   :: USTAR(*), USDIR(*)
       REAL(C_FLOAT),  INTENT(OUT)     :: EMEAN(*), FMEAN(*), FMEANS(*), &
                                          WNMEAN(*), AMAX(*), CD(*),     &
                                          Z0(*), CHARN(*), FMEANWS(*)
     END SUBROUTINE WW_SPR3
     SUBROUTINE WW_SIN3 ( IGRID, NPTS, A, CG, K, U, USTAR, DRAT, AS,     &
          USDIR, Z0, TAUWX, TAUWY, TAUWNX, TAUWNY, S, D, LLWS )          &
          BIND(C, NAME='ww_sin3')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NPTS
       REAL(C_FLOAT),  INTENT(IN)      :: A(*), CG(*), K(*), U(*),       &
                                          USTAR(*), DRAT(*), AS(*),      &
                                          USDIR(*), Z0(*)
       REAL(C_FLOAT),  INTENT(OUT)     :: TAUWX(*), TAUWY(*), TAUWNX(*), &
                                          TAUWNY(*), S(*), D(*)
       INTEGER(C_INT), INTENT(OUT)     :: LLWS(*)
     END SUBROUTINE WW_SIN3
     SUBROUTINE WW_SDS3 ( IGRID, NPTS, A, K, EMEAN, FMEAN, WNMEAN, S, D ) &
          BIND(C, NAME='ww_sds3')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NPTS
       REAL(C_FLOAT),  INTENT(IN)      :: A(*), K(*), EMEAN(*), FMEAN(*), &
                                          WNMEAN(*)
       REAL(C_FLOAT),  INTENT(OUT)     :: S(*), D(*)
     END SUBROUTINE WW_SDS3
     INTEGER(C_INT) FUNCTION WW_ST3_ENABLED ( WHICH )                    &
          BIND(C, NAME='ww_st3_enabled')
       IMPORT :: C_INT
       INTEGER(C_INT), VALUE           :: WHICH
     END FUNCTION WW_ST3_ENABLED
     INTEGER(C_INT) FUNCTION WW_ST3_LAST_ERROR ( )                       &
          BIND(C, NAME='ww_st3_last_error')
       IMPORT :: C_INT
     END FUNCTION WW_ST3_LAST_ERROR
  END INTERFACE
#endif
#ifdef W3_ST6
  !/
  !> Kokkos W3SPR6, W3SIN6, W3SDS6: WW_KOKKOS_SPR6/SIN6/SDS6=1, read by
  !> W3KOKKOS_ST6_SETUP. .FALSE. until then: the Fortran runs.
  !> parity: ⚠ judgement, CPU likely (expf, logf, tanhf, powf, libmvec); GPU
  !> unlikely (libdevice); not run.
  LOGICAL :: KOKKOS_SPR6 = .FALSE., KOKKOS_SIN6 = .FALSE.,             &
             KOKKOS_SDS6 = .FALSE.
  !/
  !/ ST6 packet indices, 0-based as WwSt6Rpar, WwSt6Ipar, WwSt6Array and
  !/ WwSt6Code in ww_kokkos_c.hpp: Fortran RPAR(ST6_R_X+1). Change them only
  !/ with it.
  !/
  INTEGER, PARAMETER :: ST6_R_DTH = 0, ST6_R_XFR = 1, ST6_R_FTE = 2,   &
       ST6_R_FTF = 3, ST6_R_FTWN = 4, ST6_R_SIN6A0 = 5,                 &
       ST6_R_SIN6WS = 6, ST6_R_SIN6CHKMIN = 7, ST6_R_SIN6CHKCAP = 8,    &
       ST6_R_SIN6CHKINF = 9, ST6_R_SIN6CHKSIG = 10, ST6_R_SDS6A1 = 11,  &
       ST6_R_SDS6A2 = 12, ST6_NRPAR = 13
  INTEGER, PARAMETER :: ST6_I_NK = 0, ST6_I_NTH = 1, ST6_I_NSPEC = 2,  &
       ST6_I_SIN6FLCAP = 3, ST6_I_SDS6P1 = 4, ST6_I_SDS6P2 = 5,         &
       ST6_I_SDS6ET = 6, ST6_NIPAR = 7
  INTEGER, PARAMETER :: ST6_A_SIG = 0, ST6_A_DDEN = 1, ST6_A_DSII = 2, &
       ST6_A_SIG2 = 3, ST6_A_DDEN2 = 4, ST6_A_ECOS = 5, ST6_A_ESIN = 6
  INTEGER, PARAMETER :: ST6_C_IKN = 1, ST6_C_LF_IK10HZ = 2,            &
       ST6_C_LF_MK10HZ = 3, ST6_C_TWA_MK10HZ = 4, ST6_C_LF_ITERMAX = 5
  !/
  INTERFACE
     INTEGER(C_INT) FUNCTION WW_ST6_INIT ( IGRID, RPAR, NR, IPAR, NI )   &
          BIND(C, NAME='ww_st6_init')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NR, NI
       REAL(C_FLOAT),  INTENT(IN)      :: RPAR(*)
       INTEGER(C_INT), INTENT(IN)      :: IPAR(*)
     END FUNCTION WW_ST6_INIT
     INTEGER(C_INT) FUNCTION WW_ST6_SET_REAL ( IGRID, ID, X, RANK, LB,   &
          EXT ) BIND(C, NAME='ww_st6_set_real')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, ID, RANK
       REAL(C_FLOAT),  INTENT(IN)      :: X(*)
       INTEGER(C_INT), INTENT(IN)      :: LB(*), EXT(*)
     END FUNCTION WW_ST6_SET_REAL
     INTEGER(C_INT) FUNCTION WW_ST6_COMMIT ( IGRID )                     &
          BIND(C, NAME='ww_st6_commit')
       IMPORT :: C_INT
       INTEGER(C_INT), VALUE           :: IGRID
     END FUNCTION WW_ST6_COMMIT
     SUBROUTINE WW_SPR6 ( IGRID, NPTS, A, CG, WN, EMEAN, FMEAN, WNMEAN,  &
          AMAX, FP ) BIND(C, NAME='ww_spr6')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NPTS
       REAL(C_FLOAT),  INTENT(IN)      :: A(*), CG(*), WN(*)
       REAL(C_FLOAT),  INTENT(OUT)     :: EMEAN(*), FMEAN(*), WNMEAN(*), &
                                          AMAX(*), FP(*)
     END SUBROUTINE WW_SPR6
     INTEGER(C_INT) FUNCTION WW_SIN6 ( IGRID, NPTS, A, CG, WN2, UABS,    &
          USTAR, USDIR, CD, DAIR, TAUWX, TAUWY, TAUNWX, TAUNWY, CHARN,   &
          S, D, INFO ) BIND(C, NAME='ww_sin6')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NPTS
       REAL(C_FLOAT),  INTENT(IN)      :: A(*), CG(*), WN2(*), UABS(*),  &
                                          USTAR(*), USDIR(*), CD(*),     &
                                          DAIR(*)
       REAL(C_FLOAT),  INTENT(OUT)     :: TAUWX(*), TAUWY(*), TAUNWX(*), &
                                          TAUNWY(*), CHARN(*), S(*), D(*)
       INTEGER(C_INT), INTENT(OUT)     :: INFO(2)
     END FUNCTION WW_SIN6
     INTEGER(C_INT) FUNCTION WW_SDS6 ( IGRID, NPTS, A, CG, WN, S, D,     &
          INFO ) BIND(C, NAME='ww_sds6')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE           :: IGRID, NPTS
       REAL(C_FLOAT),  INTENT(IN)      :: A(*), CG(*), WN(*)
       REAL(C_FLOAT),  INTENT(OUT)     :: S(*), D(*)
       INTEGER(C_INT), INTENT(OUT)     :: INFO(2)
     END FUNCTION WW_SDS6
     !> WHICH = 1 SPR6, 2 SIN6, 3 SDS6.
     INTEGER(C_INT) FUNCTION WW_ST6_ENABLED ( WHICH )                    &
          BIND(C, NAME='ww_st6_enabled')
       IMPORT :: C_INT
       INTEGER(C_INT), VALUE           :: WHICH
     END FUNCTION WW_ST6_ENABLED
     INTEGER(C_INT) FUNCTION WW_ST6_LAST_ERROR ( )                       &
          BIND(C, NAME='ww_st6_last_error')
       IMPORT :: C_INT
     END FUNCTION WW_ST6_LAST_ERROR
  END INTERFACE
#endif
  !/
  !/ Run-time flags and W3WAVE's support routines (ww_kokkos_c.hpp, "Run-time
  !/ flags" and "W3WAVE's per-step support routines"). Every one returns a
  !/ WwKokkosStatus, 0 on success, except WW_KOKKOS_FLAG.
  !/
  INTERFACE
     !> 0 off, 1 on (WW_KOKKOS_<PART>=1), 2 on (unset, WW_KOKKOS_ALL=1).
     INTEGER(C_INT) FUNCTION WW_KOKKOS_FLAG ( NAME )                    &
          BIND(C, NAME='ww_kokkos_flag')
       IMPORT :: C_INT, C_CHAR
       CHARACTER(KIND=C_CHAR), INTENT(IN) :: NAME(*)
     END FUNCTION WW_KOKKOS_FLAG
     !> 0 WW_KOKKOS_PRESET unset, 1 a preset of presets.txt, -1 another name.
     INTEGER(C_INT) FUNCTION WW_KOKKOS_PRESET_STATUS ( )                 &
          BIND(C, NAME='ww_kokkos_preset_status')
       IMPORT :: C_INT
     END FUNCTION WW_KOKKOS_PRESET_STATUS
     !> 1 when WW_KOKKOS_STRICT=1, read once by the shim.
     INTEGER(C_INT) FUNCTION WW_KOKKOS_STRICT ( )                        &
          BIND(C, NAME='ww_kokkos_strict')
       IMPORT :: C_INT
     END FUNCTION WW_KOKKOS_STRICT
     !> The fallback counter of a part, printed at exit; -1 on a bad name.
     INTEGER(C_INT) FUNCTION WW_KOKKOS_FALLBACK_SLOT ( PART )            &
          BIND(C, NAME='ww_kokkos_fallback_slot')
       IMPORT :: C_INT, C_CHAR
       CHARACTER(KIND=C_CHAR), INTENT(IN) :: PART(*)
     END FUNCTION WW_KOKKOS_FALLBACK_SLOT
     !> One more call of the slot's part on the Fortran.
     SUBROUTINE WW_KOKKOS_FALLBACK_ADD ( SLOT )                          &
          BIND(C, NAME='ww_kokkos_fallback_add')
       IMPORT :: C_INT
       INTEGER(C_INT), VALUE :: SLOT
     END SUBROUTINE WW_KOKKOS_FALLBACK_ADD
     INTEGER(C_INT) FUNCTION WW_WAVE_GATH ( ISPEC, NSPEC, NSEA, NCOL,     &
          MSEA, NX, NY, VA, MAPSF, FIELD ) BIND(C, NAME='ww_wave_gath')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE      :: ISPEC, NSPEC, NSEA, NCOL, MSEA, NX, NY
       REAL(C_FLOAT), INTENT(IN)  :: VA(*)
       INTEGER(C_INT), INTENT(IN) :: MAPSF(*)
       REAL(C_FLOAT), INTENT(OUT) :: FIELD(*)
     END FUNCTION WW_WAVE_GATH
     INTEGER(C_INT) FUNCTION WW_WAVE_SCAT ( ISPEC, NSPEC, NSEA, NCOL,     &
          MSEA, NX, NY, MAPSTA, FIELD, MAPSF, VA )                       &
          BIND(C, NAME='ww_wave_scat')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE        :: ISPEC, NSPEC, NSEA, NCOL, MSEA, NX, NY
       INTEGER(C_INT), INTENT(IN)   :: MAPSTA(*), MAPSF(*)
       REAL(C_FLOAT), INTENT(IN)    :: FIELD(*)
       REAL(C_FLOAT), INTENT(INOUT) :: VA(*)
     END FUNCTION WW_WAVE_SCAT
     INTEGER(C_INT) FUNCTION WW_WAVE_UWND ( FLFRST, DT0N, DT0T, FLCUR,    &
          RWINDC, NSEA, MSEA, NX, NY, MAPSF, WX0, WY0, DT0, WXN, WYN,    &
          DTN, CX, CY, UA0, UAI, UD0, UDI, AS0, ASI, UA, UD, AS, U10,    &
          U10D ) BIND(C, NAME='ww_wave_uwnd')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE        :: FLFRST, FLCUR, NSEA, MSEA, NX, NY
       REAL(C_FLOAT), VALUE         :: DT0N, DT0T, RWINDC
       INTEGER(C_INT), INTENT(IN)   :: MAPSF(*)
       REAL(C_FLOAT), INTENT(IN)    :: WX0(*), WY0(*), DT0(*), WXN(*),  &
                                       WYN(*), DTN(*), CX(*), CY(*)
       REAL(C_FLOAT), INTENT(INOUT) :: UA0(*), UAI(*), UD0(*), UDI(*),  &
                                       AS0(*), ASI(*)
       REAL(C_FLOAT), INTENT(OUT)   :: UA(*), UD(*), AS(*), U10(*),     &
                                       U10D(*)
     END FUNCTION WW_WAVE_UWND
     INTEGER(C_INT) FUNCTION WW_WAVE_UTRN ( NX, NY, NSEA, MSEA, TRFLAG,   &
          FICE0, FICEN, FICEL, FFACBERG, FLAGLL, TRNX, TRNY, MAPSF,      &
          MAPSTA, HPFAC, HQFAC, ICE, BERG, ATRNX, ATRNY )                &
          BIND(C, NAME='ww_wave_utrn')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE      :: NX, NY, NSEA, MSEA, TRFLAG, FLAGLL
       REAL(C_FLOAT), VALUE       :: FICE0, FICEN, FICEL, FFACBERG
       REAL(C_FLOAT), INTENT(IN)  :: TRNX(*), TRNY(*), HPFAC(*),        &
                                     HQFAC(*), ICE(*), BERG(*)
       INTEGER(C_INT), INTENT(IN) :: MAPSF(*), MAPSTA(*)
       REAL(C_FLOAT), INTENT(OUT) :: ATRNX(*), ATRNY(*)
     END FUNCTION WW_WAVE_UTRN
     INTEGER(C_INT) FUNCTION WW_WAVE_DZXY ( NSEA, NX, NY, ZZ, MAPSTA,     &
          MAPFS, DPDX, DPDY, DQDX, DQDY, FLAGLL, ICLOSE, DZZDX, DZZDY )  &
          BIND(C, NAME='ww_wave_dzxy')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE      :: NSEA, NX, NY, FLAGLL, ICLOSE
       REAL(C_FLOAT), INTENT(IN)  :: ZZ(*), DPDX(*), DPDY(*), DQDX(*),  &
                                     DQDY(*)
       INTEGER(C_INT), INTENT(IN) :: MAPSTA(*), MAPFS(*)
       REAL(C_FLOAT), INTENT(OUT) :: DZZDX(*), DZZDY(*)
     END FUNCTION WW_WAVE_DZXY
     INTEGER(C_INT) FUNCTION WW_WAVE_MAP3 ( NX, NY, NSEA, MSEA, NK, NTH,  &
          GTYPE, MAPSTA, MAPSF, MAPX2, MAPY2, MAPAXY, MAPCXY, MAPTH2,    &
          MAPWN2, COUNTS ) BIND(C, NAME='ww_wave_map3')
       IMPORT :: C_INT
       INTEGER(C_INT), VALUE         :: NX, NY, NSEA, MSEA, NK, NTH, GTYPE
       INTEGER(C_INT), INTENT(IN)    :: MAPSTA(*), MAPSF(*)
       INTEGER(C_INT), INTENT(INOUT) :: MAPX2(*), MAPY2(*), MAPAXY(*),  &
                                        MAPCXY(*), MAPTH2(*), MAPWN2(*)
       INTEGER(C_INT), INTENT(OUT)   :: COUNTS(8)
     END FUNCTION WW_WAVE_MAP3
     INTEGER(C_INT) FUNCTION WW_WAVE_MAPT ( NSEA, MSEA, NCELL, MAPSF,     &
          ATRNX, ATRNY, MAPTRN ) BIND(C, NAME='ww_wave_mapt')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE         :: NSEA, MSEA, NCELL
       INTEGER(C_INT), INTENT(IN)    :: MAPSF(*)
       REAL(C_FLOAT), INTENT(IN)     :: ATRNX(*), ATRNY(*)
       INTEGER(C_INT), INTENT(INOUT) :: MAPTRN(*)
     END FUNCTION WW_WAVE_MAPT
     INTEGER(C_INT) FUNCTION WW_WAVE_DISTAB ( NAR1D, EWN1, ECG1, N1MAX,   &
          DSIE ) BIND(C, NAME='ww_wave_distab')
       IMPORT :: C_INT, C_FLOAT
       INTEGER(C_INT), VALUE       :: NAR1D
       REAL(C_FLOAT), INTENT(INOUT)  :: EWN1(*), ECG1(*), DSIE
       INTEGER(C_INT), INTENT(INOUT) :: N1MAX
     END FUNCTION WW_WAVE_DISTAB
  END INTERFACE
  !/
CONTAINS
  !/ ------------------------------------------------------------------- /
  !> @brief Read the run-time switches from the shim into module variables.
  !>
  !> Call once, after WW_KOKKOS_INIT and before the first source-term call. Kept
  !> separate from WW_KOKKOS_INIT so the model reads a LOGICAL in its inner loop
  !> rather than crossing the C boundary for every sea point.
  !>
  SUBROUTINE W3KOKKOS_SETUP
#ifdef W3_KOKKOS
    USE W3ODATMD, ONLY: NDSE
    USE W3SERVMD, ONLY: EXTCDE
#endif
    IMPLICIT NONE
#ifdef W3_KOKKOS
    CHARACTER(LEN=64)       :: PNAME
    !
    ! WW_KOKKOS_PRESET and WW_KOKKOS_STRICT (PATCH.md sections 24 and 25),
    ! read once by the shim; the preset's parts reach every flag below.
    KOKKOS_STRICT = ( WW_KOKKOS_STRICT() == 1_C_INT )
    IF ( WW_KOKKOS_PRESET_STATUS() < 0_C_INT ) THEN
      CALL GET_ENVIRONMENT_VARIABLE ( 'WW_KOKKOS_PRESET', PNAME )
      WRITE (NDSE,'(A)') '*** WAVEWATCH III ERROR IN W3KOKKOSMD : '//     &
           'WW_KOKKOS_PRESET='//TRIM(PNAME)//' IS NOT A PRESET OF '//      &
           'kokkos/src/fortran_iface/presets.txt'
      CALL EXTCDE ( 1 )
    END IF
#endif
    !
    KOKKOS_SNL1 = ( WW_SNL1_ENABLED() == 1_C_INT )
    KOKKOS_SDS4 = ( WW_ST4_ENABLED(1_C_INT) == 1_C_INT )
    KOKKOS_SIN4 = ( WW_ST4_ENABLED(2_C_INT) == 1_C_INT )
    KOKKOS_SPR4 = ( WW_ST4_ENABLED(3_C_INT) == 1_C_INT )
    KOKKOS_SRCE = ( WW_SRCE_ENABLED() == 1_C_INT )
#ifdef W3_ST0
    KOKKOS_SPR0 = ( WW_ST0_ENABLED(1_C_INT) == 1_C_INT )
#endif
#if defined(W3_FLX1) || defined(W3_FLX2) || defined(W3_FLX3) || defined(W3_FLX4) || defined(W3_FLX5)
    KOKKOS_FLX1 = ( WW_FLX_ENABLED(1_C_INT) == 1_C_INT )
    KOKKOS_FLX2 = ( WW_FLX_ENABLED(2_C_INT) == 1_C_INT )
    KOKKOS_FLX3 = ( WW_FLX_ENABLED(3_C_INT) == 1_C_INT )
    KOKKOS_FLX4 = ( WW_FLX_ENABLED(4_C_INT) == 1_C_INT )
    KOKKOS_FLX5 = ( WW_FLX_ENABLED(5_C_INT) == 1_C_INT )
#endif
#ifdef W3_ST6
    KOKKOS_SWL6 = ( WW_SWL_ENABLED(1_C_INT) == 1_C_INT )
#endif
#ifdef W3_KOKKOS
    KOKKOS_GATH   = KOKKOS_PART ( 'GATH', HAS_GATH )
    KOKKOS_SCAT   = KOKKOS_PART ( 'SCAT', HAS_GATH )
    KOKKOS_UWND   = KOKKOS_PART ( 'UWND', HAS_UWND )
    KOKKOS_UTRN   = KOKKOS_PART ( 'UTRN', HAS_UTRN )
    KOKKOS_DZXY   = KOKKOS_PART ( 'DZXY', .TRUE. )
    KOKKOS_MAP3   = KOKKOS_PART ( 'MAP3', HAS_PR3 )
    KOKKOS_MAPT   = KOKKOS_PART ( 'MAPT', HAS_PR3 )
    KOKKOS_DISTAB = KOKKOS_PART ( 'DISTAB', .TRUE. )
#endif
    !
  END SUBROUTINE W3KOKKOS_SETUP
  !/ ------------------------------------------------------------------- /
  !> The state of WW_KOKKOS_<PART>: 0 off, 1 set to 1, 2 on by WW_KOKKOS_ALL=1.
  INTEGER FUNCTION KOKKOS_FLAG ( PART )
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: PART
    KOKKOS_FLAG = INT ( WW_KOKKOS_FLAG ( 'WW_KOKKOS_'//PART//C_NULL_CHAR ) )
  END FUNCTION KOKKOS_FLAG
#ifdef W3_KOKKOS
  !/ ------------------------------------------------------------------- /
  !> .TRUE. when part PART runs on Kokkos. SUPPORTED is whether its translation
  !> covers this switch file: WW_KOKKOS_ALL=1 then leaves the part on the Fortran,
  !> WW_KOKKOS_<PART>=1 stops the model rather than run the Fortran silently.
  LOGICAL FUNCTION KOKKOS_PART ( PART, SUPPORTED )
    USE W3ODATMD, ONLY: NDSE
    USE W3SERVMD, ONLY: EXTCDE
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: PART
    LOGICAL, INTENT(IN)          :: SUPPORTED
    INTEGER                      :: F
    F = KOKKOS_FLAG ( PART )
    KOKKOS_PART = F /= 0 .AND. SUPPORTED
    IF ( F == 1 .AND. .NOT. SUPPORTED ) THEN
      WRITE (NDSE,'(A)') '*** WAVEWATCH III ERROR IN W3KOKKOSMD : '//     &
           'WW_KOKKOS_'//PART//'=1, BUT ITS KOKKOS TRANSLATION DOES '//    &
           'NOT COVER THIS SWITCH FILE'
      CALL EXTCDE ( 1 )
    END IF
    IF ( F == 2 .AND. .NOT. SUPPORTED ) CALL KOKKOS_FALLBACK ( PART,      &
         'WW_KOKKOS_ALL=1 ASKS FOR IT, BUT ITS KOKKOS TRANSLATION DOES '// &
         'NOT COVER THIS SWITCH FILE' )
  END FUNCTION KOKKOS_PART
  !/ ------------------------------------------------------------------- /
  !> Part PART was asked on Kokkos and runs the Fortran for the REASON given.
  !> With WW_KOKKOS_STRICT=1 the model stops on a line naming both; without
  !> it the shim counts one call for the line it prints at exit. Called at
  !> set-up, and per step only on W3KOKKOS_SRCE_STEP's fallback branch.
  SUBROUTINE KOKKOS_FALLBACK ( PART, REASON )
    USE W3ODATMD, ONLY: NDSE
    USE W3SERVMD, ONLY: EXTCDE
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: PART, REASON
    IF ( KOKKOS_STRICT ) THEN
      WRITE (NDSE,'(A)') '*** WAVEWATCH III ERROR IN W3KOKKOSMD : '//     &
           'WW_KOKKOS_STRICT=1 AND PART '//PART//' WOULD RUN ON THE '//    &
           'FORTRAN: '//REASON
      CALL EXTCDE ( 1 )
    END IF
    CALL WW_KOKKOS_FALLBACK_ADD ( WW_KOKKOS_FALLBACK_SLOT ( PART//C_NULL_CHAR ) )
  END SUBROUTINE KOKKOS_FALLBACK
  !/ ------------------------------------------------------------------- /
  !> Record that part PART (WW_KOKKOS_<PART>) exists in this build and whether
  !> it runs on Kokkos (ON), for the parts line of W3KOKKOS_REPORT. Called by a
  !> wiring unit's W3KOKKOS_<UNIT>_SETUP, once per part, after its flag is final.
  SUBROUTINE W3KOKKOS_REGISTER ( PART, ON )
    USE W3ODATMD, ONLY: NDSE
    USE W3SERVMD, ONLY: EXTCDE
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: PART
    LOGICAL, INTENT(IN)          :: ON
    INTEGER                      :: I
    IF ( LEN_TRIM(PART) == 0 .OR. LEN_TRIM(PART) > LEN(KOKKOS_REGNAME) ) THEN
      WRITE (NDSE,'(A)') '*** WAVEWATCH III ERROR IN W3KOKKOSMD : '//     &
           'W3KOKKOS_REGISTER: BAD PART NAME "'//PART//'"'
      CALL EXTCDE ( 1 )
    END IF
    DO I = 1, KOKKOS_NREG
      IF ( KOKKOS_REGNAME(I) == PART ) THEN
        KOKKOS_REGON(I) = ON
        RETURN
      END IF
    END DO
    IF ( KOKKOS_NREG == KOKKOS_MAXREG ) THEN
      WRITE (NDSE,'(A)') '*** WAVEWATCH III ERROR IN W3KOKKOSMD : '//     &
           'W3KOKKOS_REGISTER: MORE THAN KOKKOS_MAXREG PARTS'
      CALL EXTCDE ( 1 )
    END IF
    KOKKOS_NREG = KOKKOS_NREG + 1
    KOKKOS_REGNAME(KOKKOS_NREG) = PART
    KOKKOS_REGON(KOKKOS_NREG) = ON
  END SUBROUTINE W3KOKKOS_REGISTER
  !/ ------------------------------------------------------------------- /
  !> One line in the log: every part this build can run on Kokkos, K (Kokkos)
  !> or F (Fortran) for this run, and how many are on Kokkos. Call from W3INIT
  !> after every W3KOKKOS_*_SETUP.
  SUBROUTINE W3KOKKOS_REPORT ( NDS )
    IMPLICIT NONE
    INTEGER, INTENT(IN)     :: NDS
    CHARACTER(LEN=4096)     :: LINE
    INTEGER                 :: NON, NALL, I
    IF ( WW_KOKKOS_PRESET_STATUS() == 1_C_INT ) THEN
      CALL GET_ENVIRONMENT_VARIABLE ( 'WW_KOKKOS_PRESET', LINE )
      WRITE (NDS,'(A)') '  Kokkos preset (WW_KOKKOS_PRESET): '//TRIM(LINE)
    END IF
    LINE = ''
    NON = 0
    NALL = 0
#ifdef W3_NL1
    CALL ADD ( 'SNL1', KOKKOS_SNL1 )
#endif
#ifdef W3_ST4
    CALL ADD ( 'SDS4', KOKKOS_SDS4 )
    CALL ADD ( 'SIN4', KOKKOS_SIN4 )
    CALL ADD ( 'SPR4', KOKKOS_SPR4 )
    CALL ADD ( 'ST4_TABLES', KOKKOS_FLAG('ST4_TABLES') /= 0 .AND.        &
         ( KOKKOS_SDS4 .OR. KOKKOS_SIN4 .OR. KOKKOS_SPR4 .OR. KOKKOS_SRCE ) )
#endif
#if defined(W3_ST4) && defined(W3_NL1)
    CALL ADD ( 'SRCE', KOKKOS_SRCE )
#endif
#ifdef W3_ST0
    CALL ADD ( 'SPR0', KOKKOS_SPR0 )
#endif
#ifdef W3_ST1
    CALL ADD ( 'SPR1', KOKKOS_SPR1 )
    CALL ADD ( 'SIN1', KOKKOS_SIN1 )
    CALL ADD ( 'SDS1', KOKKOS_SDS1 )
#endif
#ifdef W3_ST2
    CALL ADD ( 'SPR2', KOKKOS_SPR2 )
    CALL ADD ( 'SIN2', KOKKOS_SIN2 )
    CALL ADD ( 'SDS2', KOKKOS_SDS2 )
#endif
#ifdef W3_ST3
    CALL ADD ( 'SPR3', KOKKOS_SPR3 )
    CALL ADD ( 'SIN3', KOKKOS_SIN3 )
    CALL ADD ( 'SDS3', KOKKOS_SDS3 )
#endif
#ifdef W3_ST6
    CALL ADD ( 'SPR6', KOKKOS_SPR6 )
    CALL ADD ( 'SIN6', KOKKOS_SIN6 )
    CALL ADD ( 'SDS6', KOKKOS_SDS6 )
    CALL ADD ( 'SWL6', KOKKOS_SWL6 )
#endif
#ifdef W3_FLX1
    CALL ADD ( 'FLX1', KOKKOS_FLX1 )
#endif
#ifdef W3_FLX2
    CALL ADD ( 'FLX2', KOKKOS_FLX2 )
#endif
#ifdef W3_FLX3
    CALL ADD ( 'FLX3', KOKKOS_FLX3 )
#endif
#ifdef W3_FLX4
    CALL ADD ( 'FLX4', KOKKOS_FLX4 )
#endif
#ifdef W3_FLX5
    CALL ADD ( 'FLX5', KOKKOS_FLX5 )
#endif
#if defined(W3_FLX2) || defined(W3_FLX3)
    CALL ADD ( 'FLX_TABLES', KOKKOS_FLAG('FLX_TABLES') /= 0 .AND.        &
         ( KOKKOS_FLX2 .OR. KOKKOS_FLX3 ) )
#endif
    IF ( HAS_GATH ) CALL ADD ( 'GATH', KOKKOS_GATH )
    IF ( HAS_GATH ) CALL ADD ( 'SCAT', KOKKOS_SCAT )
    IF ( HAS_UWND ) CALL ADD ( 'UWND', KOKKOS_UWND )
    IF ( HAS_UTRN ) CALL ADD ( 'UTRN', KOKKOS_UTRN )
    CALL ADD ( 'DZXY', KOKKOS_DZXY )
    IF ( HAS_PR3 ) CALL ADD ( 'MAP3', KOKKOS_MAP3 )
    IF ( HAS_PR3 ) CALL ADD ( 'MAPT', KOKKOS_MAPT )
    CALL ADD ( 'DISTAB', KOKKOS_DISTAB )
    ! The list above is closed (357f575c): a new part registers from its own
    ! unit module (W3KOKKOS_REGISTER) and is printed here.
    DO I = 1, KOKKOS_NREG
      CALL ADD ( TRIM(KOKKOS_REGNAME(I)), KOKKOS_REGON(I) )
    END DO
    WRITE (NDS,'(A,I0,A,I0,A)') '  Kokkos parts (K Kokkos, F Fortran):'//  &
         TRIM(LINE)//' (', NON, ' of ', NALL, ' on Kokkos)'
  CONTAINS
    SUBROUTINE ADD ( NAME, ON )
      CHARACTER(LEN=*), INTENT(IN) :: NAME
      LOGICAL, INTENT(IN)          :: ON
      NALL = NALL + 1
      IF ( ON ) NON = NON + 1
      LINE = TRIM(LINE)//' '//NAME//'='//MERGE('K', 'F', ON)
    END SUBROUTINE ADD
  END SUBROUTINE W3KOKKOS_REPORT
#endif
#ifdef W3_ST0
  !/ ------------------------------------------------------------------- /
  !> @brief Give the shim grid IMOD's ST0 scalars and arrays.
  !>
  !> Call from W3INIT after W3IOGR, with W3SETG done for IMOD, so the
  !> W3GDATMD aliases hold this grid's values.
  !>
  SUBROUTINE W3KOKKOS_ST0_SETUP ( IMOD )
    USE W3GDATMD, ONLY: NK, NTH, NSPEC, FTE, FTF, FTWN, SIG, DDEN
    IMPLICIT NONE
    INTEGER, INTENT(IN)     :: IMOD
    REAL(C_FLOAT)           :: RPAR(NR0PAR)
    INTEGER(C_INT)          :: IPAR(NI0PAR)
    !
    RPAR(R0_FTE+1)   = FTE
    RPAR(R0_FTF+1)   = FTF
    RPAR(R0_FTWN+1)  = FTWN
    IPAR(I0_NK+1)    = NK
    IPAR(I0_NTH+1)   = NTH
    IPAR(I0_NSPEC+1) = NSPEC
    CALL ST0_CHECK ( 'WW_ST0_INIT',                                     &
         WW_ST0_INIT ( IMOD, RPAR, NR0PAR, IPAR, NI0PAR ) )
    ! SIG is SIG(0:MK+1) (w3gdatmd.F90:2066), DDEN is DDEN(MK): the shim
    ! takes (1:NK) of each from the LBOUND it is given.
    CALL ST0_SET_R1 ( IMOD, A0_SIG, SIG, LBOUND(SIG) )
    CALL ST0_SET_R1 ( IMOD, A0_DDEN, DDEN, LBOUND(DDEN) )
    CALL ST0_CHECK ( 'WW_ST0_COMMIT', WW_ST0_COMMIT ( IMOD ) )
    !
  END SUBROUTINE W3KOKKOS_ST0_SETUP
  !/ ------------------------------------------------------------------- /
  !> Stop the model on a non-zero status of the shim.
  SUBROUTINE ST0_CHECK ( WHAT, IERR )
    USE W3ODATMD, ONLY: NDSE
    USE W3SERVMD, ONLY: EXTCDE
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: WHAT
    INTEGER(C_INT), INTENT(IN)   :: IERR
    IF ( IERR /= 0_C_INT ) THEN
      WRITE (NDSE,'(A,I0)') '*** WAVEWATCH III ERROR IN W3KOKKOSMD : '// &
           'KOKKOS '//WHAT//' FAILED, CODE ', IERR
      CALL EXTCDE ( 1 )
    END IF
  END SUBROUTINE ST0_CHECK
  !/ ------------------------------------------------------------------- /
  !> Register one array. X is assumed-shape, so its own bounds are 1-based:
  !> the actual's LBOUND travels in LB, its SHAPE in SHAPE(X).
  SUBROUTINE ST0_SET_R1 ( IMOD, ID, X, LB )
    INTEGER, INTENT(IN)     :: IMOD, ID, LB(1)
    REAL, INTENT(IN)        :: X(:)
    CALL ST0_CHECK ( 'WW_ST0_SET_REAL', WW_ST0_SET_REAL ( IMOD, ID, X, &
         1, INT(LB,C_INT), INT(SHAPE(X),C_INT) ) )
  END SUBROUTINE ST0_SET_R1
  !/ ------------------------------------------------------------------- /
  !> W3SPR0 on Kokkos for one point, the argument list of W3SPR0.
  !> Serialised: the shim's contexts are unlocked and W3SRCE runs inside
  !> !$OMP PARALLEL under W3_OMPG / W3_OMP0.
  SUBROUTINE W3KOKKOS_SPR0 ( A, CG, WN, EMEAN, FMEAN, WNMEAN, AMAX )
    USE W3GDATMD, ONLY: NK, NSPEC, IGRID
    IMPLICIT NONE
    REAL, INTENT(IN)        :: A(NSPEC), CG(NK), WN(NK)
    REAL, INTENT(OUT)       :: EMEAN, FMEAN, WNMEAN, AMAX
    REAL(C_FLOAT)           :: EM(1), FM(1), WM(1), AM(1)
    INTEGER(C_INT)          :: IERR
    !$OMP CRITICAL (WW_KOKKOS_ST0)
    CALL WW_SPR0 ( IGRID, 1, A, CG, WN, EM, FM, WM, AM )
    IERR = WW_ST0_LAST_ERROR()
    !$OMP END CRITICAL (WW_KOKKOS_ST0)
    CALL ST0_CHECK ( 'W3SPR0', IERR )
    EMEAN = EM(1)
    FMEAN = FM(1)
    WNMEAN = WM(1)
    AMAX = AM(1)
  END SUBROUTINE W3KOKKOS_SPR0
#endif
#ifdef W3_ST4
  !/ ------------------------------------------------------------------- /
  !> @brief Give the shim grid IMOD's ST4 scalars and arrays.
  !>
  !> Call from W3INIT after W3IOGR, with W3SETG/W3SETO done for IMOD, so the
  !> W3GDATMD aliases, the W3SRC4MD tables and FWTABLE hold this grid's values.
  !>
  SUBROUTINE W3KOKKOS_ST4_SETUP ( IMOD )
    USE W3GDATMD, ONLY: NK, NTH, NSPEC, DTH, XFR, FTE, FTF, AAIRCMIN,  &
         AAIRGB, WWNMEANPTAIL, SSTXFTFTAIL, AALPHA, BBETA, ZZ0MAX,     &
         ZZ0RAT, ZZALP, SSINTHP, TTAUWSHELTER, SSWELLF, SSDSC, SSDSBR, &
         SINTAILPAR, SSDSP, WWNMEANP, SSTXFTWN, SSDSBRF1, SSDSBINT,    &
         SSDSBCK, SSDSHCK, SSDSABK, SSDSPBK, CAPCHNK, ZZWND, SSDSCOS,  &
         SSDSDTH, SSDSBT, SSDSBM,                                      &
         SIG, SIG2, DSIP, DDEN, DDEN2, ESIN, ECOS, TH, SATWEIGHTS,     &
         CUMULW, DCKI, QBI, SATINDICES, IKTAB
#ifdef W3_IG1
    USE W3GDATMD, ONLY: IGPARS
#endif
    USE W3SRC4MD, ONLY: TAUT, TAUHFT, TAUHFT2, DELUST, DELALP,        &
         DELTAUW, DELU, DELTAIL
    USE CONSTANTS, ONLY: DELAB, FWTABLE
    IMPLICIT NONE
    INTEGER, INTENT(IN)     :: IMOD
    REAL(C_FLOAT)           :: RPAR(NRPAR)
    INTEGER(C_INT)          :: IPAR(NIPAR)
    INTEGER                 :: J
    !
    RPAR = 0.
    IPAR = 0
    RPAR(R_DTH+1)          = DTH
    RPAR(R_XFR+1)          = XFR
    RPAR(R_FTE+1)          = FTE
    RPAR(R_FTF+1)          = FTF
    RPAR(R_AAIRCMIN+1)     = AAIRCMIN
    RPAR(R_AAIRGB+1)       = AAIRGB
#ifdef W3_IG1
    RPAR(R_IGPARS5+1)      = IGPARS(5)
#endif
    RPAR(R_WWNMEANPTAIL+1) = WWNMEANPTAIL
    RPAR(R_SSTXFTFTAIL+1)  = SSTXFTFTAIL
    RPAR(R_AALPHA+1)       = AALPHA
    RPAR(R_BBETA+1)        = BBETA
    RPAR(R_ZZ0MAX+1)       = ZZ0MAX
    RPAR(R_ZZ0RAT+1)       = ZZ0RAT
    RPAR(R_ZZALP+1)        = ZZALP
    RPAR(R_SSINTHP+1)      = SSINTHP
    RPAR(R_TTAUWSHELTER+1) = TTAUWSHELTER
    DO J = 1, 7
      RPAR(R_SSWELLF+J)    = SSWELLF(J)
    END DO
    DO J = 1, 21
      RPAR(R_SSDSC+J)      = SSDSC(J)
    END DO
    RPAR(R_SSDSBR+1)       = SSDSBR
    DO J = 1, 5
      RPAR(R_SINTAILPAR+J) = SINTAILPAR(J)
    END DO
    RPAR(R_SSDSP+1)        = SSDSP
    RPAR(R_WWNMEANP+1)     = WWNMEANP
    RPAR(R_SSTXFTWN+1)     = SSTXFTWN
    RPAR(R_SSDSBRF1+1)     = SSDSBRF1
    RPAR(R_SSDSBINT+1)     = SSDSBINT
    RPAR(R_SSDSBCK+1)      = SSDSBCK
    RPAR(R_SSDSHCK+1)      = SSDSHCK
    RPAR(R_SSDSABK+1)      = SSDSABK
    RPAR(R_SSDSPBK+1)      = SSDSPBK
    DO J = 1, 10
      RPAR(R_CAPCHNK+J)    = CAPCHNK(J)
    END DO
    RPAR(R_ZZWND+1)        = ZZWND
    RPAR(R_SSDSCOS+1)      = SSDSCOS
    RPAR(R_SSDSDTH+1)      = SSDSDTH
    RPAR(R_SSDSBT+1)       = SSDSBT
    ! SSDSBM is SSDSBM(0:4) (w3gdatmd.F90:915); the pointer keeps that base.
    DO J = 0, 4
      RPAR(R_SSDSBM+1+J)   = SSDSBM(J)
    END DO
    RPAR(R_DELUST+1)       = DELUST
    RPAR(R_DELALP+1)       = DELALP
    RPAR(R_DELTAUW+1)      = DELTAUW
    RPAR(R_DELU+1)         = DELU
    RPAR(R_DELTAIL+1)      = DELTAIL
    RPAR(R_DELAB+1)        = DELAB
    !
    ! MK, MTH, MSPEC are W3DIMS arguments, not module variables: read them off
    ! the arrays W3DIMS allocated, SIG(0:MK+1), TH(MTH), SIG2(MSPEC).
    IPAR(I_NK+1)           = NK
    IPAR(I_NTH+1)          = NTH
    IPAR(I_NSPEC+1)        = NSPEC
    IPAR(I_MK+1)           = UBOUND(SIG,1) - 1
    IPAR(I_MTH+1)          = SIZE(TH)
    IPAR(I_MSPEC+1)        = SIZE(SIG2)
#ifdef W3_STAB3
    IPAR(I_STAB3+1)        = 1
#endif
#ifdef W3_IG1
    IPAR(I_IG1+1)          = 1
#endif
#ifdef W3_FLX5
    IPAR(I_FLX5+1)         = 1
#endif
    !
    CALL ST4_CHECK ( 'WW_ST4_INIT',                                     &
         WW_ST4_INIT ( IMOD, RPAR, NRPAR, IPAR, NIPAR ) )
    CALL ST4_SET_R1 ( IMOD, A_SIG, SIG, LBOUND(SIG) )
    CALL ST4_SET_R1 ( IMOD, A_SIG2, SIG2, LBOUND(SIG2) )
    CALL ST4_SET_R1 ( IMOD, A_DSIP, DSIP, LBOUND(DSIP) )
    CALL ST4_SET_R1 ( IMOD, A_DDEN, DDEN, LBOUND(DDEN) )
    CALL ST4_SET_R1 ( IMOD, A_DDEN2, DDEN2, LBOUND(DDEN2) )
    CALL ST4_SET_R1 ( IMOD, A_ESIN, ESIN, LBOUND(ESIN) )
    CALL ST4_SET_R1 ( IMOD, A_ECOS, ECOS, LBOUND(ECOS) )
    CALL ST4_SET_R1 ( IMOD, A_TH, TH, LBOUND(TH) )
    CALL ST4_SET_R2 ( IMOD, A_SATWEIGHTS, SATWEIGHTS, LBOUND(SATWEIGHTS) )
    CALL ST4_SET_R2 ( IMOD, A_CUMULW, CUMULW, LBOUND(CUMULW) )
    CALL ST4_SET_R2 ( IMOD, A_DCKI, DCKI, LBOUND(DCKI) )
    CALL ST4_SET_R2 ( IMOD, A_QBI, QBI, LBOUND(QBI) )
    CALL ST4_SET_I2 ( IMOD, A_SATINDICES, SATINDICES, LBOUND(SATINDICES) )
    CALL ST4_SET_I2 ( IMOD, A_IKTAB, IKTAB, LBOUND(IKTAB) )
    ! Module tables: INSIN4 allocates them only when SINTAILPAR(1) > 0.5
    ! (TAUHFT2 also needs TTAUWSHELTER > 0), w3src4md.F90:1118-1127.
    IF ( ALLOCATED(TAUT) )                                              &
         CALL ST4_SET_R2 ( IMOD, A_TAUT, TAUT, LBOUND(TAUT) )
    IF ( ALLOCATED(TAUHFT) )                                            &
         CALL ST4_SET_R2 ( IMOD, A_TAUHFT, TAUHFT, LBOUND(TAUHFT) )
    IF ( ALLOCATED(TAUHFT2) )                                           &
         CALL ST4_SET_R3 ( IMOD, A_TAUHFT2, TAUHFT2, LBOUND(TAUHFT2) )
    CALL ST4_SET_R1 ( IMOD, A_FWTABLE, FWTABLE, LBOUND(FWTABLE) )
    CALL ST4_CHECK ( 'WW_ST4_COMMIT', WW_ST4_COMMIT ( IMOD ) )
    !
  END SUBROUTINE W3KOKKOS_ST4_SETUP
  !/ ------------------------------------------------------------------- /
  !> Stop the model on a non-zero status of the shim.
  SUBROUTINE ST4_CHECK ( WHAT, IERR )
    USE W3ODATMD, ONLY: NDSE
    USE W3SERVMD, ONLY: EXTCDE
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: WHAT
    INTEGER(C_INT), INTENT(IN)   :: IERR
    IF ( IERR /= 0_C_INT ) THEN
      WRITE (NDSE,'(A,I0)') '*** WAVEWATCH III ERROR IN W3KOKKOSMD : '// &
           'KOKKOS '//WHAT//' FAILED, CODE ', IERR
      CALL EXTCDE ( 1 )
    END IF
  END SUBROUTINE ST4_CHECK
  !/ ------------------------------------------------------------------- /
  !> Register one array. X is assumed-shape, so its own bounds are 1-based:
  !> the actual's LBOUND travels in LB, its SHAPE in SHAPE(X).
  SUBROUTINE ST4_SET_R1 ( IMOD, ID, X, LB )
    INTEGER, INTENT(IN)     :: IMOD, ID, LB(1)
    REAL, INTENT(IN)        :: X(:)
    CALL ST4_CHECK ( 'WW_ST4_SET_REAL', WW_ST4_SET_REAL ( IMOD, ID, X, &
         1, INT(LB,C_INT), INT(SHAPE(X),C_INT) ) )
  END SUBROUTINE ST4_SET_R1
  SUBROUTINE ST4_SET_R2 ( IMOD, ID, X, LB )
    INTEGER, INTENT(IN)     :: IMOD, ID, LB(2)
    REAL, INTENT(IN)        :: X(:,:)
    CALL ST4_CHECK ( 'WW_ST4_SET_REAL', WW_ST4_SET_REAL ( IMOD, ID, X, &
         2, INT(LB,C_INT), INT(SHAPE(X),C_INT) ) )
  END SUBROUTINE ST4_SET_R2
  SUBROUTINE ST4_SET_R3 ( IMOD, ID, X, LB )
    INTEGER, INTENT(IN)     :: IMOD, ID, LB(3)
    REAL, INTENT(IN)        :: X(:,:,:)
    CALL ST4_CHECK ( 'WW_ST4_SET_REAL', WW_ST4_SET_REAL ( IMOD, ID, X, &
         3, INT(LB,C_INT), INT(SHAPE(X),C_INT) ) )
  END SUBROUTINE ST4_SET_R3
  SUBROUTINE ST4_SET_I2 ( IMOD, ID, X, LB )
    INTEGER, INTENT(IN)     :: IMOD, ID, LB(2)
    INTEGER, INTENT(IN)     :: X(:,:)
    CALL ST4_CHECK ( 'WW_ST4_SET_INT', WW_ST4_SET_INT ( IMOD, ID, X,   &
         2, INT(LB,C_INT), INT(SHAPE(X),C_INT) ) )
  END SUBROUTINE ST4_SET_I2
  !/ ------------------------------------------------------------------- /
  !> W3SDS4 on Kokkos for one point, the argument list of W3SDS4 less IX, IY.
  !> Serialised: the shim's contexts are unlocked and W3SRCE runs inside
  !> !$OMP PARALLEL under W3_OMPG / W3_OMP0.
  SUBROUTINE W3KOKKOS_SDS4 ( A, K, CG, USTAR, USDIR, DEPTH, DAIR, SRHS, &
       DDIAG, BRLAMBDA, WHITECAP, DLWMEAN )
    USE W3GDATMD, ONLY: NK, NSPEC, IGRID
    USE W3ODATMD, ONLY: FLOGRD
    IMPLICIT NONE
    REAL, INTENT(IN)        :: A(NSPEC), K(NK), CG(NK), USTAR, USDIR,  &
                               DEPTH, DAIR, DLWMEAN
    REAL, INTENT(INOUT)     :: SRHS(NSPEC), DDIAG(NSPEC),               &
                               BRLAMBDA(NSPEC), WHITECAP(4)
    REAL(C_FLOAT)           :: US(1), UD(1), DP(1), DA(1), DL(1)
    INTEGER(C_INT)          :: IERR
    US(1) = USTAR
    UD(1) = USDIR
    DP(1) = DEPTH
    DA(1) = DAIR
    DL(1) = DLWMEAN
    !$OMP CRITICAL (WW_KOKKOS_ST4)
    CALL WW_SDS4 ( IGRID, 1, A, K, CG, US, UD, DP, DA, DL,              &
         MERGE(1_C_INT, 0_C_INT, FLOGRD(5,7)),                          &
         MERGE(1_C_INT, 0_C_INT, FLOGRD(5,8)),                          &
         SRHS, DDIAG, BRLAMBDA, WHITECAP )
    IERR = WW_ST4_LAST_ERROR()
    !$OMP END CRITICAL (WW_KOKKOS_ST4)
    CALL ST4_CHECK ( 'W3SDS4', IERR )
  END SUBROUTINE W3KOKKOS_SDS4
  !/ ------------------------------------------------------------------- /
  !> W3SIN4 on Kokkos for one point, the argument list of W3SIN4 less IX, IY
  !> and BRLAMBDA, which W3SIN4 does not use.
  SUBROUTINE W3KOKKOS_SIN4 ( A, CG, K, U, USTAR, DRAT, AS, USDIR, Z0,  &
       CD, TAUWX, TAUWY, TAUWNX, TAUWNY, S, D, LLWS )
    USE W3GDATMD, ONLY: NK, NSPEC, IGRID
    IMPLICIT NONE
    REAL, INTENT(IN)        :: A(NSPEC), CG(NK), K(NSPEC), U, USTAR,   &
                               DRAT, AS, USDIR, Z0, CD
    REAL, INTENT(INOUT)     :: TAUWX, TAUWY, TAUWNX, TAUWNY,            &
                               S(NSPEC), D(NSPEC)
    LOGICAL, INTENT(INOUT)  :: LLWS(NSPEC)
    REAL(C_FLOAT)           :: U1(1), US(1), DR(1), AS1(1), UD(1),      &
                               Z01(1), CD1(1), TX(1), TY(1), TNX(1),    &
                               TNY(1)
    INTEGER(C_INT)          :: LW(NSPEC), IERR
    U1(1) = U
    US(1) = USTAR
    DR(1) = DRAT
    AS1(1) = AS
    UD(1) = USDIR
    Z01(1) = Z0
    CD1(1) = CD
    TX(1) = TAUWX
    TY(1) = TAUWY
    TNX(1) = TAUWNX
    TNY(1) = TAUWNY
    LW = MERGE(1_C_INT, 0_C_INT, LLWS)
    !$OMP CRITICAL (WW_KOKKOS_ST4)
    CALL WW_SIN4 ( IGRID, 1, A, CG, K, U1, US, DR, AS1, UD, Z01, CD1,   &
         TX, TY, TNX, TNY, S, D, LW )
    IERR = WW_ST4_LAST_ERROR()
    !$OMP END CRITICAL (WW_KOKKOS_ST4)
    CALL ST4_CHECK ( 'W3SIN4', IERR )
    TAUWX = TX(1)
    TAUWY = TY(1)
    TAUWNX = TNX(1)
    TAUWNY = TNY(1)
    LLWS = ( LW /= 0_C_INT )
  END SUBROUTINE W3KOKKOS_SIN4
  !/ ------------------------------------------------------------------- /
  !> W3SPR4 on Kokkos for one point, the argument list of W3SPR4 without
  !> W3_FLX5 (refused by WW_ST4_INIT and at configure time).
  SUBROUTINE W3KOKKOS_SPR4 ( A, CG, WN, EMEAN, FMEAN, FMEAN1, WNMEAN,  &
       AMAX, U, UDIR, USTAR, USDIR, TAUWX, TAUWY, CD, Z0, CHARN, LLWS,  &
       FMEANWS, DLWMEAN )
    USE W3GDATMD, ONLY: NK, NSPEC, IGRID
    IMPLICIT NONE
    REAL, INTENT(IN)        :: A(NSPEC), CG(NK), WN(NK), U, UDIR,      &
                               TAUWX, TAUWY
    LOGICAL, INTENT(IN)     :: LLWS(NSPEC)
    REAL, INTENT(INOUT)     :: USTAR, USDIR, EMEAN, FMEAN, FMEAN1,      &
                               WNMEAN, AMAX, CD, Z0, CHARN, FMEANWS,    &
                               DLWMEAN
    REAL(C_FLOAT)           :: U1(1), UD1(1), TX(1), TY(1), US(1),      &
                               UD(1), EM(1), FM(1), FM1(1), WM(1),      &
                               AM(1), CD1(1), Z01(1), CH(1), FWS(1),    &
                               DL(1)
    INTEGER(C_INT)          :: LW(NSPEC), IERR
    U1(1) = U
    UD1(1) = UDIR
    TX(1) = TAUWX
    TY(1) = TAUWY
    US(1) = USTAR
    UD(1) = USDIR
    EM(1) = EMEAN
    FM(1) = FMEAN
    FM1(1) = FMEAN1
    WM(1) = WNMEAN
    AM(1) = AMAX
    CD1(1) = CD
    Z01(1) = Z0
    CH(1) = CHARN
    FWS(1) = FMEANWS
    DL(1) = DLWMEAN
    LW = MERGE(1_C_INT, 0_C_INT, LLWS)
    !$OMP CRITICAL (WW_KOKKOS_ST4)
    CALL WW_SPR4 ( IGRID, 1, A, CG, WN, U1, UD1, TX, TY, LW, US, UD,    &
         EM, FM, FM1, WM, AM, CD1, Z01, CH, FWS, DL )
    IERR = WW_ST4_LAST_ERROR()
    !$OMP END CRITICAL (WW_KOKKOS_ST4)
    CALL ST4_CHECK ( 'W3SPR4', IERR )
    USTAR = US(1)
    USDIR = UD(1)
    EMEAN = EM(1)
    FMEAN = FM(1)
    FMEAN1 = FM1(1)
    WNMEAN = WM(1)
    AMAX = AM(1)
    CD = CD1(1)
    Z0 = Z01(1)
    CHARN = CH(1)
    FMEANWS = FWS(1)
    DLWMEAN = DL(1)
  END SUBROUTINE W3KOKKOS_SPR4
#endif
#if defined(W3_ST4) && defined(W3_NL1)
  !/ ------------------------------------------------------------------- /
  !> @brief Give the shim grid IMOD's W3SRCE scalars and arrays.
  !>
  !> Call from W3INIT after WW_SNL1_INIT and W3KOKKOS_ST4_SETUP for IMOD: the
  !> Kokkos W3SRCE calls the Kokkos DIA and ST4 with those contexts.
  !>
  SUBROUTINE W3KOKKOS_SRCE_SETUP ( IMOD )
    USE W3GDATMD, ONLY: NK, NTH, NSPEC, SIG, DDEN, ECOS, ESIN, MAPWN,  &
         DMIN, DTMAX, DTMIN, FACTI1, FACTI2, FACHFA, FACP, XFLT, XREL,  &
         FHMAX, FFXFM, FFXPM, FFXFA, ICESCALES, IICEDISP, IC_NUMERICS,  &
         IQTPE, FACSD, FTTR
#ifdef W3_IC4
    USE W3GDATMD, ONLY: IC4PARS, IC4_KI, IC4_FC, IC4_CN, IC4_FMIN, IC4_KIBK
#endif
#ifdef W3_BT4
    USE CONSTANTS, ONLY: DELAB, FWTABLE
    USE W3GDATMD, ONLY: SBTCX
#endif
#ifdef W3_IS1
    USE W3GDATMD, ONLY: IS1C1, IS1C2
#endif
#ifdef W3_REF1
    USE W3GDATMD, ONLY: SX, SY, REFPARS, GTYPE, FLAGLL
#endif
#ifdef W3_FLD2
    USE W3GDATMD, ONLY: FLDALPHA, TAIL_ID, TAIL_LEV, TAIL_TRAN1, TAIL_TRAN2
#endif
    ! W3GDATMD declares these only under their switch; without it the packet
    ! keeps 0 and the switch gate below leaves W3SRCE to the Fortran.
#ifdef W3_LN1
    USE W3GDATMD, ONLY: SLNC1, FSPM, FSHF
#endif
#ifdef W3_BT1
    USE W3GDATMD, ONLY: SBTC1
#endif
#ifdef W3_DB1
    USE W3GDATMD, ONLY: SDBC1, SDBC2, FDONLY
#endif
    IMPLICIT NONE
    INTEGER, INTENT(IN)     :: IMOD
    REAL(C_FLOAT)           :: RPAR(NRSPAR)
    INTEGER(C_INT)          :: IPAR(NISPAR)
#ifdef W3_REF1
    REAL(C_FLOAT)           :: RREF1(REF1_NRPAR)
    INTEGER(C_INT)          :: IREF1(REF1_NIPAR)
#endif
    INTEGER                 :: J
#ifdef W3_FLD2
    ! W3FLD2's INFLD copies the tail parameters of the grid current at the
    ! thread's first call (w3fld1md.F90:861-864) and keeps them for every grid.
    ! The kernel reads each grid's own, equal to those unless two grids of one
    ! run differ: the first grid's are kept and a different one stops the part.
    LOGICAL, SAVE           :: TAIL_SEEN = .FALSE.
    INTEGER, SAVE           :: TAIL_ID0
    REAL, SAVE              :: TAIL_P0(3)
#endif
    !
    RPAR = 0.
    IPAR = 0
    RPAR(RS_DMIN+1)   = DMIN
    RPAR(RS_DTMAX+1)  = DTMAX
    RPAR(RS_DTMIN+1)  = DTMIN
    RPAR(RS_FACTI1+1) = FACTI1
    RPAR(RS_FACTI2+1) = FACTI2
    RPAR(RS_FACHFA+1) = FACHFA
    RPAR(RS_FACP+1)   = FACP
    RPAR(RS_XFLT+1)   = XFLT
    RPAR(RS_XREL+1)   = XREL
    RPAR(RS_FHMAX+1)  = FHMAX
    RPAR(RS_FFXFM+1)  = FFXFM
    RPAR(RS_FFXPM+1)  = FFXPM
    RPAR(RS_FFXFA+1)  = FFXFA
    DO J = 1, 4
      RPAR(RS_ICESCALES+J) = ICESCALES(J)
    END DO
#ifdef W3_LN1
    RPAR(RS_SLNC1+1)  = SLNC1
    RPAR(RS_FSPM+1)   = FSPM
    RPAR(RS_FSHF+1)   = FSHF
#endif
#ifdef W3_BT1
    RPAR(RS_SBTC1+1)  = SBTC1
#endif
#ifdef W3_DB1
    RPAR(RS_SDBC1+1)  = SDBC1
    RPAR(RS_SDBC2+1)  = SDBC2
#endif
    IPAR(IS_NK+1)     = NK
    IPAR(IS_NTH+1)    = NTH
    IPAR(IS_NSPEC+1)  = NSPEC
    IPAR(IS_IQTPE+1)  = IQTPE
    IPAR(IS_IICEDISP+1)    = MERGE(1, 0, IICEDISP)
    IPAR(IS_IC_NUMERICS+1) = MERGE(1, 0, IC_NUMERICS)
    RPAR(RS_FACSD+1)       = FACSD
    RPAR(RS_FTTR+1)        = FTTR
#ifdef W3_LN1
    IPAR(IS_LN1+1)         = 1
#endif
#ifdef W3_SEED
    IPAR(IS_SEED+1)        = 1
#endif
#ifdef W3_FLD2
    IPAR(IS_FLD2+1)        = 1
    RPAR(RS_FLDALPHA+1)    = FLDALPHA
    RPAR(RS_TAIL_LEV+1)    = TAIL_LEV
    RPAR(RS_TAIL_TRAN1+1)  = TAIL_TRAN1
    RPAR(RS_TAIL_TRAN2+1)  = TAIL_TRAN2
    IPAR(IS_TAIL_ID+1)     = TAIL_ID
    IF ( .NOT. TAIL_SEEN ) THEN
      TAIL_SEEN = .TRUE.
      TAIL_ID0 = TAIL_ID
      TAIL_P0 = (/ TAIL_LEV, TAIL_TRAN1, TAIL_TRAN2 /)
    ELSE IF ( TAIL_ID /= TAIL_ID0 .OR. TAIL_LEV /= TAIL_P0(1) .OR.      &
         TAIL_TRAN1 /= TAIL_P0(2) .OR. TAIL_TRAN2 /= TAIL_P0(3) ) THEN
      KOKKOS_SRCE = .FALSE.
      CALL KOKKOS_FALLBACK ( 'SRCE', 'THE GRIDS DIFFER IN THE FLD TAIL '// &
           'PARAMETERS, WHICH W3FLD2 TAKES FROM THE FIRST GRID IT RUNS ON' )
      RETURN
    END IF
#endif
#ifdef W3_DB1
    IPAR(IS_FDONLY+1)      = MERGE(1, 0, FDONLY)
#endif
    ! The kernel translates W3SRCE as switch_lab_shrd compiles it, with SEED
    ! and FLD2 each in or out, and with LN0 or SEED in place of LN1 (VSLN is
    ! then zero, w3srcemd.F90:938-940): BT1, DB1 and MLIM on, ST4 and NL1 (the
    ! caller's), none of the other switches W3SRCE, W3SLN1, W3SBT1, W3SDB1,
    ! W3FLD2 branch on (W3_OMPG changes no arithmetic and is allowed). FLD1 is
    ! not translated.
#if ( defined(W3_BT1) || defined(W3_BT4) ) && defined(W3_DB1) && defined(W3_MLIM) && ( defined(W3_LN1) || defined(W3_LN0) || defined(W3_SEED) )
#if !defined(W3_BS1) && !defined(W3_BT8) && !defined(W3_BT9) && !defined(W3_DEBUGSRC) && !defined(W3_DEBUGRUN)
#if !defined(W3_FLD1) && !defined(W3_FLX1) && !defined(W3_FLX2) && !defined(W3_FLX3) && !defined(W3_FLX4) && !defined(W3_FLX5)
#if !defined(W3_IC2) && !defined(W3_IC3) && !defined(W3_IC5) && !defined(W3_IG1) && !defined(W3_IS2)
#if !defined(W3_NL0) && !defined(W3_NL2) && !defined(W3_NL3) && !defined(W3_NL4) && !defined(W3_NL5) && !defined(W3_NLS) && !defined(W3_NNT)
#if !defined(W3_PDLIB) && !defined(W3_S) && !defined(W3_T) && !defined(W3_T0) && !defined(W3_T1) && !defined(W3_UOST)
#if !defined(W3_ST0) && !defined(W3_ST1) && !defined(W3_ST2) && !defined(W3_ST3) && !defined(W3_ST6) && !defined(W3_STAB3)
    IPAR(IS_LAB_SWITCH+1)  = 1
#endif
#endif
#endif
#endif
#endif
#endif
#endif
    ! WW_KOKKOS_ALL=1 on a switch file the kernel does not translate: keep the
    ! Fortran W3SRCE. WW_KOKKOS_SRCE=1 there still stops in WW_SRCE_INIT.
    IF ( IPAR(IS_LAB_SWITCH+1) /= 1 ) THEN
      IF ( KOKKOS_FLAG('SRCE') == 2 ) THEN
        KOKKOS_SRCE = .FALSE.
        CALL KOKKOS_FALLBACK ( 'SRCE', 'WW_KOKKOS_ALL=1 ASKS FOR IT, BUT '// &
             'THE SWITCH FILE IS NOT THE ONE ITS KERNEL TRANSLATES '//      &
             '(switch_lab_shrd''s source terms)' )
        RETURN
      END IF
    END IF
    !
    CALL SRCE_CHECK ( 'WW_SRCE_INIT', WW_SRCE_INIT ( IMOD, RPAR, NRSPAR, &
         IPAR, NISPAR, SIG(1:NK), DDEN(1:NK), ECOS(1:NSPEC),             &
         ESIN(1:NSPEC), MAPWN(1:NSPEC) ) )
#ifdef W3_REF1
    RREF1 = 0.
    IREF1 = 0
    RREF1(REF1_R_SX+1) = SX
    RREF1(REF1_R_SY+1) = SY
    RREF1(REF1_R_REFPARS+1:REF1_R_REFPARS+10) = REFPARS(1:10)
    IREF1(REF1_I_NK+1) = NK
    IREF1(REF1_I_NTH+1) = NTH
    IREF1(REF1_I_NSPEC+1) = NSPEC
    IREF1(REF1_I_GTYPE+1) = GTYPE
    IREF1(REF1_I_FLAGLL+1) = MERGE(1,0,FLAGLL)
    CALL SRCE_CHECK ( 'WW_SRCE_REF1_INIT', WW_SRCE_REF1_INIT ( IMOD,  &
         RREF1, REF1_NRPAR, IREF1, REF1_NIPAR, SIG(0:NK+1) ) )
#endif
#ifdef W3_IC4
    CALL SRCE_CHECK ( 'WW_SRCE_IC4_INIT', WW_SRCE_IC4_INIT ( IMOD, IC4PARS(1), &
         IC4_KI(:), IC4_FC(:), IC4_CN(:), IC4_FMIN, IC4_KIBK, SIG(0), SIG(NK+1) ) )
#endif
#ifdef W3_TR1
#ifndef W3_PDLIB
    CALL SRCE_CHECK ( 'WW_SRCE_TR1_INIT (TR1 GRID)', WW_SRCE_TR1_INIT ( IMOD ) )
#endif
#endif
#ifdef W3_BT4
    CALL SRCE_CHECK ( 'WW_SRCE_BT4_INIT', WW_SRCE_BT4_INIT ( IMOD, SBTCX, &
         DELAB, FWTABLE(0:) ) )
#endif
#ifdef W3_IC1
    CALL SRCE_CHECK ( 'WW_SRCE_IC1_INIT', WW_SRCE_IC1_INIT ( IMOD ) )
#endif
#ifdef W3_IS1
    CALL SRCE_CHECK ( 'WW_SRCE_IS1_INIT', WW_SRCE_IS1_INIT ( IMOD, IS1C1, &
         IS1C2 ) )
#endif
    ! The counter of W3KOKKOS_SRCE_STEP's fallbacks, made here so the step
    ! pays one increment and the line at exit shows SRCE=0 when none fell back.
    KOKKOS_SRCE_SLOT = WW_KOKKOS_FALLBACK_SLOT ( 'SRCE'//C_NULL_CHAR )
    !
  END SUBROUTINE W3KOKKOS_SRCE_SETUP
  !/ ------------------------------------------------------------------- /
  !> Stop the model on a non-zero status of the shim.
  SUBROUTINE SRCE_CHECK ( WHAT, IERR )
    USE W3ODATMD, ONLY: NDSE
    USE W3SERVMD, ONLY: EXTCDE
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: WHAT
    INTEGER(C_INT), INTENT(IN)   :: IERR
    IF ( IERR /= 0_C_INT ) THEN
      WRITE (NDSE,'(A,I0)') '*** WAVEWATCH III ERROR IN W3KOKKOSMD : '// &
           'KOKKOS '//WHAT//' FAILED, CODE ', IERR
      CALL EXTCDE ( 1 )
    END IF
  END SUBROUTINE SRCE_CHECK
  !/ ------------------------------------------------------------------- /
  !> .TRUE. when W3SRCE(srce_direct, ...) runs on Kokkos for this call: the
  !> flag is on and the call takes no branch the kernel leaves to the Fortran:
  !> GQM (IQTPE <= 0, w3srcemd.F90:1259); Liu's ice dispersion (INFLAGS2(4)
  !> and IICEDISP, w3srcemd.F90:2124-2126; ICE > 0 is not needed for the test,
  !> without it the kernel skips the ice block as well); TAUWBUG = 0
  !> (SINTAILPAR(4) <= 0.5) with IT > 0, where W3SPR4 at :1119 reads the local
  !> LLWS before anything sets it (w3src4md.F90:302), which no translation can
  !> reproduce.
  LOGICAL FUNCTION W3KOKKOS_SRCE_ON ( IT )
    USE W3GDATMD, ONLY: IQTPE, IICEDISP, SINTAILPAR
    USE W3IDATMD, ONLY: INFLAGS2
    IMPLICIT NONE
    INTEGER, INTENT(IN)     :: IT
    W3KOKKOS_SRCE_ON = KOKKOS_SRCE .AND. IQTPE > 0 .AND.                 &
         .NOT. ( INFLAGS2(4) .AND. IICEDISP ) .AND.                      &
         ( IT == 0 .OR. SINTAILPAR(4) > 0.5 )
  END FUNCTION W3KOKKOS_SRCE_ON
  !/ ------------------------------------------------------------------- /
  !> W3KOKKOS_SRCE_ON for the step's batch, called once per step outside the
  !> loop over sea points (w3wavemd.F90): when WW_KOKKOS_SRCE is on and the
  !> step is left to the Fortran, SRCE_FALLBACK stops (WW_KOKKOS_STRICT=1) or
  !> counts the step. The per-point W3KOKKOS_SRCE_ON is unchanged.
  LOGICAL FUNCTION W3KOKKOS_SRCE_STEP ( IT )
    IMPLICIT NONE
    INTEGER, INTENT(IN)     :: IT
    W3KOKKOS_SRCE_STEP = W3KOKKOS_SRCE_ON ( IT )
    IF ( KOKKOS_SRCE .AND. .NOT. W3KOKKOS_SRCE_STEP ) CALL SRCE_FALLBACK
  END FUNCTION W3KOKKOS_SRCE_STEP
  !/ ------------------------------------------------------------------- /
  !> The fallback branch of W3KOKKOS_SRCE_STEP: name the branch of
  !> W3KOKKOS_SRCE_ON that sent the step to the Fortran, or count the step.
  SUBROUTINE SRCE_FALLBACK
    USE W3GDATMD, ONLY: IQTPE, IICEDISP
    USE W3IDATMD, ONLY: INFLAGS2
    IMPLICIT NONE
    IF ( .NOT. KOKKOS_STRICT ) THEN
      CALL WW_KOKKOS_FALLBACK_ADD ( KOKKOS_SRCE_SLOT )
    ELSE IF ( IQTPE <= 0 ) THEN
      CALL KOKKOS_FALLBACK ( 'SRCE', 'IQTPE <= 0 (GQM), WHICH THE KERNEL '// &
           'DOES NOT TRANSLATE' )
    ELSE IF ( INFLAGS2(4) .AND. IICEDISP ) THEN
      CALL KOKKOS_FALLBACK ( 'SRCE', 'LIU''S ICE DISPERSION (ICE INPUT '//  &
           'AND IICEDISP), WHICH THE KERNEL DOES NOT TRANSLATE' )
    ELSE
      CALL KOKKOS_FALLBACK ( 'SRCE', 'TAUWBUG = 0 (SINTAILPAR(4) <= 0.5) '// &
           'WITH IT > 0, WHICH NO TRANSLATION CAN REPRODUCE' )
    END IF
  END SUBROUTINE SRCE_FALLBACK
  !/ ------------------------------------------------------------------- /
#ifdef W3_REF1
  !> Inputs of W3SREF from w3ref1md.F90:271-293 and w3wavemd.F90:2454-2458.
  SUBROUTINE PACK_SRCE_REF1 ( ISEA, IX, IY, REF1, MASK )
    USE W3GDATMD, ONLY: NTH, GTYPE, UNGTYPE, CLGTYPE, RLGTYPE, SMCTYPE, &
         REFLC, REFLD, CLATS, MAPFS, HPFAC, HQFAC, TRNX, TRNY, SI, IOBP, IOBPD
    USE W3WDATMD, ONLY: BERG
    INTEGER, INTENT(IN)             :: ISEA, IX, IY
    TYPE(SRCE_REF1_POINT), INTENT(OUT) :: REF1
    INTEGER(C_INT8_T), INTENT(OUT) :: MASK(NTH)
    !
    REF1%REFLC = REFLC(:,ISEA)
    REF1%REFLD = REFLD(:,ISEA)
    REF1%BERG = BERG(ISEA)
    REF1%REFLC(4) = REF1%BERG * REF1%REFLC(4)
    REF1%TRNX = TRNX(IY,IX)
    REF1%TRNY = TRNY(IY,IX)
    REF1%CLATS = 0.
    REF1%HPFAC = 0.
    REF1%HQFAC = 0.
    REF1%SI = 0.D0
    REF1%IOBP = 1
    REF1%RESERVED = 0
    MASK = 1_C_INT8_T
    IF ( GTYPE .EQ. RLGTYPE .OR. GTYPE .EQ. SMCTYPE ) THEN
      REF1%CLATS = CLATS(MAPFS(IY,IX))
    ELSE IF ( GTYPE .EQ. CLGTYPE ) THEN
      REF1%HPFAC = HPFAC(IY,IX)
      REF1%HQFAC = HQFAC(IY,IX)
    ELSE IF ( GTYPE .EQ. UNGTYPE ) THEN
      REF1%SI = SI(IX)
      IF ( REF1%REFLC(1) .GT. 0. .OR. REF1%REFLC(2) .GT. 0. .OR. &
           (REF1%REFLC(4) .GT. 0. .AND. REF1%BERG .GT. 0.) ) THEN
        REF1%IOBP = IOBP(IX)
        MASK = IOBPD(:,IX)
      END IF
    END IF
  END SUBROUTINE PACK_SRCE_REF1
#endif
  !> W3SRCE(srce_direct, ...) on Kokkos for one point: the argument list of
  !> W3SRCE as the lab switch reads it (w3srcemd.F90:190-2412). VSIO, VDIO
  !> are zeroed as W3SRCE zeroes them (:879-880); the arguments W3SRCE does not
  !> read under that switch are not passed.
  SUBROUTINE W3KOKKOS_SRCE ( IT, ISEA, IX, IY, SPEC, VSIO, VDIO,        &
       SHAVEIO, WN1, CG1,                                               &
       D_INP, U10ABS, U10DIR, AS, USTAR, USTDIR, ICE, DTDYN, FCUT, DTG, &
       TAUWX, TAUWY, TAUOX, TAUOY, TAUWIX, TAUWIY, TAUWNX, TAUWNY,      &
       PHIAW, CHARN, TWS, PHIOC, WHITECAP, PHIBBL, TAUBBL, TAUICE,      &
       PHICE, TAUOCX, TAUOCY, WNMEAN, DAIR, COEF, FPI )
    USE W3GDATMD, ONLY: NK, NTH, NSPEC, IGRID
    USE W3IDATMD, ONLY: INFLAGS2
    USE W3ODATMD, ONLY: FLOGRD
    IMPLICIT NONE
    INTEGER, INTENT(IN)     :: IT, ISEA, IX, IY
    REAL, INTENT(INOUT)     :: SPEC(NSPEC)
    REAL, INTENT(OUT)       :: VSIO(NSPEC), VDIO(NSPEC)
    LOGICAL, INTENT(OUT)    :: SHAVEIO
    REAL, INTENT(IN)        :: WN1(NK), CG1(NK), D_INP, U10ABS, U10DIR, &
                               AS, ICE, DTG, DAIR, COEF
    REAL, INTENT(INOUT)     :: USTAR, USTDIR, TAUWX, TAUWY, TAUOX,      &
                               TAUOY, TAUWIX, TAUWIY, TAUWNX, TAUWNY,   &
                               PHIAW, CHARN, TWS, PHIOC, WHITECAP(4),   &
                               PHIBBL, TAUBBL(2), TAUICE(2), PHICE,     &
                               TAUOCX, TAUOCY, WNMEAN, FPI
    REAL, INTENT(OUT)       :: DTDYN, FCUT
    INTEGER(C_INT)          :: SH, IERR
#ifdef W3_REF1
    TYPE(SRCE_REF1_POINT)    :: REF1
    INTEGER(C_INT8_T)      :: IOBPD_C(NTH)
#endif
    VSIO = 0.
    VDIO = 0.
    SH = 0
#ifdef W3_REF1
    CALL PACK_SRCE_REF1 ( ISEA, IX, IY, REF1, IOBPD_C )
#endif
    !$OMP CRITICAL (WW_KOKKOS_SRCE)
#ifdef W3_REF1
    CALL WW_SRCE_REF1 ( IGRID, IT, MERGE(1_C_INT, 0_C_INT, INFLAGS2(4)),&
         MERGE(1_C_INT, 0_C_INT, FLOGRD(5,7)),                          &
         MERGE(1_C_INT, 0_C_INT, FLOGRD(5,8)),                          &
         SPEC, WN1, CG1, D_INP, U10ABS, U10DIR, AS, ICE, DTG, DAIR,     &
         COEF, USTAR, USTDIR, TAUWX, TAUWY, DTDYN, FCUT, TAUOX, TAUOY,  &
         TAUWIX, TAUWIY, TAUWNX, TAUWNY, PHIAW, CHARN, TWS, PHIOC,      &
         WHITECAP, PHIBBL, TAUBBL, TAUICE, PHICE, TAUOCX, TAUOCY,       &
         WNMEAN, FPI, SH, REF1%REFLC, REF1%REFLD, REF1%CLATS,           &
         REF1%HPFAC, REF1%HQFAC, REF1%SI, REF1%IOBP, IOBPD_C,          &
         REF1%TRNX, REF1%TRNY, REF1%BERG )
#else
    CALL WW_SRCE ( IGRID, IT, MERGE(1_C_INT, 0_C_INT, INFLAGS2(4)),     &
         MERGE(1_C_INT, 0_C_INT, FLOGRD(5,7)),                          &
         MERGE(1_C_INT, 0_C_INT, FLOGRD(5,8)),                          &
         SPEC, WN1, CG1, D_INP, U10ABS, U10DIR, AS, ICE, DTG, DAIR,     &
         COEF, USTAR, USTDIR, TAUWX, TAUWY, DTDYN, FCUT, TAUOX, TAUOY,  &
         TAUWIX, TAUWIY, TAUWNX, TAUWNY, PHIAW, CHARN, TWS, PHIOC,      &
         WHITECAP, PHIBBL, TAUBBL, TAUICE, PHICE, TAUOCX, TAUOCY,       &
         WNMEAN, FPI, SH )
#endif
    IERR = WW_SRCE_LAST_ERROR()
    !$OMP END CRITICAL (WW_KOKKOS_SRCE)
    CALL SRCE_CHECK ( 'W3SRCE', IERR )
    SHAVEIO = ( SH /= 0_C_INT )
  END SUBROUTINE W3KOKKOS_SRCE
  !/ ------------------------------------------------------------------- /
  !> W3WAVE's source-term loop (w3wavemd.F90, section 3.7) for the whole
  !> grid in one call of the shim, for builds without PDLIB: every sea point
  !> with MAPSTA(IY,IX) == 1 and FLAGST(ISEA) is packed with the arguments
  !> W3KOKKOS_SRCE takes for it, the shim runs them all, and the results are
  !> unpacked to the same arrays; every other point gets the loop's UNDEF.
  !> The spectrum is not packed: the shim reads and writes VA(:,JSEA) of the
  !> listed points in its resident device copy (ww3-gpu WFIP-0005 unit 2),
  !> and W3WAVE's sync calls (W3KOKKOS_RESIDENTMD) bring it back to the host
  !> before the next host statement that touches VA.
  !> Call only when W3KOKKOS_SRCE_ON(IT): that test reads no point, so it
  !> holds for every point of the step. The points are independent (each
  !> reads and writes only its own JSEA, ISEA), as the loop's
  !> !$OMP DO SCHEDULE(DYNAMIC,1) already assumes. What the per-point call
  !> also writes, VSIO, VDIO and SHAVEIO into W3WAVE's VSioDummy,
  !> VDioDummy and SHAVETOTioDummy, is read only under PDLIB, where this
  !> routine is not called. The pack buffers are kept between calls (SAVE)
  !> and grown when NSEAL grows. TAUWX, TAUWY are W3WAVE's own (NSEAL)
  !> arrays, not module data, so they come as arguments.
  SUBROUTINE W3KOKKOS_SRCE_BATCH ( IT, DTG, TAUWX, TAUWY )
    USE CONSTANTS, ONLY: UNDEF
    USE W3GDATMD, ONLY: NK, NTH, NSEAL, IGRID, MAPSF, MAPSTA, FLAGST
    USE W3WDATMD, ONLY: VA, UST, USTDIR, ICE, RHOAIR, ASF, FPIS
    USE W3ADATMD, ONLY: WN, CG, DW, U10, U10D, AS, DTDYN, FCUT,        &
         TAUOX, TAUOY, TAUWIX, TAUWIY, TAUWNX, TAUWNY, PHIAW,    &
         CHARN, TWS, PHIOC, WHITECAP, PHIBBL, TAUBBL, TAUICE, PHICE,    &
         TAUOCX, TAUOCY, WNMEAN
    USE W3IDATMD, ONLY: INFLAGS2
#ifdef W3_BT4
    USE W3GDATMD, ONLY: SED_D50, SED_PSIC
    USE W3ADATMD, ONLY: BEDFORMS
#endif
#ifdef W3_IC4
    USE W3IDATMD, ONLY: ICEP1, ICEP2, ICEP3, ICEP4, ICEP5, MUDD, MUDT
    USE W3SERVMD, ONLY: EXTCDE
    USE W3ODATMD, ONLY: NDSE
#elif defined(W3_IC1)
    USE W3IDATMD, ONLY: ICEP1
    USE W3SERVMD, ONLY: EXTCDE
    USE W3ODATMD, ONLY: NDSE
#endif
    USE W3ODATMD, ONLY: FLOGRD
    USE W3PARALL, ONLY: INIT_GET_ISEA
    IMPLICIT NONE
    INTEGER, INTENT(IN)     :: IT
    REAL, INTENT(IN)        :: DTG
    REAL, INTENT(INOUT)     :: TAUWX(NSEAL), TAUWY(NSEAL)
    REAL(C_FLOAT), ALLOCATABLE, SAVE  :: BWN1(:,:),                    &
         BCG1(:,:), BPIN(:,:), BPSC(:,:), BWC(:,:), BTB(:,:), BTI(:,:)
    INTEGER(C_INT), ALLOCATABLE, SAVE :: BSH(:), BJSEA(:)
#ifdef W3_REF1
    TYPE(SRCE_REF1_POINT), ALLOCATABLE, SAVE, TARGET :: BREF1(:)
    INTEGER(C_INT8_T), ALLOCATABLE, SAVE, TARGET :: BIOBPD(:,:)
#endif
#ifdef W3_IC4
    REAL(C_FLOAT), ALLOCATABLE, SAVE, TARGET :: BIC4(:,:)
    INTEGER(C_INT) :: J
#endif
#ifdef W3_BT4
    REAL(C_FLOAT), ALLOCATABLE, SAVE, TARGET :: BBT4(:,:), BBEDF(:,:)
#endif
#ifdef W3_IC1
    REAL(C_FLOAT), ALLOCATABLE, SAVE, TARGET :: BIC1(:)
#endif
#if defined(W3_IC4) || defined(W3_BT4) || defined(W3_IC1)
    INTEGER(C_INT) :: ICE_FLAGS, IC1_INFLAG
    TYPE(C_PTR) :: REF1_PTR, IOBPD_PTR, IC4_PTR, BT4_PTR, BEDF_PTR, IC1_PTR
#endif
    INTEGER                 :: JSEA, ISEA, IX, IY, IP, NPTS
    INTEGER(C_INT)          :: IERR
    !
    IF ( ALLOCATED(BJSEA) ) THEN
      IF ( SIZE(BJSEA) < NSEAL .OR. SIZE(BWN1,1) /= NK ) THEN
        DEALLOCATE ( BWN1, BCG1, BPIN, BPSC, BWC, BTB, BTI, BSH, BJSEA )
      END IF
    END IF
    IF ( .NOT. ALLOCATED(BJSEA) ) THEN
      ALLOCATE ( BWN1(NK,NSEAL), BCG1(NK,NSEAL),                        &
           BPIN(SRCEB_NPIN,NSEAL), BPSC(SRCEB_NPSC,NSEAL),              &
           BWC(4,NSEAL), BTB(2,NSEAL), BTI(2,NSEAL), BSH(NSEAL),        &
           BJSEA(NSEAL) )
    END IF
    !
#ifdef W3_REF1
    IF ( ALLOCATED(BREF1) ) THEN
      IF ( SIZE(BREF1) < NSEAL .OR. SIZE(BIOBPD,1) /= NTH ) THEN
        DEALLOCATE ( BREF1, BIOBPD )
      END IF
    END IF
    IF ( .NOT. ALLOCATED(BREF1) ) ALLOCATE ( BREF1(NSEAL), BIOBPD(NTH,NSEAL) )
#endif
#ifdef W3_IC4
    IF ( ALLOCATED(BIC4) ) THEN
      IF ( SIZE(BIC4,2) < NSEAL ) DEALLOCATE ( BIC4 )
    END IF
    IF ( .NOT. ALLOCATED(BIC4) ) ALLOCATE ( BIC4(7,MAX(1,NSEAL)) )
    ICE_FLAGS = 0
    DO J = 0, 4
      IF ( INFLAGS2(J-7) ) ICE_FLAGS = IBSET(ICE_FLAGS,J)
    END DO
#endif
#ifdef W3_BT4
    IF ( ALLOCATED(BBT4) ) THEN
      IF ( SIZE(BBT4,2) < NSEAL ) DEALLOCATE ( BBT4, BBEDF )
    END IF
    IF ( .NOT. ALLOCATED(BBT4) ) ALLOCATE ( BBT4(2,MAX(1,NSEAL)), BBEDF(3,MAX(1,NSEAL)) )
#endif
#ifdef W3_IC1
    IF ( ALLOCATED(BIC1) ) THEN
      IF ( SIZE(BIC1) < NSEAL ) DEALLOCATE ( BIC1 )
    END IF
    IF ( .NOT. ALLOCATED(BIC1) ) ALLOCATE ( BIC1(MAX(1,NSEAL)) )
#endif
    NPTS = 0
    DO JSEA = 1, NSEAL
      CALL INIT_GET_ISEA ( ISEA, JSEA )
      IX = MAPSF(ISEA,1)
      IY = MAPSF(ISEA,2)
      IF ( MAPSTA(IY,IX) .EQ. 1 .AND. FLAGST(ISEA) ) THEN
        NPTS = NPTS + 1
        IP = NPTS
        BJSEA(IP) = JSEA
        BWN1(:,IP) = WN(1:NK,ISEA)
        BCG1(:,IP) = CG(1:NK,ISEA)
        BPIN(SRCEB_I_D_INP+1,IP)  = DW(ISEA)
        BPIN(SRCEB_I_U10ABS+1,IP) = U10(ISEA)
        BPIN(SRCEB_I_U10DIR+1,IP) = U10D(ISEA)
        BPIN(SRCEB_I_AS+1,IP)     = AS(ISEA)
        BPIN(SRCEB_I_ICE+1,IP)    = ICE(ISEA)
        BPIN(SRCEB_I_DAIR+1,IP)   = RHOAIR(ISEA)
        BPIN(SRCEB_I_COEF+1,IP)   = ASF(ISEA)
        BPSC(SRCEB_S_USTAR+1,IP)  = UST(ISEA)
        BPSC(SRCEB_S_USTDIR+1,IP) = USTDIR(ISEA)
        BPSC(SRCEB_S_TAUWX+1,IP)  = TAUWX(JSEA)
        BPSC(SRCEB_S_TAUWY+1,IP)  = TAUWY(JSEA)
        BPSC(SRCEB_S_DTDYN+1,IP)  = DTDYN(JSEA)
        BPSC(SRCEB_S_FCUT+1,IP)   = FCUT(JSEA)
        BPSC(SRCEB_S_TAUOX+1,IP)  = TAUOX(JSEA)
        BPSC(SRCEB_S_TAUOY+1,IP)  = TAUOY(JSEA)
        BPSC(SRCEB_S_TAUWIX+1,IP) = TAUWIX(JSEA)
        BPSC(SRCEB_S_TAUWIY+1,IP) = TAUWIY(JSEA)
        BPSC(SRCEB_S_TAUWNX+1,IP) = TAUWNX(JSEA)
        BPSC(SRCEB_S_TAUWNY+1,IP) = TAUWNY(JSEA)
        BPSC(SRCEB_S_PHIAW+1,IP)  = PHIAW(JSEA)
        BPSC(SRCEB_S_CHARN+1,IP)  = CHARN(JSEA)
        BPSC(SRCEB_S_TWS+1,IP)    = TWS(JSEA)
        BPSC(SRCEB_S_PHIOC+1,IP)  = PHIOC(JSEA)
        BPSC(SRCEB_S_PHIBBL+1,IP) = PHIBBL(JSEA)
        BPSC(SRCEB_S_PHICE+1,IP)  = PHICE(JSEA)
        BPSC(SRCEB_S_TAUOCX+1,IP) = TAUOCX(JSEA)
        BPSC(SRCEB_S_TAUOCY+1,IP) = TAUOCY(JSEA)
        BPSC(SRCEB_S_WNMEAN+1,IP) = WNMEAN(JSEA)
        BPSC(SRCEB_S_FPI+1,IP)    = FPIS(ISEA)
        BWC(:,IP) = WHITECAP(JSEA,1:4)
        BTB(:,IP) = TAUBBL(JSEA,1:2)
        BTI(:,IP) = TAUICE(JSEA,1:2)
#ifdef W3_REF1
        CALL PACK_SRCE_REF1 ( ISEA, IX, IY, BREF1(IP), BIOBPD(:,IP) )
#endif
#ifdef W3_IC4
        BIC4(:,IP) = 0.
        IF ( ICE(ISEA) .GT. 0. ) THEN
          IF ( INFLAGS2(-7) ) BIC4(1,IP) = ICEP1(IX,IY)
          IF ( INFLAGS2(-6) ) BIC4(2,IP) = ICEP2(IX,IY)
          IF ( INFLAGS2(-5) ) BIC4(3,IP) = ICEP3(IX,IY)
          IF ( INFLAGS2(-4) ) BIC4(4,IP) = ICEP4(IX,IY)
          IF ( INFLAGS2(-3) ) BIC4(5,IP) = ICEP5(IX,IY)
          IF ( INFLAGS2(-2) ) BIC4(6,IP) = MUDD(IX,IY)
          IF ( INFLAGS2(-1) ) BIC4(7,IP) = MUDT(IX,IY)
        END IF
#endif
#ifdef W3_BT4
        BBT4(1,IP) = SED_D50(ISEA)
        BBT4(2,IP) = SED_PSIC(ISEA)
        BBEDF(:,IP) = BEDFORMS(JSEA,1:3)
#endif
#ifdef W3_IC1
        BIC1(IP) = 0.
        IF ( ICE(ISEA) .GT. 0. .AND. INFLAGS2(-7) ) BIC1(IP) = ICEP1(IX,IY)
#endif
        BSH(IP) = 0
      ELSE
        UST   (ISEA) = UNDEF
        USTDIR(ISEA) = UNDEF
        DTDYN (JSEA) = UNDEF
        FCUT  (JSEA) = UNDEF
      END IF
    END DO
    !
#if defined(W3_IC4) || defined(W3_BT4) || defined(W3_IC1)
    REF1_PTR = C_NULL_PTR
    IOBPD_PTR = C_NULL_PTR
    IC4_PTR = C_NULL_PTR
    BT4_PTR = C_NULL_PTR
    BEDF_PTR = C_NULL_PTR
    IC1_PTR = C_NULL_PTR
#ifndef W3_IC4
    ICE_FLAGS = 0
#endif
    IC1_INFLAG = MERGE(1_C_INT, 0_C_INT, INFLAGS2(-7))
    IF ( NPTS .GT. 0 ) THEN
#ifdef W3_REF1
      REF1_PTR = C_LOC(BREF1(1))
      IOBPD_PTR = C_LOC(BIOBPD(1,1))
#endif
#ifdef W3_IC4
      IC4_PTR = C_LOC(BIC4(1,1))
#endif
#ifdef W3_BT4
      BT4_PTR = C_LOC(BBT4(1,1))
      BEDF_PTR = C_LOC(BBEDF(1,1))
#endif
#ifdef W3_IC1
      IC1_PTR = C_LOC(BIC1(1))
#endif
    END IF
    CALL WW_SRCE_BATCH_EXT_VA ( IGRID, IT,                               &
         MERGE(1_C_INT, 0_C_INT, INFLAGS2(4)),                           &
         MERGE(1_C_INT, 0_C_INT, FLOGRD(5,7)),                           &
         MERGE(1_C_INT, 0_C_INT, FLOGRD(5,8)), DTG, VA, SIZE(VA,1),      &
         UBOUND(VA,2), NPTS, BJSEA, BWN1, BCG1, BPIN, BPSC, BWC, BTB,    &
         BTI, BSH, REF1_PTR, IOBPD_PTR, IC4_PTR, ICE_FLAGS, BT4_PTR,     &
         BEDF_PTR, IC1_PTR, IC1_INFLAG )
#elif defined(W3_REF1)
    CALL WW_SRCE_BATCH_REF1_VA ( IGRID, IT,                                   &
         MERGE(1_C_INT, 0_C_INT, INFLAGS2(4)),                          &
         MERGE(1_C_INT, 0_C_INT, FLOGRD(5,7)),                          &
         MERGE(1_C_INT, 0_C_INT, FLOGRD(5,8)), DTG, VA, SIZE(VA,1),     &
         UBOUND(VA,2), NPTS, BJSEA, BWN1, BCG1, BPIN, BPSC, BWC, BTB,   &
         BTI, BSH, BREF1, BIOBPD )
#else
    CALL WW_SRCE_BATCH_VA ( IGRID, IT,                                   &
         MERGE(1_C_INT, 0_C_INT, INFLAGS2(4)),                          &
         MERGE(1_C_INT, 0_C_INT, FLOGRD(5,7)),                          &
         MERGE(1_C_INT, 0_C_INT, FLOGRD(5,8)), DTG, VA, SIZE(VA,1),     &
         UBOUND(VA,2), NPTS, BJSEA, BWN1, BCG1, BPIN, BPSC, BWC, BTB,   &
         BTI, BSH )
#endif
    IERR = WW_SRCE_LAST_ERROR()
#ifdef W3_IC4
    IF ( IERR .EQ. 201 ) THEN
      WRITE (NDSE,'(A)') 'W3SIC4: ICE PARAMETERS REQUIRED BUT NOT SELECTED'
      CALL EXTCDE ( 201 )
    END IF
#endif
#ifdef W3_IC1
    IF ( IERR .EQ. 2 ) THEN
      WRITE (NDSE,'(A)') 'W3SIC1: ICE PARAMETER 1 REQUIRED BUT NOT SELECTED'
      CALL EXTCDE ( 2 )
    END IF
#endif
    CALL SRCE_CHECK ( 'W3SRCE (batched)', IERR )
    !
    DO IP = 1, NPTS
      JSEA = BJSEA(IP)
      CALL INIT_GET_ISEA ( ISEA, JSEA )
      UST(ISEA)      = BPSC(SRCEB_S_USTAR+1,IP)
      USTDIR(ISEA)   = BPSC(SRCEB_S_USTDIR+1,IP)
      TAUWX(JSEA)    = BPSC(SRCEB_S_TAUWX+1,IP)
      TAUWY(JSEA)    = BPSC(SRCEB_S_TAUWY+1,IP)
      DTDYN(JSEA)    = BPSC(SRCEB_S_DTDYN+1,IP)
      FCUT(JSEA)     = BPSC(SRCEB_S_FCUT+1,IP)
      TAUOX(JSEA)    = BPSC(SRCEB_S_TAUOX+1,IP)
      TAUOY(JSEA)    = BPSC(SRCEB_S_TAUOY+1,IP)
      TAUWIX(JSEA)   = BPSC(SRCEB_S_TAUWIX+1,IP)
      TAUWIY(JSEA)   = BPSC(SRCEB_S_TAUWIY+1,IP)
      TAUWNX(JSEA)   = BPSC(SRCEB_S_TAUWNX+1,IP)
      TAUWNY(JSEA)   = BPSC(SRCEB_S_TAUWNY+1,IP)
      PHIAW(JSEA)    = BPSC(SRCEB_S_PHIAW+1,IP)
      CHARN(JSEA)    = BPSC(SRCEB_S_CHARN+1,IP)
      TWS(JSEA)      = BPSC(SRCEB_S_TWS+1,IP)
      PHIOC(JSEA)    = BPSC(SRCEB_S_PHIOC+1,IP)
      PHIBBL(JSEA)   = BPSC(SRCEB_S_PHIBBL+1,IP)
      PHICE(JSEA)    = BPSC(SRCEB_S_PHICE+1,IP)
      TAUOCX(JSEA)   = BPSC(SRCEB_S_TAUOCX+1,IP)
      TAUOCY(JSEA)   = BPSC(SRCEB_S_TAUOCY+1,IP)
      WNMEAN(JSEA)   = BPSC(SRCEB_S_WNMEAN+1,IP)
#ifdef W3_FLD2
      FPIS(ISEA)     = BPSC(SRCEB_S_FPI+1,IP)
#endif
      WHITECAP(JSEA,1:4) = BWC(:,IP)
      TAUBBL(JSEA,1:2)   = BTB(:,IP)
      TAUICE(JSEA,1:2)   = BTI(:,IP)
#ifdef W3_BT4
      BEDFORMS(JSEA,1:3) = BBEDF(:,IP)
#endif
    END DO
  END SUBROUTINE W3KOKKOS_SRCE_BATCH
#endif
#ifdef W3_ST1
  !/ ------------------------------------------------------------------- /
  !> @brief Read the ST1 run-time switches and, when one is on, give the
  !> shim grid IMOD's ST1 scalars and arrays.
  !>
  !> Call from W3INIT after W3IOGR and WW_KOKKOS_INIT, with W3SETG done for
  !> IMOD. The flags are read here, not in W3KOKKOS_SETUP, so the ST1 block
  !> stays under one switch.
  !>
  SUBROUTINE W3KOKKOS_ST1_SETUP ( IMOD )
    USE W3GDATMD, ONLY: NK, NTH, NSPEC, FTE, FTF, FTWN, SINC1, SDSC1,  &
         SIG, DDEN, SIG2, ECOS, ESIN
    IMPLICIT NONE
    INTEGER, INTENT(IN)     :: IMOD
    REAL(C_FLOAT)           :: RPAR(ST1_NRPAR)
    INTEGER(C_INT)          :: IPAR(ST1_NIPAR)
    !
    KOKKOS_SPR1 = ( WW_ST1_ENABLED(1_C_INT) == 1_C_INT )
    KOKKOS_SIN1 = ( WW_ST1_ENABLED(2_C_INT) == 1_C_INT )
    KOKKOS_SDS1 = ( WW_ST1_ENABLED(3_C_INT) == 1_C_INT )
    IF ( .NOT. ( KOKKOS_SPR1 .OR. KOKKOS_SIN1 .OR. KOKKOS_SDS1 ) ) RETURN
    !
    RPAR(ST1_R_FTE+1)   = FTE
    RPAR(ST1_R_FTF+1)   = FTF
    RPAR(ST1_R_FTWN+1)  = FTWN
    RPAR(ST1_R_SINC1+1) = SINC1
    RPAR(ST1_R_SDSC1+1) = SDSC1
    IPAR(ST1_I_NK+1)    = NK
    IPAR(ST1_I_NTH+1)   = NTH
    IPAR(ST1_I_NSPEC+1) = NSPEC
    !
    CALL ST1_CHECK ( 'WW_ST1_INIT',                                     &
         WW_ST1_INIT ( IMOD, RPAR, ST1_NRPAR, IPAR, ST1_NIPAR ) )
    ! Whole arrays with their LBOUND: SIG is SIG(0:MK+1) (w3gdatmd.F90:2066);
    ! the shim keeps elements 1..NK or 1..NSPEC.
    CALL ST1_SET_R1 ( IMOD, ST1_A_SIG, SIG, LBOUND(SIG) )
    CALL ST1_SET_R1 ( IMOD, ST1_A_DDEN, DDEN, LBOUND(DDEN) )
    CALL ST1_SET_R1 ( IMOD, ST1_A_SIG2, SIG2, LBOUND(SIG2) )
    CALL ST1_SET_R1 ( IMOD, ST1_A_ECOS, ECOS, LBOUND(ECOS) )
    CALL ST1_SET_R1 ( IMOD, ST1_A_ESIN, ESIN, LBOUND(ESIN) )
    CALL ST1_CHECK ( 'WW_ST1_COMMIT', WW_ST1_COMMIT ( IMOD ) )
    !
  END SUBROUTINE W3KOKKOS_ST1_SETUP
  !/ ------------------------------------------------------------------- /
  !> Stop the model on a non-zero status of the shim.
  SUBROUTINE ST1_CHECK ( WHAT, IERR )
    USE W3ODATMD, ONLY: NDSE
    USE W3SERVMD, ONLY: EXTCDE
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: WHAT
    INTEGER(C_INT), INTENT(IN)   :: IERR
    IF ( IERR /= 0_C_INT ) THEN
      WRITE (NDSE,'(A,I0)') '*** WAVEWATCH III ERROR IN W3KOKKOSMD : '// &
           'KOKKOS '//WHAT//' FAILED, CODE ', IERR
      CALL EXTCDE ( 1 )
    END IF
  END SUBROUTINE ST1_CHECK
  !/ ------------------------------------------------------------------- /
  !> Register one array. X is assumed-shape, so its own bounds are 1-based:
  !> the actual's LBOUND travels in LB, its SHAPE in SHAPE(X).
  SUBROUTINE ST1_SET_R1 ( IMOD, ID, X, LB )
    INTEGER, INTENT(IN)     :: IMOD, ID, LB(1)
    REAL, INTENT(IN)        :: X(:)
    CALL ST1_CHECK ( 'WW_ST1_SET_REAL', WW_ST1_SET_REAL ( IMOD, ID, X, &
         1, INT(LB,C_INT), INT(SHAPE(X),C_INT) ) )
  END SUBROUTINE ST1_SET_R1
  !/ ------------------------------------------------------------------- /
  !> W3SPR1 on Kokkos for one point, the argument list of W3SPR1
  !> (w3src1md.F90:87). Serialised: the shim's contexts are unlocked and
  !> W3SRCE runs inside !$OMP PARALLEL under W3_OMPG / W3_OMP0.
  SUBROUTINE W3KOKKOS_SPR1 ( A, CG, WN, EMEAN, FMEAN, WNMEAN, AMAX )
    USE W3GDATMD, ONLY: NK, NTH, IGRID
    IMPLICIT NONE
    REAL, INTENT(IN)        :: A(NTH,NK), CG(NK), WN(NK)
    REAL, INTENT(OUT)       :: EMEAN, FMEAN, WNMEAN, AMAX
    REAL(C_FLOAT)           :: EM(1), FM(1), WM(1), AM(1)
    INTEGER(C_INT)          :: IERR
    !$OMP CRITICAL (WW_KOKKOS_ST1)
    CALL WW_SPR1 ( IGRID, 1, A, CG, WN, EM, FM, WM, AM )
    IERR = WW_ST1_LAST_ERROR()
    !$OMP END CRITICAL (WW_KOKKOS_ST1)
    CALL ST1_CHECK ( 'W3SPR1', IERR )
    EMEAN = EM(1)
    FMEAN = FM(1)
    WNMEAN = WM(1)
    AMAX = AM(1)
  END SUBROUTINE W3KOKKOS_SPR1
  !/ ------------------------------------------------------------------- /
  !> W3SIN1 on Kokkos for one point, the argument list of W3SIN1
  !> (w3src1md.F90:255).
  SUBROUTINE W3KOKKOS_SIN1 ( A, K, USTAR, USDIR, S, D )
    USE W3GDATMD, ONLY: NSPEC, IGRID
    IMPLICIT NONE
    REAL, INTENT(IN)        :: A(NSPEC), K(NSPEC), USTAR, USDIR
    REAL, INTENT(OUT)       :: S(NSPEC), D(NSPEC)
    REAL(C_FLOAT)           :: US(1), UD(1)
    INTEGER(C_INT)          :: IERR
    US(1) = USTAR
    UD(1) = USDIR
    !$OMP CRITICAL (WW_KOKKOS_ST1)
    CALL WW_SIN1 ( IGRID, 1, A, K, US, UD, S, D )
    IERR = WW_ST1_LAST_ERROR()
    !$OMP END CRITICAL (WW_KOKKOS_ST1)
    CALL ST1_CHECK ( 'W3SIN1', IERR )
  END SUBROUTINE W3KOKKOS_SIN1
  !/ ------------------------------------------------------------------- /
  !> W3SDS1 on Kokkos for one point, the argument list of W3SDS1
  !> (w3src1md.F90:432).
  SUBROUTINE W3KOKKOS_SDS1 ( A, K, EMEAN, FMEAN, WNMEAN, S, D )
    USE W3GDATMD, ONLY: NSPEC, IGRID
    IMPLICIT NONE
    REAL, INTENT(IN)        :: A(NSPEC), K(NSPEC), EMEAN, FMEAN, WNMEAN
    REAL, INTENT(OUT)       :: S(NSPEC), D(NSPEC)
    REAL(C_FLOAT)           :: EM(1), FM(1), WM(1)
    INTEGER(C_INT)          :: IERR
    EM(1) = EMEAN
    FM(1) = FMEAN
    WM(1) = WNMEAN
    !$OMP CRITICAL (WW_KOKKOS_ST1)
    CALL WW_SDS1 ( IGRID, 1, A, K, EM, FM, WM, S, D )
    IERR = WW_ST1_LAST_ERROR()
    !$OMP END CRITICAL (WW_KOKKOS_ST1)
    CALL ST1_CHECK ( 'W3SDS1', IERR )
  END SUBROUTINE W3KOKKOS_SDS1
#endif
#ifdef W3_ST2
  !/ ------------------------------------------------------------------- /
  !> Read WW_KOKKOS_SPR2/SIN2/SDS2 and, when any is set, configure grid
  !> IMOD of the ST2 shim from W3GDATMD (after W3IOGR). BETATB, DSIGA and
  !> DDRAG are PRIVATE to W3SRC2MD: the shim builds them itself with its
  !> INPTAB at the first commit of the process.
  SUBROUTINE W3KOKKOS_ST2_SETUP ( IMOD )
    USE W3GDATMD, ONLY: NK, NTH, NSPEC, DTH, XFR, FTE, FTF, FTWN, FTTR, &
         FPIMIN, ZWIND, FSWELL, FACTI1, FACTI2, XF1, XF2, XFH, SDSALN,  &
         CDSA0, CDSA1, CDSA2, CDSB0, CDSB1, CDSB2, CDSB3,               &
         SIG, SIG2, DDEN, ECOS, ESIN
    IMPLICIT NONE
    INTEGER, INTENT(IN)     :: IMOD
    REAL(C_FLOAT)           :: RPAR(ST2_NRPAR)
    INTEGER(C_INT)          :: IPAR(ST2_NIPAR)
    KOKKOS_SPR2 = ( WW_ST2_ENABLED(1_C_INT) == 1_C_INT )
    KOKKOS_SIN2 = ( WW_ST2_ENABLED(2_C_INT) == 1_C_INT )
    KOKKOS_SDS2 = ( WW_ST2_ENABLED(3_C_INT) == 1_C_INT )
    IF ( .NOT. ( KOKKOS_SPR2 .OR. KOKKOS_SIN2 .OR. KOKKOS_SDS2 ) ) RETURN
    RPAR = 0.
    IPAR = 0
    RPAR(ST2_R_DTH+1)    = DTH
    RPAR(ST2_R_XFR+1)    = XFR
    RPAR(ST2_R_FTE+1)    = FTE
    RPAR(ST2_R_FTF+1)    = FTF
    RPAR(ST2_R_FTWN+1)   = FTWN
    RPAR(ST2_R_FTTR+1)   = FTTR
    RPAR(ST2_R_FPIMIN+1) = FPIMIN
    RPAR(ST2_R_ZWIND+1)  = ZWIND
    RPAR(ST2_R_FSWELL+1) = FSWELL
    RPAR(ST2_R_FACTI1+1) = FACTI1
    RPAR(ST2_R_FACTI2+1) = FACTI2
    RPAR(ST2_R_XF1+1)    = XF1
    RPAR(ST2_R_XF2+1)    = XF2
    RPAR(ST2_R_XFH+1)    = XFH
    RPAR(ST2_R_SDSALN+1) = SDSALN
    RPAR(ST2_R_CDSA0+1)  = CDSA0
    RPAR(ST2_R_CDSA1+1)  = CDSA1
    RPAR(ST2_R_CDSA2+1)  = CDSA2
    RPAR(ST2_R_CDSB0+1)  = CDSB0
    RPAR(ST2_R_CDSB1+1)  = CDSB1
    RPAR(ST2_R_CDSB2+1)  = CDSB2
    RPAR(ST2_R_CDSB3+1)  = CDSB3
    IPAR(ST2_I_NK+1)     = NK
    IPAR(ST2_I_NTH+1)    = NTH
    IPAR(ST2_I_NSPEC+1)  = NSPEC
    CALL ST2_CHECK ( 'WW_ST2_INIT',                                     &
         WW_ST2_INIT ( IMOD, RPAR, ST2_NRPAR, IPAR, ST2_NIPAR ) )
    ! The whole arrays with their LBOUND: SIG is (0:MK+1) and the shim
    ! takes SIG(1:NK+1) from it (W3SDS2 reads SIG(NK+1)).
    CALL ST2_SET_R1 ( IMOD, ST2_A_SIG, SIG, LBOUND(SIG) )
    CALL ST2_SET_R1 ( IMOD, ST2_A_SIG2, SIG2, LBOUND(SIG2) )
    CALL ST2_SET_R1 ( IMOD, ST2_A_DDEN, DDEN, LBOUND(DDEN) )
    CALL ST2_SET_R1 ( IMOD, ST2_A_ECOS, ECOS, LBOUND(ECOS) )
    CALL ST2_SET_R1 ( IMOD, ST2_A_ESIN, ESIN, LBOUND(ESIN) )
    CALL ST2_CHECK ( 'WW_ST2_COMMIT', WW_ST2_COMMIT ( IMOD ) )
  END SUBROUTINE W3KOKKOS_ST2_SETUP
  !/ ------------------------------------------------------------------- /
  !> Stop the run with the shim's status code, as ST4_CHECK does.
  SUBROUTINE ST2_CHECK ( WHAT, IERR )
    USE W3ODATMD, ONLY: NDSE
    USE W3SERVMD, ONLY: EXTCDE
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: WHAT
    INTEGER(C_INT), INTENT(IN)   :: IERR
    IF ( IERR /= 0_C_INT ) THEN
      WRITE (NDSE,'(A,I0)') '*** WAVEWATCH III ERROR IN W3KOKKOSMD : '// &
           'KOKKOS '//WHAT//' FAILED, CODE ', IERR
      CALL EXTCDE ( 1 )
    END IF
  END SUBROUTINE ST2_CHECK
  !/ ------------------------------------------------------------------- /
  SUBROUTINE ST2_SET_R1 ( IMOD, ID, X, LB )
    INTEGER, INTENT(IN)     :: IMOD, ID, LB(1)
    REAL, INTENT(IN)        :: X(:)
    CALL ST2_CHECK ( 'WW_ST2_SET_REAL', WW_ST2_SET_REAL ( IMOD, ID, X, &
         1, INT(LB,C_INT), INT(SHAPE(X),C_INT) ) )
  END SUBROUTINE ST2_SET_R1
  !/ ------------------------------------------------------------------- /
  !> W3SPR2 (w3src2md.F90:125) on Kokkos, same dummy list. The shim's
  !> contexts are unlocked and W3SRCE may run inside an OpenMP parallel
  !> region (W3_OMPG): the call and its status read are serialised.
  SUBROUTINE W3KOKKOS_SPR2 ( A, CG, WN, DEPTH, FPI, U, USTAR, EMEAN,   &
       FMEAN, WNMEAN, AMAX, ALFA, FP )
    USE W3GDATMD, ONLY: NK, NTH, IGRID
    IMPLICIT NONE
    REAL, INTENT(IN)        :: A(NTH,NK), CG(NK), WN(NK), DEPTH, FPI,  &
                               U, USTAR
    REAL, INTENT(OUT)       :: EMEAN, FMEAN, WNMEAN, AMAX, ALFA(NK), FP
    REAL(C_FLOAT)           :: DP1(1), FPI1(1), U1(1), US1(1), EM1(1),  &
                               FM1(1), WM1(1), AM1(1), FP1(1)
    INTEGER(C_INT)          :: IERR
    DP1(1) = DEPTH
    FPI1(1) = FPI
    U1(1) = U
    US1(1) = USTAR
    !$OMP CRITICAL (WW_KOKKOS_ST2)
    CALL WW_SPR2 ( IGRID, 1, A, CG, WN, DP1, FPI1, U1, US1, EM1, FM1,  &
         WM1, AM1, ALFA, FP1 )
    IERR = WW_ST2_LAST_ERROR()
    !$OMP END CRITICAL (WW_KOKKOS_ST2)
    CALL ST2_CHECK ( 'W3SPR2', IERR )
    EMEAN = EM1(1)
    FMEAN = FM1(1)
    WNMEAN = WM1(1)
    AMAX = AM1(1)
    FP = FP1(1)
  END SUBROUTINE W3KOKKOS_SPR2
  !/ ------------------------------------------------------------------- /
  !> W3SIN2 (w3src2md.F90:308) on Kokkos, same dummy list.
  SUBROUTINE W3KOKKOS_SIN2 ( A, CG, K, U, UDIR, CD, Z0, FPI, S, D )
    USE W3GDATMD, ONLY: NK, NSPEC, IGRID
    IMPLICIT NONE
    REAL, INTENT(IN)        :: A(NSPEC), CG(NK), K(NSPEC), U, UDIR,    &
                               CD, Z0
    REAL, INTENT(OUT)       :: S(NSPEC), D(NSPEC), FPI
    REAL(C_FLOAT)           :: U1(1), UD1(1), CD1(1), Z01(1), FPI1(1)
    INTEGER(C_INT)          :: IERR
    U1(1) = U
    UD1(1) = UDIR
    CD1(1) = CD
    Z01(1) = Z0
    !$OMP CRITICAL (WW_KOKKOS_ST2)
    CALL WW_SIN2 ( IGRID, 1, A, CG, K, U1, UD1, CD1, Z01, FPI1, S, D )
    IERR = WW_ST2_LAST_ERROR()
    !$OMP END CRITICAL (WW_KOKKOS_ST2)
    CALL ST2_CHECK ( 'W3SIN2', IERR )
    FPI = FPI1(1)
  END SUBROUTINE W3KOKKOS_SIN2
  !/ ------------------------------------------------------------------- /
  !> W3SDS2 (w3src2md.F90:582) on Kokkos, same dummy list.
  SUBROUTINE W3KOKKOS_SDS2 ( A, CG, K, FPI, USTAR, ALFA, S, D )
    USE W3GDATMD, ONLY: NK, NTH, IGRID
    IMPLICIT NONE
    REAL, INTENT(IN)        :: A(NTH,NK), CG(NK), K(NK), FPI, USTAR,   &
                               ALFA(NK)
    REAL, INTENT(OUT)       :: S(NTH,NK), D(NTH,NK)
    REAL(C_FLOAT)           :: FPI1(1), US1(1)
    INTEGER(C_INT)          :: IERR
    FPI1(1) = FPI
    US1(1) = USTAR
    !$OMP CRITICAL (WW_KOKKOS_ST2)
    CALL WW_SDS2 ( IGRID, 1, A, CG, K, FPI1, US1, ALFA, S, D )
    IERR = WW_ST2_LAST_ERROR()
    !$OMP END CRITICAL (WW_KOKKOS_ST2)
    CALL ST2_CHECK ( 'W3SDS2', IERR )
  END SUBROUTINE W3KOKKOS_SDS2
#endif
#ifdef W3_ST3
  !/ ------------------------------------------------------------------- /
  !> Read WW_KOKKOS_SPR3/SIN3/SDS3 and, when any is set, configure grid
  !> IMOD of the ST3 shim from W3GDATMD (after W3IOGR). The first commit
  !> of the process builds TAUT, TAUHFT and their steps with the shim's
  !> INSIN3 from this grid, as W3IOGR's first read does for W3SRC3MD.
  SUBROUTINE W3KOKKOS_ST3_SETUP ( IMOD )
    USE W3GDATMD, ONLY: NK, NTH, NSPEC, DTH, ZZWND, AALPHA, BBETA,      &
         ZZ0MAX, ZZALP, SSINTHP, SSWELLF, SSDSC1, DDELTA1, DDELTA2,     &
         WWNMEANP, WWNMEANPTAIL, FTE, SSTXFTF, SSTXFTWN, SSTXFTFTAIL,   &
         SIG, SIG2, DDEN, DDEN2, ECOS, ESIN
    IMPLICIT NONE
    INTEGER, INTENT(IN)     :: IMOD
    REAL(C_FLOAT)           :: RPAR(ST3_NRPAR)
    INTEGER(C_INT)          :: IPAR(ST3_NIPAR)
    KOKKOS_SPR3 = ( WW_ST3_ENABLED(1_C_INT) == 1_C_INT )
    KOKKOS_SIN3 = ( WW_ST3_ENABLED(2_C_INT) == 1_C_INT )
    KOKKOS_SDS3 = ( WW_ST3_ENABLED(3_C_INT) == 1_C_INT )
    IF ( .NOT. ( KOKKOS_SPR3 .OR. KOKKOS_SIN3 .OR. KOKKOS_SDS3 ) ) RETURN
    RPAR = 0.
    IPAR = 0
    RPAR(ST3_R_DTH+1)          = DTH
    RPAR(ST3_R_ZZWND+1)        = ZZWND
    RPAR(ST3_R_AALPHA+1)       = AALPHA
    RPAR(ST3_R_BBETA+1)        = BBETA
    RPAR(ST3_R_ZZ0MAX+1)       = ZZ0MAX
    RPAR(ST3_R_ZZALP+1)        = ZZALP
    RPAR(ST3_R_SSINTHP+1)      = SSINTHP
    RPAR(ST3_R_SSWELLF1+1)     = SSWELLF(1)
    RPAR(ST3_R_SSDSC1+1)       = SSDSC1
    RPAR(ST3_R_DDELTA1+1)      = DDELTA1
    RPAR(ST3_R_DDELTA2+1)      = DDELTA2
    RPAR(ST3_R_WWNMEANP+1)     = WWNMEANP
    RPAR(ST3_R_WWNMEANPTAIL+1) = WWNMEANPTAIL
    RPAR(ST3_R_FTE+1)          = FTE
    RPAR(ST3_R_SSTXFTF+1)      = SSTXFTF
    RPAR(ST3_R_SSTXFTWN+1)     = SSTXFTWN
    RPAR(ST3_R_SSTXFTFTAIL+1)  = SSTXFTFTAIL
    IPAR(ST3_I_NK+1)           = NK
    IPAR(ST3_I_NTH+1)          = NTH
    IPAR(ST3_I_NSPEC+1)        = NSPEC
    ! The shim is one object for every switch file: W3SIN3's STAB3 blocks
    ! are chosen by this flag at run time.
#ifdef W3_STAB3
    IPAR(ST3_I_STAB3+1)        = 1
#endif
    CALL ST3_CHECK ( 'WW_ST3_INIT',                                     &
         WW_ST3_INIT ( IMOD, RPAR, ST3_NRPAR, IPAR, ST3_NIPAR ) )
    ! The whole arrays with their LBOUND: SIG is (0:MK+1) and the shim
    ! takes SIG(1:NK) from it.
    CALL ST3_SET_R1 ( IMOD, ST3_A_SIG, SIG, LBOUND(SIG) )
    CALL ST3_SET_R1 ( IMOD, ST3_A_SIG2, SIG2, LBOUND(SIG2) )
    CALL ST3_SET_R1 ( IMOD, ST3_A_DDEN, DDEN, LBOUND(DDEN) )
    CALL ST3_SET_R1 ( IMOD, ST3_A_DDEN2, DDEN2, LBOUND(DDEN2) )
    CALL ST3_SET_R1 ( IMOD, ST3_A_ECOS, ECOS, LBOUND(ECOS) )
    CALL ST3_SET_R1 ( IMOD, ST3_A_ESIN, ESIN, LBOUND(ESIN) )
    CALL ST3_CHECK ( 'WW_ST3_COMMIT', WW_ST3_COMMIT ( IMOD ) )
  END SUBROUTINE W3KOKKOS_ST3_SETUP
  !/ ------------------------------------------------------------------- /
  !> Stop the run with the shim's status code, as ST4_CHECK does.
  SUBROUTINE ST3_CHECK ( WHAT, IERR )
    USE W3ODATMD, ONLY: NDSE
    USE W3SERVMD, ONLY: EXTCDE
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: WHAT
    INTEGER(C_INT), INTENT(IN)   :: IERR
    IF ( IERR /= 0_C_INT ) THEN
      WRITE (NDSE,'(A,I0)') '*** WAVEWATCH III ERROR IN W3KOKKOSMD : '// &
           'KOKKOS '//WHAT//' FAILED, CODE ', IERR
      CALL EXTCDE ( 1 )
    END IF
  END SUBROUTINE ST3_CHECK
  !/ ------------------------------------------------------------------- /
  SUBROUTINE ST3_SET_R1 ( IMOD, ID, X, LB )
    INTEGER, INTENT(IN)     :: IMOD, ID, LB(1)
    REAL, INTENT(IN)        :: X(:)
    CALL ST3_CHECK ( 'WW_ST3_SET_REAL', WW_ST3_SET_REAL ( IMOD, ID, X, &
         1, INT(LB,C_INT), INT(SHAPE(X),C_INT) ) )
  END SUBROUTINE ST3_SET_R1
  !/ ------------------------------------------------------------------- /
  !> W3SPR3 (w3src3md.F90:134) on Kokkos, same dummy list. The shim's
  !> contexts are unlocked and W3SRCE may run inside an OpenMP parallel
  !> region (W3_OMPG): the call and its status read are serialised.
  SUBROUTINE W3KOKKOS_SPR3 ( A, CG, WN, EMEAN, FMEAN, FMEANS, WNMEAN,  &
       AMAX, U, UDIR, USTAR, USDIR, TAUWX, TAUWY, CD, Z0, CHARN, LLWS,  &
       FMEANWS )
    USE W3GDATMD, ONLY: NK, NTH, NSPEC, IGRID
    IMPLICIT NONE
    REAL, INTENT(IN)        :: A(NTH,NK), CG(NK), WN(NK), U, UDIR
    REAL, INTENT(IN)        :: TAUWX, TAUWY
    LOGICAL, INTENT(IN)     :: LLWS(NSPEC)
    REAL, INTENT(INOUT)     :: USTAR, USDIR
    REAL, INTENT(OUT)       :: EMEAN, FMEAN, FMEANS, WNMEAN, AMAX,      &
                               CD, Z0, CHARN, FMEANWS
    REAL(C_FLOAT)           :: U1(1), UD1(1), US1(1), USD1(1), TX1(1),  &
                               TY1(1), EM1(1), FM1(1), FMS1(1), WM1(1), &
                               AM1(1), CD1(1), Z01(1), CH1(1), FWS1(1)
    INTEGER(C_INT)          :: LW(NSPEC), IERR
    U1(1) = U
    UD1(1) = UDIR
    US1(1) = USTAR
    USD1(1) = USDIR
    TX1(1) = TAUWX
    TY1(1) = TAUWY
    LW = MERGE(1_C_INT, 0_C_INT, LLWS)
    !$OMP CRITICAL (WW_KOKKOS_ST3)
    CALL WW_SPR3 ( IGRID, 1, A, CG, WN, EM1, FM1, FMS1, WM1, AM1, U1,  &
         UD1, US1, USD1, TX1, TY1, CD1, Z01, CH1, LW, FWS1 )
    IERR = WW_ST3_LAST_ERROR()
    !$OMP END CRITICAL (WW_KOKKOS_ST3)
    CALL ST3_CHECK ( 'W3SPR3', IERR )
    USTAR = US1(1)
    USDIR = USD1(1)
    EMEAN = EM1(1)
    FMEAN = FM1(1)
    FMEANS = FMS1(1)
    WNMEAN = WM1(1)
    AMAX = AM1(1)
    CD = CD1(1)
    Z0 = Z01(1)
    CHARN = CH1(1)
    FMEANWS = FWS1(1)
  END SUBROUTINE W3KOKKOS_SPR3
  !/ ------------------------------------------------------------------- /
  !> W3SIN3 (w3src3md.F90:384) on Kokkos, same dummy list. CD, ICE, IX
  !> and IY are read by no statement of W3SIN3 and do not cross.
  SUBROUTINE W3KOKKOS_SIN3 ( A, CG, K, U, USTAR, DRAT, AS, USDIR, Z0,  &
       CD, TAUWX, TAUWY, TAUWNX, TAUWNY, ICE, S, D, LLWS, IX, IY )
    USE W3GDATMD, ONLY: NK, NSPEC, IGRID
    IMPLICIT NONE
    REAL, INTENT(IN)        :: A(NSPEC)
    REAL, INTENT(IN)        :: CG(NK), K(NSPEC), Z0, U, CD
    REAL, INTENT(IN)        :: USTAR, USDIR, AS, DRAT, ICE
    REAL, INTENT(OUT)       :: S(NSPEC), D(NSPEC), TAUWX, TAUWY,        &
                               TAUWNX, TAUWNY
    LOGICAL, INTENT(OUT)    :: LLWS(NSPEC)
    INTEGER, INTENT(IN)     :: IX, IY
    REAL(C_FLOAT)           :: U1(1), US1(1), DR1(1), AS1(1), UD1(1),   &
                               Z01(1), TX1(1), TY1(1), TNX1(1), TNY1(1)
    INTEGER(C_INT)          :: LW(NSPEC), IERR
    U1(1) = U
    US1(1) = USTAR
    DR1(1) = DRAT
    AS1(1) = AS
    UD1(1) = USDIR
    Z01(1) = Z0
    !$OMP CRITICAL (WW_KOKKOS_ST3)
    CALL WW_SIN3 ( IGRID, 1, A, CG, K, U1, US1, DR1, AS1, UD1, Z01,     &
         TX1, TY1, TNX1, TNY1, S, D, LW )
    IERR = WW_ST3_LAST_ERROR()
    !$OMP END CRITICAL (WW_KOKKOS_ST3)
    CALL ST3_CHECK ( 'W3SIN3', IERR )
    TAUWX = TX1(1)
    TAUWY = TY1(1)
    TAUWNX = TNX1(1)
    TAUWNY = TNY1(1)
    LLWS = ( LW /= 0_C_INT )
  END SUBROUTINE W3KOKKOS_SIN3
  !/ ------------------------------------------------------------------- /
  !> W3SDS3 (w3src3md.F90:1253) on Kokkos, same dummy list. CG, USTAR,
  !> USDIR, DEPTH, IX and IY are read by no statement of W3SDS3 and do
  !> not cross.
  SUBROUTINE W3KOKKOS_SDS3 ( A, K, CG, EMEAN, FMEAN, WNMEAN, USTAR,    &
       USDIR, DEPTH, S, D, IX, IY )
    USE W3GDATMD, ONLY: NK, NSPEC, IGRID
    IMPLICIT NONE
    REAL, INTENT(IN)        :: A(NSPEC), K(NK), CG(NK),                 &
                               DEPTH, USTAR, USDIR, EMEAN, FMEAN, WNMEAN
    INTEGER, INTENT(IN)     :: IX, IY
    REAL, INTENT(OUT)       :: S(NSPEC), D(NSPEC)
    REAL(C_FLOAT)           :: EM1(1), FM1(1), WM1(1)
    INTEGER(C_INT)          :: IERR
    EM1(1) = EMEAN
    FM1(1) = FMEAN
    WM1(1) = WNMEAN
    !$OMP CRITICAL (WW_KOKKOS_ST3)
    CALL WW_SDS3 ( IGRID, 1, A, K, EM1, FM1, WM1, S, D )
    IERR = WW_ST3_LAST_ERROR()
    !$OMP END CRITICAL (WW_KOKKOS_ST3)
    CALL ST3_CHECK ( 'W3SDS3', IERR )
  END SUBROUTINE W3KOKKOS_SDS3
#endif
#if defined(W3_FLX1) || defined(W3_FLX2) || defined(W3_FLX3) || defined(W3_FLX4) || defined(W3_FLX5)
  !/ ------------------------------------------------------------------- /
  !> @brief Give the shim grid IMOD's W3FLXn scalars (and W3DISPMD's table).
  !>
  !> Call from W3INIT after W3IOGR, with W3SETG done for IMOD, so the W3GDATMD
  !> pointers NITTIN, CINXSI, CD_MAX, CAP_ID, FLX4A0 are this grid's and
  !> W3IOGR has run DISTAB (w3iogrmd.F90:2015-2021). Does nothing unless the
  !> flag of the compiled W3_FLXn is on.
  !>
  SUBROUTINE W3KOKKOS_FLX_SETUP ( IMOD )
#if defined(W3_FLX2)
    USE W3GDATMD, ONLY: NITTIN, CINXSI
#endif
#if defined(W3_FLX3)
    USE W3GDATMD, ONLY: NITTIN, CINXSI, CD_MAX, CAP_ID
#endif
#if defined(W3_FLX4)
    USE W3GDATMD, ONLY: FLX4A0
#endif
#if defined(W3_FLX2) || defined(W3_FLX3)
    USE W3DISPMD, ONLY: EWN1, DSIE, N1MAX
#endif
    USE W3ODATMD, ONLY: NDSO
    IMPLICIT NONE
    INTEGER, INTENT(IN)     :: IMOD
    REAL(C_FLOAT)           :: RPAR(NFRPAR)
    INTEGER(C_INT)          :: IPAR(NFIPAR)
    LOGICAL                 :: ON
    INTEGER                 :: N
    !
    RPAR = 0.
    IPAR = 0
#ifdef W3_FLX1
    ON = KOKKOS_FLX1
    N  = 1
#endif
#ifdef W3_FLX2
    ON = KOKKOS_FLX2
    N  = 2
    IPAR(FI_NITTIN+1) = NITTIN
    RPAR(FR_CINXSI+1) = CINXSI
#endif
#ifdef W3_FLX3
    ON = KOKKOS_FLX3
    N  = 3
    IPAR(FI_NITTIN+1) = NITTIN
    IPAR(FI_CAP_ID+1) = CAP_ID
    RPAR(FR_CINXSI+1) = CINXSI
    RPAR(FR_CD_MAX+1) = CD_MAX
#endif
#ifdef W3_FLX4
    ON = KOKKOS_FLX4
    N  = 4
    RPAR(FR_FLX4A0+1) = FLX4A0
#endif
#ifdef W3_FLX5
    ON = KOKKOS_FLX5
    N  = 5
#endif
    IF ( .NOT. ON ) RETURN
    IPAR(FI_FLX+1) = N
#if defined(W3_FLX2) || defined(W3_FLX3)
    RPAR(FR_DSIE+1)  = DSIE
    IPAR(FI_N1MAX+1) = N1MAX
#endif
    CALL FLX_CHECK ( 'WW_FLX_INIT',                                     &
         WW_FLX_INIT ( IMOD, RPAR, NFRPAR, IPAR, NFIPAR ) )
#if defined(W3_FLX2) || defined(W3_FLX3)
    ! EWN1 is EWN1(0:NAR1D), a fixed-size module array: the bare name passes
    ! EWN1(0), which is what the shim expects with LBOUND 0.
    CALL FLX_CHECK ( 'WW_FLX_SET_REAL', WW_FLX_SET_REAL ( IMOD, FA_EWN1, &
         EWN1, 1_C_INT, INT(LBOUND(EWN1),C_INT),                        &
         INT(SHAPE(EWN1),C_INT) ) )
#endif
    CALL FLX_CHECK ( 'WW_FLX_COMMIT', WW_FLX_COMMIT ( IMOD ) )
    WRITE (NDSO,'(A,I1,A)') '  Kokkos W3FLX', N, ' enabled.'
    !
  END SUBROUTINE W3KOKKOS_FLX_SETUP
  !/ ------------------------------------------------------------------- /
  !> Stop the model on a non-zero status of the shim.
  SUBROUTINE FLX_CHECK ( WHAT, IERR )
    USE W3ODATMD, ONLY: NDSE
    USE W3SERVMD, ONLY: EXTCDE
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: WHAT
    INTEGER(C_INT), INTENT(IN)   :: IERR
    IF ( IERR /= 0_C_INT ) THEN
      WRITE (NDSE,'(A,I0)') '*** WAVEWATCH III ERROR IN W3KOKKOSMD : '// &
           'KOKKOS '//WHAT//' FAILED, CODE ', IERR
      CALL EXTCDE ( 1 )
    END IF
  END SUBROUTINE FLX_CHECK
#endif
#ifdef W3_FLX1
  !/ ------------------------------------------------------------------- /
  !> W3FLX1 on Kokkos for one point, the argument list of W3FLX1. Where
  !> W3FLX1 stops (w3flx1md.F90:178-181) this writes its message and stops
  !> with the same code. Serialised: W3SRCE runs inside !$OMP PARALLEL
  !> under W3_OMPG / W3_OMP0 and the shim's contexts are unlocked.
  SUBROUTINE W3KOKKOS_FLX1 ( ZWND, U10, U10D, UST, USTD, Z0, CD )
    USE W3GDATMD, ONLY: IGRID
    USE W3ODATMD, ONLY: NDSE, IAPROC, NAPERR
    USE W3SERVMD, ONLY: EXTCDE
    IMPLICIT NONE
    REAL, INTENT(IN)        :: ZWND, U10, U10D
    REAL, INTENT(INOUT)     :: UST, USTD, Z0, CD
    REAL(C_FLOAT)           :: ZW(1), U1(1), UD(1), US(1), USD(1),      &
                               Z01(1), CD1(1)
    INTEGER(C_INT)          :: IEXT(1), IERR
    ZW(1) = ZWND
    U1(1) = U10
    UD(1) = U10D
    US(1) = UST
    USD(1) = USTD
    Z01(1) = Z0
    CD1(1) = CD
    IEXT(1) = 0
    !$OMP CRITICAL (WW_KOKKOS_FLX)
    CALL WW_FLX1 ( IGRID, 1, ZW, U1, UD, US, USD, Z01, CD1, IEXT )
    IERR = WW_FLX_LAST_ERROR()
    !$OMP END CRITICAL (WW_KOKKOS_FLX)
    CALL FLX_CHECK ( 'W3FLX1', IERR )
    IF ( IEXT(1) /= 0_C_INT ) THEN
      IF ( IAPROC .EQ. NAPERR ) WRITE (NDSE,1000) ZWND
      CALL EXTCDE ( INT(IEXT(1)) )
    END IF
    UST = US(1)
    USTD = USD(1)
    Z0 = Z01(1)
    CD = CD1(1)
    ! The text of w3flx1md.F90:194-196, as W3FLX1 writes it.
1000 FORMAT (/' *** WAVEWATCH III ERROR IN W3STR1 : '/               &
         '     HIGHT OF WIND SHOULD BE 10m IN THIS APPRACH '/   &
         '     ZWND =',F8.2,'m'/)
  END SUBROUTINE W3KOKKOS_FLX1
#endif
#ifdef W3_FLX2
  !/ ------------------------------------------------------------------- /
  !> W3FLX2 on Kokkos for one point, the argument list of W3FLX2.
  SUBROUTINE W3KOKKOS_FLX2 ( ZWIND, DEPTH, FP, U, UDIR, UST, USTD, Z0, &
       CD )
    USE W3GDATMD, ONLY: IGRID
    IMPLICIT NONE
    REAL, INTENT(IN)        :: ZWIND, DEPTH, FP, U, UDIR
    REAL, INTENT(INOUT)     :: UST, USTD, Z0, CD
    REAL(C_FLOAT)           :: ZW(1), DP(1), FP1(1), U1(1), UD(1),      &
                               US(1), USD(1), Z01(1), CD1(1)
    INTEGER(C_INT)          :: IERR
    ZW(1) = ZWIND
    DP(1) = DEPTH
    FP1(1) = FP
    U1(1) = U
    UD(1) = UDIR
    US(1) = UST
    USD(1) = USTD
    Z01(1) = Z0
    CD1(1) = CD
    !$OMP CRITICAL (WW_KOKKOS_FLX)
    CALL WW_FLX2 ( IGRID, 1, ZW, DP, FP1, U1, UD, US, USD, Z01, CD1 )
    IERR = WW_FLX_LAST_ERROR()
    !$OMP END CRITICAL (WW_KOKKOS_FLX)
    CALL FLX_CHECK ( 'W3FLX2', IERR )
    UST = US(1)
    USTD = USD(1)
    Z0 = Z01(1)
    CD = CD1(1)
  END SUBROUTINE W3KOKKOS_FLX2
#endif
#ifdef W3_FLX3
  !/ ------------------------------------------------------------------- /
  !> W3FLX3 on Kokkos for one point, the argument list of W3FLX3.
  SUBROUTINE W3KOKKOS_FLX3 ( ZWIND, DEPTH, FP, U, UDIR, UST, USTD, Z0, &
       CD )
    USE W3GDATMD, ONLY: IGRID
    IMPLICIT NONE
    REAL, INTENT(IN)        :: ZWIND, DEPTH, FP, U, UDIR
    REAL, INTENT(INOUT)     :: UST, USTD, Z0, CD
    REAL(C_FLOAT)           :: ZW(1), DP(1), FP1(1), U1(1), UD(1),      &
                               US(1), USD(1), Z01(1), CD1(1)
    INTEGER(C_INT)          :: IERR
    ZW(1) = ZWIND
    DP(1) = DEPTH
    FP1(1) = FP
    U1(1) = U
    UD(1) = UDIR
    US(1) = UST
    USD(1) = USTD
    Z01(1) = Z0
    CD1(1) = CD
    !$OMP CRITICAL (WW_KOKKOS_FLX)
    CALL WW_FLX3 ( IGRID, 1, ZW, DP, FP1, U1, UD, US, USD, Z01, CD1 )
    IERR = WW_FLX_LAST_ERROR()
    !$OMP END CRITICAL (WW_KOKKOS_FLX)
    CALL FLX_CHECK ( 'W3FLX3', IERR )
    UST = US(1)
    USTD = USD(1)
    Z0 = Z01(1)
    CD = CD1(1)
  END SUBROUTINE W3KOKKOS_FLX3
#endif
#ifdef W3_FLX4
  !/ ------------------------------------------------------------------- /
  !> W3FLX4 on Kokkos for one point, the argument list of W3FLX4. Where
  !> W3FLX4 stops (w3flx4md.F90:199-202) this writes its message and stops
  !> with the same code.
  SUBROUTINE W3KOKKOS_FLX4 ( ZWND, U10, U10D, UST, USTD, Z0, CD )
    USE W3GDATMD, ONLY: IGRID
    USE W3ODATMD, ONLY: NDSE, IAPROC, NAPERR
    USE W3SERVMD, ONLY: EXTCDE
    IMPLICIT NONE
    REAL, INTENT(IN)        :: ZWND, U10, U10D
    REAL, INTENT(INOUT)     :: UST, USTD, Z0, CD
    REAL(C_FLOAT)           :: ZW(1), U1(1), UD(1), US(1), USD(1),      &
                               Z01(1), CD1(1)
    INTEGER(C_INT)          :: IEXT(1), IERR
    ZW(1) = ZWND
    U1(1) = U10
    UD(1) = U10D
    US(1) = UST
    USD(1) = USTD
    Z01(1) = Z0
    CD1(1) = CD
    IEXT(1) = 0
    !$OMP CRITICAL (WW_KOKKOS_FLX)
    CALL WW_FLX4 ( IGRID, 1, ZW, U1, UD, US, USD, Z01, CD1, IEXT )
    IERR = WW_FLX_LAST_ERROR()
    !$OMP END CRITICAL (WW_KOKKOS_FLX)
    CALL FLX_CHECK ( 'W3FLX4', IERR )
    IF ( IEXT(1) /= 0_C_INT ) THEN
      IF ( IAPROC .EQ. NAPERR ) WRITE (NDSE,1000) ZWND
      CALL EXTCDE ( INT(IEXT(1)) )
    END IF
    UST = US(1)
    USTD = USD(1)
    Z0 = Z01(1)
    CD = CD1(1)
    ! The text of w3flx4md.F90:225-227, as W3FLX4 writes it.
1000 FORMAT (/' *** WAVEWATCH III ERROR IN W3FLX4 : '/               &
         '     HIGHT OF WIND SHOULD BE 10m IN THIS APPROACH '/   &
         '     ZWND =',F8.2,'m'/)
  END SUBROUTINE W3KOKKOS_FLX4
#endif
#ifdef W3_FLX5
  !/ ------------------------------------------------------------------- /
  !> W3FLX5 on Kokkos for one point, the argument list of W3FLX5. Where
  !> W3FLX5 stops (w3flx5md.F90:228-231) this writes its message and stops
  !> with the same code.
  SUBROUTINE W3KOKKOS_FLX5 ( ZWND, U10, U10D, TAUA, TAUADIR, RHOAIR,   &
       UST, USTD, Z0, CD, CHARN )
    USE W3GDATMD, ONLY: IGRID
    USE W3ODATMD, ONLY: NDSE, IAPROC, NAPERR
    USE W3SERVMD, ONLY: EXTCDE
    IMPLICIT NONE
    REAL, INTENT(IN)        :: ZWND, U10, U10D, TAUA, TAUADIR, RHOAIR
    REAL, INTENT(INOUT)     :: UST, USTD, Z0, CD, CHARN
    REAL(C_FLOAT)           :: ZW(1), U1(1), UD(1), TA(1), TD(1),       &
                               RA(1), US(1), USD(1), Z01(1), CD1(1),    &
                               CH(1)
    INTEGER(C_INT)          :: IEXT(1), IERR
    ZW(1) = ZWND
    U1(1) = U10
    UD(1) = U10D
    TA(1) = TAUA
    TD(1) = TAUADIR
    RA(1) = RHOAIR
    US(1) = UST
    USD(1) = USTD
    Z01(1) = Z0
    CD1(1) = CD
    CH(1) = CHARN
    IEXT(1) = 0
    !$OMP CRITICAL (WW_KOKKOS_FLX)
    CALL WW_FLX5 ( IGRID, 1, ZW, U1, UD, TA, TD, RA, US, USD, Z01, CD1, &
         CH, IEXT )
    IERR = WW_FLX_LAST_ERROR()
    !$OMP END CRITICAL (WW_KOKKOS_FLX)
    CALL FLX_CHECK ( 'W3FLX5', IERR )
    IF ( IEXT(1) /= 0_C_INT ) THEN
      IF ( IAPROC .EQ. NAPERR ) WRITE (NDSE,1000) ZWND
      CALL EXTCDE ( INT(IEXT(1)) )
    END IF
    UST = US(1)
    USTD = USD(1)
    Z0 = Z01(1)
    CD = CD1(1)
    CHARN = CH(1)
    ! The text of w3flx5md.F90:254-256, as W3FLX5 writes it.
1000 FORMAT (/' *** WAVEWATCH III ERROR IN W3FLX5 : '/                 &
         '     HEIGHT OF WIND SHOULD BE 10m IN THIS APPROACH '/   &
         '     ZWND =',F8.2,'m'/)
  END SUBROUTINE W3KOKKOS_FLX5
#endif
#ifdef W3_ST6
  !/ ------------------------------------------------------------------- /
  !> @brief Give the shim grid IMOD's W3SWL6 scalars and arrays.
  !>
  !> Call from W3INIT after W3IOGR, with W3SETG done for IMOD, so the
  !> W3GDATMD aliases hold this grid's values.
  !>
  SUBROUTINE W3KOKKOS_SWL_SETUP ( IMOD )
    USE W3GDATMD, ONLY: NK, NTH, NSPEC, DTH, SIG, DDEN, SWL6B1,       &
         SWL6CSTB1
    IMPLICIT NONE
    INTEGER, INTENT(IN)     :: IMOD
    REAL(C_FLOAT)           :: RPAR(SWL_NRPAR)
    INTEGER(C_INT)          :: IPAR(SWL_NIPAR)
    !
    RPAR(SWL_R_DTH+1)       = DTH
    RPAR(SWL_R_SWL6B1+1)    = SWL6B1
    IPAR(SWL_I_NK+1)        = NK
    IPAR(SWL_I_NTH+1)       = NTH
    IPAR(SWL_I_NSPEC+1)     = NSPEC
    IPAR(SWL_I_SWL6CSTB1+1) = MERGE(1_C_INT, 0_C_INT, SWL6CSTB1)
    CALL SWL_CHECK ( 'WW_SWL_INIT',                                     &
         WW_SWL_INIT ( IMOD, RPAR, SWL_NRPAR, IPAR, SWL_NIPAR ) )
    ! SIG is SIG(0:MK+1) (w3gdatmd.F90:2066), DDEN is DDEN(MK): the shim
    ! takes (1:NK) of each from the LBOUND it is given.
    CALL SWL_SET_R1 ( IMOD, SWL_A_SIG, SIG, LBOUND(SIG) )
    CALL SWL_SET_R1 ( IMOD, SWL_A_DDEN, DDEN, LBOUND(DDEN) )
    CALL SWL_CHECK ( 'WW_SWL_COMMIT', WW_SWL_COMMIT ( IMOD ) )
    !
  END SUBROUTINE W3KOKKOS_SWL_SETUP
  !/ ------------------------------------------------------------------- /
  !> Stop the model on a non-zero status of the shim.
  SUBROUTINE SWL_CHECK ( WHAT, IERR )
    USE W3ODATMD, ONLY: NDSE
    USE W3SERVMD, ONLY: EXTCDE
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: WHAT
    INTEGER(C_INT), INTENT(IN)   :: IERR
    IF ( IERR /= 0_C_INT ) THEN
      WRITE (NDSE,'(A,I0)') '*** WAVEWATCH III ERROR IN W3KOKKOSMD : '// &
           'KOKKOS '//WHAT//' FAILED, CODE ', IERR
      CALL EXTCDE ( 1 )
    END IF
  END SUBROUTINE SWL_CHECK
  !/ ------------------------------------------------------------------- /
  !> Register one array. X is assumed-shape, so its own bounds are 1-based:
  !> the actual's LBOUND travels in LB, its SHAPE in SHAPE(X).
  SUBROUTINE SWL_SET_R1 ( IMOD, ID, X, LB )
    INTEGER, INTENT(IN)     :: IMOD, ID, LB(1)
    REAL, INTENT(IN)        :: X(:)
    CALL SWL_CHECK ( 'WW_SWL_SET_REAL', WW_SWL_SET_REAL ( IMOD, ID, X, &
         1, INT(LB,C_INT), INT(SHAPE(X),C_INT) ) )
  END SUBROUTINE SWL_SET_R1
  !/ ------------------------------------------------------------------- /
  !> W3SWL6 on Kokkos for one point, the argument list of W3SWL6.
  !> Serialised: the shim's contexts and its one IKN per process are
  !> unlocked, and W3SRCE runs inside !$OMP PARALLEL under W3_OMPG / W3_OMP0.
  !> Where W3SWL6 stops (SIZE(IKN) /= NK, w3swldmd.F90:374-377) this writes
  !> its FORMAT 6001 and stops with the same EXTCDE(2).
  SUBROUTINE W3KOKKOS_SWL6 ( A, CG, WN, S, D )
    USE W3GDATMD, ONLY: NK, NSPEC, IGRID
    USE W3ODATMD, ONLY: NDSE
    USE W3SERVMD, ONLY: EXTCDE
    IMPLICIT NONE
    REAL, INTENT(IN)        :: A(NSPEC), CG(NK), WN(NK)
    REAL, INTENT(OUT)       :: S(NSPEC), D(NSPEC)
    INTEGER(C_INT)          :: RC, NIKN, IERR
    !$OMP CRITICAL (WW_KOKKOS_SWL)
    RC = WW_SWL6 ( IGRID, 1, A, CG, WN, S, D, NIKN )
    IERR = WW_SWL_LAST_ERROR()
    !$OMP END CRITICAL (WW_KOKKOS_SWL)
    CALL SWL_CHECK ( 'W3SWL6', IERR )
    IF ( RC /= 0_C_INT ) THEN
      WRITE (NDSE,6001) NIKN, NK
      CALL EXTCDE ( 2 )
    END IF
6001 FORMAT (' *** WAVEWATCH III ERROR IN W3SWL6 : '/ &
       '     INDEX ARRAY DIM MISMATCH SIZE(IKN)=',I4,' .NE. NK=',I4)
  END SUBROUTINE W3KOKKOS_SWL6
#endif
#ifdef W3_ST6
  !/ ------------------------------------------------------------------- /
  !> Read WW_KOKKOS_SPR6/SIN6/SDS6 and, when any is set, configure grid
  !> IMOD of the ST6 shim from W3GDATMD (after W3IOGR, W3SETG done for
  !> IMOD). The SAVE tables of W3SRC6MD (IKN, MK10Hz, SIG10Hz, DSII10Hz)
  !> are not built here: the shim builds them at the first W3SIN6/W3SDS6
  !> call of the process, from that call's grid, as W3SRC6MD does.
  SUBROUTINE W3KOKKOS_ST6_SETUP ( IMOD )
    USE W3GDATMD, ONLY: NK, NTH, NSPEC, DTH, XFR, FTE, FTF, FTWN,       &
         SIN6A0, SIN6WS, SIN6CHKMIN, SIN6CHKCAP, SIN6CHKINF,            &
         SIN6CHKSIG, SIN6FLCAP, SDS6A1, SDS6A2, SDS6P1, SDS6P2, SDS6ET, &
         SIG, DDEN, DSII, SIG2, DDEN2, ECOS, ESIN
    IMPLICIT NONE
    INTEGER, INTENT(IN)     :: IMOD
    REAL(C_FLOAT)           :: RPAR(ST6_NRPAR)
    INTEGER(C_INT)          :: IPAR(ST6_NIPAR)
    KOKKOS_SPR6 = ( WW_ST6_ENABLED(1_C_INT) == 1_C_INT )
    KOKKOS_SIN6 = ( WW_ST6_ENABLED(2_C_INT) == 1_C_INT )
    KOKKOS_SDS6 = ( WW_ST6_ENABLED(3_C_INT) == 1_C_INT )
    IF ( .NOT. ( KOKKOS_SPR6 .OR. KOKKOS_SIN6 .OR. KOKKOS_SDS6 ) ) RETURN
    RPAR(ST6_R_DTH+1)         = DTH
    RPAR(ST6_R_XFR+1)         = XFR
    RPAR(ST6_R_FTE+1)         = FTE
    RPAR(ST6_R_FTF+1)         = FTF
    RPAR(ST6_R_FTWN+1)        = FTWN
    RPAR(ST6_R_SIN6A0+1)      = SIN6A0
    RPAR(ST6_R_SIN6WS+1)      = SIN6WS
    RPAR(ST6_R_SIN6CHKMIN+1)  = SIN6CHKMIN
    RPAR(ST6_R_SIN6CHKCAP+1)  = SIN6CHKCAP
    RPAR(ST6_R_SIN6CHKINF+1)  = SIN6CHKINF
    RPAR(ST6_R_SIN6CHKSIG+1)  = SIN6CHKSIG
    RPAR(ST6_R_SDS6A1+1)      = SDS6A1
    RPAR(ST6_R_SDS6A2+1)      = SDS6A2
    IPAR(ST6_I_NK+1)          = NK
    IPAR(ST6_I_NTH+1)         = NTH
    IPAR(ST6_I_NSPEC+1)       = NSPEC
    IPAR(ST6_I_SIN6FLCAP+1)   = MERGE(1_C_INT, 0_C_INT, SIN6FLCAP)
    IPAR(ST6_I_SDS6P1+1)      = SDS6P1
    IPAR(ST6_I_SDS6P2+1)      = SDS6P2
    IPAR(ST6_I_SDS6ET+1)      = MERGE(1_C_INT, 0_C_INT, SDS6ET)
    CALL ST6_CHECK ( 'WW_ST6_INIT',                                     &
         WW_ST6_INIT ( IMOD, RPAR, ST6_NRPAR, IPAR, ST6_NIPAR ) )
    ! The whole arrays with their LBOUND: SIG is (0:MK+1), the others are
    ! allocated for MK, MSPEC (w3gdatmd.F90:2062-2069); the shim takes
    ! (1:NK) or (1:NSPEC) of each.
    CALL ST6_SET_R1 ( IMOD, ST6_A_SIG, SIG, LBOUND(SIG) )
    CALL ST6_SET_R1 ( IMOD, ST6_A_DDEN, DDEN, LBOUND(DDEN) )
    CALL ST6_SET_R1 ( IMOD, ST6_A_DSII, DSII, LBOUND(DSII) )
    CALL ST6_SET_R1 ( IMOD, ST6_A_SIG2, SIG2, LBOUND(SIG2) )
    CALL ST6_SET_R1 ( IMOD, ST6_A_DDEN2, DDEN2, LBOUND(DDEN2) )
    CALL ST6_SET_R1 ( IMOD, ST6_A_ECOS, ECOS, LBOUND(ECOS) )
    CALL ST6_SET_R1 ( IMOD, ST6_A_ESIN, ESIN, LBOUND(ESIN) )
    CALL ST6_CHECK ( 'WW_ST6_COMMIT', WW_ST6_COMMIT ( IMOD ) )
  END SUBROUTINE W3KOKKOS_ST6_SETUP
  !/ ------------------------------------------------------------------- /
  !> Stop the run with the shim's status code, as ST4_CHECK does.
  SUBROUTINE ST6_CHECK ( WHAT, IERR )
    USE W3ODATMD, ONLY: NDSE
    USE W3SERVMD, ONLY: EXTCDE
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: WHAT
    INTEGER(C_INT), INTENT(IN)   :: IERR
    IF ( IERR /= 0_C_INT ) THEN
      WRITE (NDSE,'(A,I0)') '*** WAVEWATCH III ERROR IN W3KOKKOSMD : '// &
           'KOKKOS '//WHAT//' FAILED, CODE ', IERR
      CALL EXTCDE ( 1 )
    END IF
  END SUBROUTINE ST6_CHECK
  !/ ------------------------------------------------------------------- /
  SUBROUTINE ST6_SET_R1 ( IMOD, ID, X, LB )
    INTEGER, INTENT(IN)     :: IMOD, ID, LB(1)
    REAL, INTENT(IN)        :: X(:)
    CALL ST6_CHECK ( 'WW_ST6_SET_REAL', WW_ST6_SET_REAL ( IMOD, ID, X, &
         1, INT(LB,C_INT), INT(SHAPE(X),C_INT) ) )
  END SUBROUTINE ST6_SET_R1
  !/ ------------------------------------------------------------------- /
  !> W3SPR6 (w3src6md.F90:129) on Kokkos, same dummy list. The shim's
  !> contexts are unlocked and W3SRCE may run inside an OpenMP parallel
  !> region (W3_OMPG): the call and its status read are serialised.
  SUBROUTINE W3KOKKOS_SPR6 ( A, CG, WN, EMEAN, FMEAN, WNMEAN, AMAX, FP )
    USE W3GDATMD, ONLY: NK, NTH, IGRID
    IMPLICIT NONE
    REAL, INTENT(IN)        :: A(NTH,NK), CG(NK), WN(NK)
    REAL, INTENT(OUT)       :: EMEAN, FMEAN, WNMEAN, AMAX, FP
    REAL(C_FLOAT)           :: EM1(1), FM1(1), WM1(1), AM1(1), FP1(1)
    INTEGER(C_INT)          :: IERR
    !$OMP CRITICAL (WW_KOKKOS_ST6)
    CALL WW_SPR6 ( IGRID, 1, A, CG, WN, EM1, FM1, WM1, AM1, FP1 )
    IERR = WW_ST6_LAST_ERROR()
    !$OMP END CRITICAL (WW_KOKKOS_ST6)
    CALL ST6_CHECK ( 'W3SPR6', IERR )
    EMEAN = EM1(1)
    FMEAN = FM1(1)
    WNMEAN = WM1(1)
    AMAX = AM1(1)
    FP = FP1(1)
  END SUBROUTINE W3KOKKOS_SPR6
  !/ ------------------------------------------------------------------- /
  !> W3SIN6 (w3src6md.F90:298) on Kokkos, same dummy list. Where W3SIN6,
  !> LFACTOR or TAU_WAVE_ATMOS stop, this writes their FORMAT to NDSE and
  !> stops with the same EXTCDE code. Where LFACTOR reaches ITERMAX
  !> (:1093-1094) the Fortran writes a warning to NDST from values the
  !> kernel does not return (TAU, TAU_TOT, ERR, TAU_NND): that point is
  !> computed again by W3SIN6 itself, which writes the warning and gives
  !> the outputs.
  SUBROUTINE W3KOKKOS_SIN6 ( A, CG, WN2, UABS, USTAR, USDIR, CD, DAIR, &
       TAUWX, TAUWY, TAUNWX, TAUNWY, CHARN, S, D )
    USE W3GDATMD, ONLY: NK, NSPEC, IGRID
    USE W3ODATMD, ONLY: NDSE
    USE W3SERVMD, ONLY: EXTCDE
    USE W3SRC6MD, ONLY: W3SIN6
    IMPLICIT NONE
    REAL, INTENT(IN)        :: A(NSPEC), CG(NK), WN2(NSPEC)
    REAL, INTENT(IN)        :: UABS, USTAR, USDIR, CD, DAIR
    REAL, INTENT(OUT)       :: TAUWX, TAUWY, TAUNWX, TAUNWY, CHARN
    REAL, INTENT(OUT)       :: S(NSPEC), D(NSPEC)
    REAL(C_FLOAT)           :: UA1(1), US1(1), UD1(1), CD1(1), DA1(1),  &
                               TX1(1), TY1(1), TNX1(1), TNY1(1), CH1(1)
    INTEGER(C_INT)          :: RC, INFO(2), IERR
    UA1(1) = UABS
    US1(1) = USTAR
    UD1(1) = USDIR
    CD1(1) = CD
    DA1(1) = DAIR
    !$OMP CRITICAL (WW_KOKKOS_ST6)
    RC = WW_SIN6 ( IGRID, 1, A, CG, WN2, UA1, US1, UD1, CD1, DA1, TX1,  &
         TY1, TNX1, TNY1, CH1, S, D, INFO )
    IERR = WW_ST6_LAST_ERROR()
    !$OMP END CRITICAL (WW_KOKKOS_ST6)
    CALL ST6_CHECK ( 'W3SIN6', IERR )
    SELECT CASE ( RC )
    CASE ( ST6_C_IKN )
      WRITE (NDSE,6061) INFO(1), INFO(2)
      CALL EXTCDE ( 2 )
    CASE ( ST6_C_LF_IK10HZ )
      WRITE (NDSE,6062) INFO(1), INFO(2)
      CALL EXTCDE ( 2 )
    CASE ( ST6_C_LF_MK10HZ )
      WRITE (NDSE,6063) INFO(1), INFO(2)
      CALL EXTCDE ( 3 )
    CASE ( ST6_C_TWA_MK10HZ )
      WRITE (NDSE,6064) INFO(1), INFO(2)
      CALL EXTCDE ( 3 )
    CASE ( ST6_C_LF_ITERMAX )
      CALL W3SIN6 ( A, CG, WN2, UABS, USTAR, USDIR, CD, DAIR, TAUWX,    &
           TAUWY, TAUNWX, TAUNWY, CHARN, S, D )
      RETURN
    END SELECT
    TAUWX = TX1(1)
    TAUWY = TY1(1)
    TAUNWX = TNX1(1)
    TAUNWY = TNY1(1)
    CHARN = CH1(1)
    ! The FORMATs of w3src6md.F90:534-535, :1127-1130, :1322-1323, verbatim.
6061 FORMAT (' *** WAVEWATCH III ERROR IN W3SIN6 : '/ &
       '     INDEX ARRAY DIM MISMATCH SIZE(IKN)=',I4,' .NE. NK=',I4)
6062 FORMAT (' *** WAVEWATCH III ERROR IN W3SIN6 LFACTOR: '/ &
       '     INDEX ARRAY DIM MISMATCH SIZE(IKN)=',I4,' .NE. NK=',I4)
6063 FORMAT (' *** WAVEWATCH III ERROR IN W3SIN6 LFACTOR: '/ &
       '     ARRAY SIZE MISMATCH MK=',I4,' .NE. NK=',I4)
6064 FORMAT (' *** WAVEWATCH III ERROR IN W3SIN6 TAU_WAV_ATMOS : '/ &
       '     ARRAY SIZE MISMATCH MK=',I4,' .NE. NK=',I4)
  END SUBROUTINE W3KOKKOS_SIN6
  !/ ------------------------------------------------------------------- /
  !> W3SDS6 (w3src6md.F90:566) on Kokkos, same dummy list. Where W3SDS6
  !> stops (SIZE(IKN) /= NK, :699-702) this writes its FORMAT 601 and
  !> stops with the same EXTCDE(2). FORMAT of w3src6md.F90:765-766, verbatim.
  SUBROUTINE W3KOKKOS_SDS6 ( A, CG, WN, S, D )
    USE W3GDATMD, ONLY: NK, NSPEC, IGRID
    USE W3ODATMD, ONLY: NDSE
    USE W3SERVMD, ONLY: EXTCDE
    IMPLICIT NONE
    REAL, INTENT(IN)        :: A(NSPEC), CG(NK), WN(NK)
    REAL, INTENT(OUT)       :: S(NSPEC), D(NSPEC)
    INTEGER(C_INT)          :: RC, INFO(2), IERR
    !$OMP CRITICAL (WW_KOKKOS_ST6)
    RC = WW_SDS6 ( IGRID, 1, A, CG, WN, S, D, INFO )
    IERR = WW_ST6_LAST_ERROR()
    !$OMP END CRITICAL (WW_KOKKOS_ST6)
    CALL ST6_CHECK ( 'W3SDS6', IERR )
    IF ( RC == ST6_C_IKN ) THEN
      WRITE (NDSE,6065) INFO(1), INFO(2)
      CALL EXTCDE ( 2 )
    END IF
6065 FORMAT (' *** WAVEWATCH III ERROR IN W3SDS6 : '/ &
       '     INDEX ARRAY DIM MISMATCH SIZE(IKN)=',I4,' .NE. NK=',I4)
  END SUBROUTINE W3KOKKOS_SDS6
#endif
#ifdef W3_KOKKOS
  !/ ------------------------------------------------------------------- /
  !/ W3WAVE's support routines on Kokkos (ww3-gpu, wave_support_shim.cpp). Each
  !/ W3KOKKOS_<R> has the dummy list of the Fortran routine it replaces, passes
  !/ the module arrays that routine reads to the shim, which copies them to the
  !/ device and the results back (phase 1), and stops with EXTCDE on a failure.
  !/ No pointer is associated or allocated here: the shim reads and writes the
  !/ arrays the Fortran owns, as the Fortran routine would. Serialised in
  !/ !$OMP CRITICAL (WW_KOKKOS_WAVE): the shim's buffers are per call, but a
  !/ CRITICAL keeps the one-caller rule of every shim.
  !/
  SUBROUTINE WAVE_CHECK ( WHAT, IERR )
    USE W3ODATMD, ONLY: NDSE
    USE W3SERVMD, ONLY: EXTCDE
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: WHAT
    INTEGER(C_INT), INTENT(IN)   :: IERR
    IF ( IERR /= 0_C_INT ) THEN
      WRITE (NDSE,'(A,I0)') '*** WAVEWATCH III ERROR IN W3KOKKOSMD : '// &
           'KOKKOS '//WHAT//' FAILED, CODE ', IERR
      CALL EXTCDE ( 1 )
    END IF
  END SUBROUTINE WAVE_CHECK
  !/ ------------------------------------------------------------------- /
  !> W3GATH (w3wavemd.F90, W3_SHRD branch) on Kokkos.
  SUBROUTINE W3KOKKOS_GATH ( ISPEC, FIELD )
    USE W3GDATMD, ONLY: NX, NY, NSEA, NSPEC, MAPSF
    USE W3WDATMD, ONLY: VA
    IMPLICIT NONE
    INTEGER, INTENT(IN)     :: ISPEC
    REAL, INTENT(OUT)       :: FIELD(1-NY:NY*(NX+2))
    INTEGER(C_INT)          :: IERR
#ifdef W3KOKKOS_HAS_GATH
    !$OMP CRITICAL (WW_KOKKOS_WAVE)
    IERR = WW_WAVE_GATH ( ISPEC, NSPEC, NSEA, SIZE(VA,2), SIZE(MAPSF,1),  &
         NX, NY, VA, MAPSF, FIELD )
    !$OMP END CRITICAL (WW_KOKKOS_WAVE)
#else
    FIELD = 0.
    IERR = 5_C_INT
#endif
    CALL WAVE_CHECK ( 'W3GATH', IERR )
  END SUBROUTINE W3KOKKOS_GATH
  !/ ------------------------------------------------------------------- /
  !> W3SCAT (w3wavemd.F90, W3_SHRD branch) on Kokkos.
  SUBROUTINE W3KOKKOS_SCAT ( ISPEC, MAPSTA, FIELD )
    USE W3GDATMD, ONLY: NX, NY, NSEA, NSPEC, MAPSF
    USE W3WDATMD, ONLY: VA
    IMPLICIT NONE
    INTEGER, INTENT(IN)     :: ISPEC, MAPSTA(NY*NX)
    REAL, INTENT(IN)        :: FIELD(1-NY:NY*(NX+2))
    INTEGER(C_INT)          :: IERR
#ifdef W3KOKKOS_HAS_GATH
    !$OMP CRITICAL (WW_KOKKOS_WAVE)
    IERR = WW_WAVE_SCAT ( ISPEC, NSPEC, NSEA, SIZE(VA,2), SIZE(MAPSF,1),  &
         NX, NY, MAPSTA, FIELD, MAPSF, VA )
    !$OMP END CRITICAL (WW_KOKKOS_WAVE)
#else
    IERR = 5_C_INT
#endif
    CALL WAVE_CHECK ( 'W3SCAT', IERR )
  END SUBROUTINE W3KOKKOS_SCAT
  !/ ------------------------------------------------------------------- /
  !> W3UWND (w3updtmd.F90, WNT1 with or without RWND) on Kokkos. DT0N and DT0T
  !> are computed here as W3UWND computes them, REALs from DSEC21. W3UWND's
  !> VGX and VGY are read only under MGW, which the translation does not cover.
  SUBROUTINE W3KOKKOS_UWND ( FLFRST )
#ifdef W3KOKKOS_HAS_UWND
    USE W3GDATMD, ONLY: NSEA, NX, NY, MAPSF
#ifdef W3_RWND
    USE W3GDATMD, ONLY: RWINDC
#endif
    USE W3WDATMD, ONLY: TIME
    USE W3ADATMD, ONLY: CX, CY, UA, UD, U10, U10D, AS,                 &
         UA0, UAI, UD0, UDI, AS0, ASI
    USE W3IDATMD, ONLY: TW0, WX0, WY0, DT0, TWN, WXN, WYN, DTN, FLCUR
    USE W3TIMEMD, ONLY: DSEC21
#endif
    IMPLICIT NONE
    LOGICAL, INTENT(IN)     :: FLFRST
    INTEGER(C_INT)          :: IERR
#ifdef W3KOKKOS_HAS_UWND
    REAL                    :: DT0N, DT0T, RW
    INTEGER(C_INT)          :: FC
    DT0N = DSEC21 ( TW0, TWN )
    DT0T = DSEC21 ( TW0, TIME )
#ifdef W3_RWND
    RW = RWINDC
    FC = MERGE ( 1_C_INT, 0_C_INT, FLCUR )
#else
    RW = 0.
    FC = 0_C_INT
#endif
    !$OMP CRITICAL (WW_KOKKOS_WAVE)
    IERR = WW_WAVE_UWND ( MERGE(1_C_INT, 0_C_INT, FLFRST), DT0N, DT0T,  &
         FC, RW, NSEA, SIZE(MAPSF,1), NX, NY, MAPSF, WX0, WY0, DT0,     &
         WXN, WYN, DTN, CX(1:NSEA), CY(1:NSEA), UA0, UAI, UD0, UDI,     &
         AS0, ASI, UA(1:NSEA), UD(1:NSEA), AS(1:NSEA), U10, U10D )
    !$OMP END CRITICAL (WW_KOKKOS_WAVE)
#else
    IERR = 5_C_INT
#endif
    CALL WAVE_CHECK ( 'W3UWND', IERR )
  END SUBROUTINE W3KOKKOS_UWND
  !/ ------------------------------------------------------------------- /
  !> W3UTRN (w3updtmd.F90, IC0) on Kokkos. TRNY is passed as W3UTRN receives
  !> it, so the shim reads TRNY(0) (w3updtmd.F90:2954 with TRFLAG = 1, 3, 5 at
  !> a sea point IXY = 1) at the address the Fortran reads.
  SUBROUTINE W3KOKKOS_UTRN ( TRNX, TRNY )
    USE W3GDATMD, ONLY: NX, NY, NSEA, MAPSTA, MAPSF, TRFLAG, FICE0,     &
         FICEN, FICEL, FLAGLL, HPFAC, HQFAC, FFACBERG
    USE W3WDATMD, ONLY: ICE, BERG
    USE W3ADATMD, ONLY: ATRNX, ATRNY
    IMPLICIT NONE
    REAL, INTENT(IN)        :: TRNX(NY*NX), TRNY(NY*NX)
    INTEGER(C_INT)          :: IERR
#ifdef W3KOKKOS_HAS_UTRN
    !$OMP CRITICAL (WW_KOKKOS_WAVE)
    IERR = WW_WAVE_UTRN ( NX, NY, NSEA, SIZE(MAPSF,1), TRFLAG, FICE0,    &
         FICEN, FICEL, FFACBERG, MERGE(1_C_INT, 0_C_INT, FLAGLL), TRNX, &
         TRNY, MAPSF, MAPSTA, HPFAC, HQFAC, ICE, BERG, ATRNX, ATRNY )
    !$OMP END CRITICAL (WW_KOKKOS_WAVE)
#else
    IERR = 5_C_INT
#endif
    CALL WAVE_CHECK ( 'W3UTRN', IERR )
  END SUBROUTINE W3KOKKOS_UTRN
  !/ ------------------------------------------------------------------- /
  !> W3DZXY (w3updtmd.F90) on Kokkos. ZUNIT is read only by the W3_T print.
  !> ZZ, DZZDX, DZZDY must be contiguous: the W3_REFRX call with the strided
  !> DCDX(IK,:,:) keeps the Fortran (w3wavemd.F90).
  SUBROUTINE W3KOKKOS_DZXY ( ZZ, ZUNIT, DZZDX, DZZDY )
    USE W3GDATMD, ONLY: NX, NY, NSEA, MAPSTA, MAPFS, DPDX, DPDY, DQDX, &
         DQDY, FLAGLL, ICLOSE
    IMPLICIT NONE
    REAL, INTENT(IN)        :: ZZ(NSEA)
    CHARACTER, INTENT(IN)   :: ZUNIT*(*)
    REAL, INTENT(OUT)       :: DZZDX(NY,NX), DZZDY(NY,NX)
    INTEGER(C_INT)          :: IERR
    !$OMP CRITICAL (WW_KOKKOS_WAVE)
    IERR = WW_WAVE_DZXY ( NSEA, NX, NY, ZZ, MAPSTA, MAPFS, DPDX, DPDY,   &
         DQDX, DQDY, MERGE(1_C_INT, 0_C_INT, FLAGLL), ICLOSE, DZZDX,    &
         DZZDY )
    !$OMP END CRITICAL (WW_KOKKOS_WAVE)
    CALL WAVE_CHECK ( 'W3DZXY '//ZUNIT, IERR )
  END SUBROUTINE W3KOKKOS_DZXY
  !/ ------------------------------------------------------------------- /
  !> W3MAP3 (w3pro3md.F90) on Kokkos, for GTYPE < 3 only: the caller keeps the
  !> Fortran W3MAP3 on other grids, where MAPCXY need not be allocated.
  SUBROUTINE W3KOKKOS_MAP3
    USE W3GDATMD, ONLY: NK, NTH, NX, NY, NSEA, MAPSTA, MAPSF, GTYPE
#ifdef W3KOKKOS_HAS_PR3
    ! W3ADATMD declares these under W3_PR3 only (w3adatmd.F90:520-525, :648-653).
    USE W3ADATMD, ONLY: NMX0, NMX1, NMX2, NMY0, NMY1, NMY2, NACT,      &
         NCENT, MAPX2, MAPY2, MAPAXY, MAPCXY, MAPTH2, MAPWN2
#endif
    IMPLICIT NONE
    INTEGER(C_INT)          :: IERR, COUNTS(8)
#ifdef W3KOKKOS_HAS_PR3
    !$OMP CRITICAL (WW_KOKKOS_WAVE)
    IERR = WW_WAVE_MAP3 ( NX, NY, NSEA, SIZE(MAPSF,1), NK, NTH, GTYPE,   &
         MAPSTA, MAPSF, MAPX2, MAPY2, MAPAXY, MAPCXY, MAPTH2, MAPWN2,   &
         COUNTS )
    !$OMP END CRITICAL (WW_KOKKOS_WAVE)
#else
    COUNTS = 0
    IERR = 5_C_INT
#endif
    CALL WAVE_CHECK ( 'W3MAP3', IERR )
#ifdef W3KOKKOS_HAS_PR3
    NMX0  = COUNTS(1)
    NMX1  = COUNTS(2)
    NMX2  = COUNTS(3)
    NMY0  = COUNTS(4)
    NMY1  = COUNTS(5)
    NMY2  = COUNTS(6)
    NACT  = COUNTS(7)
    NCENT = COUNTS(8)
#endif
  END SUBROUTINE W3KOKKOS_MAP3
  !/ ------------------------------------------------------------------- /
  !> W3MAPT (w3pro3md.F90) on Kokkos. MAPTRN is LOGICAL in WW3 and 0/1 in the
  !> shim; cells that are not sea points keep their value.
  SUBROUTINE W3KOKKOS_MAPT
    USE W3GDATMD, ONLY: NX, NY, NSEA, MAPSF
    USE W3ADATMD, ONLY: ATRNX, ATRNY
#ifdef W3KOKKOS_HAS_PR3
    USE W3ADATMD, ONLY: MAPTRN
#endif
    IMPLICIT NONE
    INTEGER(C_INT)              :: IERR
    INTEGER(C_INT), ALLOCATABLE :: TRN(:)
#ifdef W3KOKKOS_HAS_PR3
    ALLOCATE ( TRN(NY*NX) )
    TRN = MERGE ( 1_C_INT, 0_C_INT, MAPTRN(1:NY*NX) )
    !$OMP CRITICAL (WW_KOKKOS_WAVE)
    IERR = WW_WAVE_MAPT ( NSEA, SIZE(MAPSF,1), NY*NX, MAPSF, ATRNX,      &
         ATRNY, TRN )
    !$OMP END CRITICAL (WW_KOKKOS_WAVE)
    MAPTRN(1:NY*NX) = TRN /= 0_C_INT
    DEALLOCATE ( TRN )
#else
    IERR = 5_C_INT
#endif
    CALL WAVE_CHECK ( 'W3MAPT', IERR )
  END SUBROUTINE W3KOKKOS_MAPT
  !/ ------------------------------------------------------------------- /
  !> DISTAB (w3dispmd.F90) on Kokkos: rebuilds W3DISPMD's EWN1, ECG1, N1MAX and
  !> DSIE, which W3IOGR('READ') filled with the Fortran DISTAB before W3INIT
  !> could start Kokkos. Once per process, as W3IOGR's SAVE flag FLDISP does.
  SUBROUTINE W3KOKKOS_DISTAB
    USE W3DISPMD, ONLY: NAR1D, EWN1, ECG1, N1MAX, DSIE
    IMPLICIT NONE
    LOGICAL, SAVE           :: DONE = .FALSE.
    INTEGER(C_INT)          :: IERR
    IF ( DONE ) RETURN
    !$OMP CRITICAL (WW_KOKKOS_WAVE)
    IERR = WW_WAVE_DISTAB ( NAR1D, EWN1, ECG1, N1MAX, DSIE )
    !$OMP END CRITICAL (WW_KOKKOS_WAVE)
    CALL WAVE_CHECK ( 'DISTAB', IERR )
    DONE = .TRUE.
  END SUBROUTINE W3KOKKOS_DISTAB
#endif
  !/ ------------------------------------------------------------------- /
  !/
END MODULE W3KOKKOSMD

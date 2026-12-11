module params
!$$$  module documentation block
!
! module: params                       read namelist for EnKF from file
!                                      enkf.nml.
!
! prgmmr: whitaker         org: esrl/psd               date: 2009-02-23
!
! abstract: This module holds the namelist parameters (and some derived
! parameters) read in from enkf.nml (by the module subroutine
! read_namelist) on each MPI task.
!
! Public Subroutines:
!   read_namelist: initialize namelist parameter defaults, read namelist
!    (over-riding defaults for parameters supplied in namelist), compute
!    some derived parameters.  Sets logical variable params_initialized
!    to .true.
!   cleanup_namelist: deallocate memory allocated in read_namelist
!
! Public Variables: (see comments in subroutine read_namelist)
!
! Modules Used: mpisetup, constants, kinds
!
! program history log:
!   2009-02-23  Initial version.
!   2016-05-02  shlyaeva - Modification for reading state vector from table
!   2016-11-29  shlyaeva - added nhr_state (hours for state fields to
!                          calculate Hx; nhr_anal is for IAU)
!   2018-05-31  whitaker - added modelspace_vloc (for model-space localization using
!                          modulated ensembles), nobsl_max (for ob selection
!                          in LETKF and dfs_sort
!                          (for using DFS in LETKF ob selection).
!   2018-11-15  groff - Added ancillary parameters
!                       for EFSOI calculations
!   2019-03-20  CAPS(C. Tong) - added variables direct reflectivity DA capability
!
! attributes:
!   language: f95
!
!$$$

use mpisetup
use constants, only: rearth, deg2rad, init_constants, init_constants_derived
use kinds, only: r_single,i_kind
use radinfo, only: adp_anglebc,angord,use_edges,emiss_bc,newpc4pred

implicit none
private
public :: read_namelist,cleanup_namelist
!  nsats_rad: the total number of satellite data types to read.
!  sattypes_rad:  strings describing the satellite data type (which form part
!   of the diag* filename).
!  dsis:  strings corresponding to sattypes_rad which correspond to the names
!   in the NCEP global_satinfo file.
!  sattypes_oz :  strings describing the ozone satellite data type (which form
!   part of the diag* filename).
integer(i_kind), public, parameter :: nsatmax_rad = 200
integer(i_kind), public, parameter :: nsatmax_oz = 100
character(len=20), public, dimension(nsatmax_rad) ::sattypes_rad, dsis
character(len=20), public, dimension(nsatmax_oz) ::sattypes_oz
! EFSOI file type identifiers
integer(i_kind), public, parameter :: read_ensmean_forecast = 0
integer(i_kind), public, parameter :: read_analysis_mean = 1
integer(i_kind), public, parameter :: read_member_forecasts = 2
integer(i_kind), public, parameter :: read_verification = 3
! Analysis impact specific file type identifier
integer(i_kind), public, parameter :: read_member_analyses = 2
! forecast times for first-guess forecasts to be updated (in hours)
integer,dimension(7),public ::  nhr_anal  = (/6,-1,-1,-1,-1,-1,-1/)
integer,dimension(7),public ::  nhr_state = (/6,-1,-1,-1,-1,-1,-1/)
! forecast hour at middle of assimilation window
real(r_single),public :: fhr_assim=6.0
! character string version of nhr_anal with leading zeros.
character(len=2),dimension(7),public :: charfhr_anal
character(len=2),dimension(7),public :: charfhr_state
! prefix for background and analysis file names (mem### appended)
! For global, default is "sfg_"//datestring//"_fhr##_" and
! "sanl_"//datestring//"_fhr##_". If only one time level
! in background, default for analysis is "sanl_"//datestring//"_"
! For regional, default is "firstguess_fhr##." and
! "analysis_fhr##." If only one time level
! in background, default is "firstguess." and "analysis.".
character(len=120),dimension(7),public :: fgfileprefixes
character(len=120),dimension(7),public :: fgsfcfileprefixes
character(len=120),dimension(7),public :: statefileprefixes
character(len=120),dimension(7),public :: statesfcfileprefixes
character(len=120),dimension(7),public :: anlfileprefixes
character(len=120),dimension(7),public :: anlsfcfileprefixes
character(len=120),dimension(7),public :: incfileprefixes
character(len=120),dimension(7),public :: incsfcfileprefixes
! analysis date string (YYYYMMDDHH)
character(len=10), public ::  datestring
! Hour for datestring
integer(i_kind), public :: datehr, gdatehr
! analysis filename, needed for EFSOI calcs
character(len=100), public ::  andataname
! filesystem path to input files (first-guess, GSI diagnostic files).
character(len=500),public :: datapath
! if deterministic=.true., the deterministic square-root filter
! update is used.  If .false, a perturbed obs (stochastic) update
! is used.
logical, public :: deterministic, sortinc, pseudo_rh, &
                   varqc, huber, cliptracers, readin_localization
logical, public :: lupp
logical, public :: cnvw_option
integer(i_kind),public ::  iassim_order,nlevs,nanals,numiter,&
                           nlons,nlats,nbackgrounds,nstatefields,&
                           nanals_per_iotask, ntasks_io
integer(i_kind),public, allocatable, dimension(:) ::  nanal1,nanal2
integer(i_kind),public :: nsats_rad,nsats_oz,imp_physics
integer(i_kind),public :: eft
integer(i_kind),public :: tar_minlev,tar_maxlev
! random seed for perturbed obs (deterministic=.false.)
! if zero, system clock is used.  Also used when
! iassim_order=1 (random shuffling of obs for serial assimilation).
integer(i_kind),public :: iseed_perturbed_obs = 0
real(r_single),public ::  covinflatemax,covinflatemin,smoothparm,biasvar
real(r_single),public ::  corrlengthnh,corrlengthtr,corrlengthsh
real(r_single),public ::  obtimelnh,obtimeltr,obtimelsh
! factor for minimum allowed horiz cov length scale
! to apply for LETKF when corrlengthnh,tr,sh < 0 and nobsl_max > 0
real(r_single),public ::  mincorrlength_fact = 0.1
real(r_single),public ::  zhuberleft,zhuberright
real(r_single),public ::  lnsigcutoffnh,lnsigcutofftr,lnsigcutoffsh,&
               lnsigcutoffsatnh,lnsigcutoffsattr,lnsigcutoffsatsh,&
               lnsigcutoffpsnh,lnsigcutoffpstr,lnsigcutoffpssh
real(r_single),public ::  corrlengthfednh,corrlengthfedtr,corrlengthfedsh, &
               lnsigcutofffednh,lnsigcutofffedtr,lnsigcutofffedsh
real(r_single),public ::  corrlengthrdrnh,corrlengthrdrtr,corrlengthrdrsh, &
               lnsigcutoffrdrnh,lnsigcutoffrdrtr,lnsigcutoffrdrsh
real(r_single),public :: analpertwtnh,analpertwtsh,analpertwttr,sprd_tol,saterrfact
real(r_single),public :: analpertwtnh_rtpp,analpertwtsh_rtpp,analpertwttr_rtpp
real(r_single),public ::  paoverpb_thresh,latbound,delat,p5delat,delatinv
real(r_single),public ::  latboundpp,latboundpm,latboundmp,latboundmm
real(r_single),public :: wmoist,adrate
real(r_single),public :: tar_minlat,tar_maxlat,tar_minlon,tar_maxlon
real(r_single),public :: covl_minfact, covl_efold

real(r_single),public :: covinflatenh=0
real(r_single),public :: covinflatetr=0
real(r_single),public :: covinflatesh=0
real(r_single),public :: lnsigcovinfcutoff
! if npefiles=0, diag files are read (concatenated pe* files written by gsi)
! if npefiles>0, npefiles+1 pe* files read directly
! the pe* files are assumed to be located in <obspath>/gsitmp_mem###
! (<obspath>/gsitmp_ensmean for ensemble mean).
integer,public :: npefiles = 0
! for LETKF, max number of obs in local volume.
! default is -1, which means take all obs within
! specified localization radius.  if nobsl_max > 0,
! only the first nobsl_max closest obs within the
! localization radius will be used.
! Ignored if letkf_flag = .false.
! If dfs_sort=T, DFS is used instead of distance
! for ob selection.
integer,public :: nobsl_max = -1
! do model-space vertical localization
! if .true., eigenvectors of the localization
! matrix are read from a file called 'vlocal_eig.dat'
! (created by an external python utility).
logical,public :: modelspace_vloc=.false.
! use correlated obs errors
! (implies letkf_flag=T, modelspace_vloc=T and lobsdiag_forenkf=T)
! if T, extra fields read from diag file and innovation stats
! are in transformed space (R**{-1/2}).
logical,public :: use_correlated_oberrs=.false.
! number of eigenvectors of vertical localization
! used.  Zero if modelspace_vloc=.false., read from
! file 'vlocal_eig.dat' if modelspace_vloc=.true.
integer,public :: neigv = 0
real(r_double) :: vlocal_eval
real(r_double),public,dimension(:,:), allocatable :: vlocal_evecs
logical,public :: params_initialized = .true.
logical,public :: save_inflation = .false.
! use gain form of LETKF (reset to true if modelspace_vloc=T)
logical,public :: getkf = .false.
! turn on getkf inflation (when modelspace_vloc=T and
! letkf_flag=T, posterior variance inflated to match
! variance of modulated ensemble).
logical, public :: getkf_inflation=.false.
! use DEnKF approx to EnKF perturbation update.
! Implies getkf=T if letkf_flag=T
! See Sakov and Oke 2008 https://doi.org/10.1111/j.1600-0870.2007.00299.x
logical, public :: denkf=.false.
! do sat bias correction update.
logical,public :: lupd_satbiasc = .false.
! do ob space update with serial filter (only used if letkf_flag=.true.)
logical,public :: lupd_obspace_serial = .false.
! disable vertical localization for letkf
logical,public :: letkf_novlocal = .false.
! simple_partition=.false. does more sophisticated
! load balancing for ob space update.
logical,public :: simple_partition = .true.
logical,public :: reducedgrid = .false.
logical,public :: univaroz = .true.
logical,public :: regional = .false.
logical,public :: use_gfs_nemsio = .false.
logical,public :: use_gfs_ncio = .false.
logical,public :: arw = .false.
logical,public :: nmm = .true.
logical,public :: nmm_restart = .true.
logical,public :: nmmb = .false.
logical,public :: letkf_flag = .false.

! EFSOI ancillary flag to determine
! type of impact estimate/calculation
logical,public :: forecast_impact = .true.

! use brute force search in LETKF instead of kdtree
logical,public :: letkf_bruteforce_search=.false.
! additional flag for EnKF when using diagnostics from direct reflectivity DA capability
! this flag was set not to affect the other applications.
! this flag mainly affects in reading obs diagnostics and writing anlysis file
logical,public :: l_use_enkf_directZDA = .false.

! next two are no longer used, instead they are inferred from anavinfo
logical,public :: massbal_adjust = .false.
integer(i_kind),public :: nvars = -1

! sort obs in LETKF in order of decreasing DFS
logical,public :: dfs_sort = .false.

! if true generate additional input files
! required for EFSOI calculations
logical,public :: efsoi_cycling = .false.

! Ancillary flag, applied only for
! EFSOI calculation applications
logical,public :: efsoi_flag = .false.

logical,public :: write_spread_diag = .false.
! if true, use jacobian from GSI stored in diag file to compute
! ensemble perturbations in observation space.
logical,public :: lobsdiag_forenkf = .false.
! if true, use netcdf diag files, otherwise use binary diags
logical,public :: netcdf_diag = .false.

! use fv3 cubed-sphere tiled restart files
logical,public :: fv3_native = .false.
character(len=500),public :: fv3fixpath = ' '
integer(i_kind),public :: ntiles=6
integer(i_kind),public :: nx_res=0,ny_res=0
integer(i_kind),public :: fv3_io_layout_nx=1,fv3_io_layout_ny=1
logical,public ::l_pres_add_saved
logical,public ::l_fv3reg_filecombined =.true.  !=.true., the dynvar and tracer files  would be combined for enkf fv3_reg

! for parallel netCDF
logical, public :: paranc = .false.
logical, public :: nccompress = .false.

! for writing increments
logical,public :: write_fv3_incr = .false.
character(len=12),dimension(10),public :: incvars_to_zero='NONE' !just picking 10 arbitrarily
! write ensemble mean analysis (or analysis increment)
logical,public :: write_ensmean = .false.

! taper analysis ens perturbations at top of model (gfs only)
logical, public :: taperanalperts = .false.
real(r_kind), public :: taperanalperts_akbot = 500.0_r_kind
real(r_kind), public :: taperanalperts_aktop = -1.0_r_kind

! namelist variables added for local PF
logical,public         :: pf_flag = .false.
real(r_single),public  :: frac_neff  = 0.4
real(r_single),public  :: pf_alpha   = 0.5
real(r_single),public  :: pf_bwnorm  = 1.0
real(r_single),public  :: min_res  = 0.0
integer(i_kind),public :: pf_kddm = 0
integer(i_kind),public :: max_iter = 1
! print-only diagnostics of pf_update: per-pass timings (max/mean over tasks)
! and PFDIAG lines (beta, untempered Neff, residuals)
logical,public         :: pf_profile = .false.
logical,public         :: pf_diag = .false.
! S2 options (DART LPF numerics, see pf_tools.f90); the defaults reproduce v1.
! pf_beta_solver: 0 bisection (default), 1 safeguarded Newton (DART pf_regularization)
integer(i_kind),public :: pf_beta_solver = 0
! pf_minw: 0 off, 1 temper each ob's likelihood so its smallest
!   normalized weight is at least 1e-15/nanals (DART pf_regularization_minw;
!   default since 2026-12-11, the floor used by DART, JEDI, DAPyr, MATLAB)
integer(i_kind),public :: pf_minw = 1
! pf_resample: 0 deterministic systematic resampling sorted by hx (default),
!   1 random systematic resampling, survivors keep their index, duplicates
!   shuffled (DART pf_sample). pf_seed: offset of the random seed (seed =
!   analysis time + task + 100*pf_seed, set once per run).
integer(i_kind),public :: pf_resample = 0
integer(i_kind),public :: pf_seed = 0
! pf_sample_weights: weights the resampling at an ob (batch of co-located obs)
!   draws from: 0 the batch's own likelihood (default), 1 the tempered
!   accumulated obs-space weights of the ob including the batch's likelihood,
!   resampling only if their Neff < pf_resample_neff*nanals (DART assim_tools_mod.pf.f90 1360)
integer(i_kind),public :: pf_sample_weights = 0
! pf_skip_neff: an ob whose own likelihood has Neff > pf_skip_neff*nanals is
!   skipped in a tempering iteration (default 0.99); >= 1 turns the skip off
!   (DART never skips an ob's weights)
real(r_single),public  :: pf_skip_neff = 0.99
! pf_merge: how resampled and current particles are merged: 0 fit pf_nmoments
!   moments, 1 rank quantile mapping (DART pf_update_qm). pf_nmoments: 2 mean
!   and variance (with pf_merge = 0 the v1/CF2 algebra), 3 adds skewness,
!   4 adds kurtosis (Cornish-Fisher with reliability shrinkage, DART pf_update;
!   default since 2026-12-11, CF4 with pf_merge = 0).
!   pf_qm_moments (pf_merge = 1): 2 shift and scale to the posterior mean and
!   variance (default), 1 shift to the mean, 0 as mapped.
integer(i_kind),public :: pf_merge = 0
integer(i_kind),public :: pf_nmoments = 4
integer(i_kind),public :: pf_qm_moments = 2
! pf_abs_floors: .false. (default) the merges' (pf_tools pf_update and
!   pf_update_qm) zero-spread tests, variance floor and skewness/kurtosis gates
!   are relative to the variable's spread; .true. the absolute DART values
!   (variance floor 1e-12, i.e. a target std of at least 1e-6, gates 1e-5),
!   meant for O(1) variables: in GSI units they inflated ozone, stratospheric
!   humidity and cloud fields (std ~1e-10..1e-7) to std 1e-6 (gsi-lpf-v2..v5)
!   It also sets the v1/CF2 merge (pf_merge 0, pf_nmoments 2) rescale test in
!   pf.f90 (cf2_rescale): relative by default; .true. = the old absolute
!   epsilon, which skipped the rescale for q, ozone and cloud (spread collapse).
logical,public         :: pf_abs_floors = .false.
! pf_bounds: nonnegative tracers (q, oz, cw, ql, qi, qr, qs, qg) stay >= 0 in the LPF:
!   a merged particle < 0 takes its resampled particle; a KDDM-mapped value < 0 keeps
!   its pre-KDDM value (DART merge path, pf_merge /= 0 or pf_nmoments /= 2).
!   Reduces to the bootstrap PF (resampled particles only) without localization.
logical,public :: pf_bounds = .false.
! pf_bounds_mode (with pf_bounds): 1 a merged particle < 0 takes its resampled particle
!   (KDDM: keeps its pre-KDDM value); 2 mean-preserving: where any particle of a column is
!   < 0, clip at 0 and rescale the column by (pre-clip mean)/(clipped mean), so the mean
!   of the merge/KDDM output is kept (clip only if that mean is <= 0)
integer,public :: pf_bounds_mode = 1
! KDDM (pf_kddm 0 off, 1 extrapolated, 2 bounded). pf_kddm_all: 1 every
!   weighted variable (default), 0 only where the posterior leaves the prior
!   range (DART trigger). pf_kddm_dart: 0 the v1 routine (pf_kddm 1 only;
!   bandwidth factor 1 times the prior spread; pf_bwnorm ignored; default),
!   1 the DART routine (pf_tools pf_kddm_update: bandwidth pf_bwnorm times the
!   spread of the current particles). pf_kddm = 2 always uses the DART routine.
integer(i_kind),public :: pf_kddm_all = 1
integer(i_kind),public :: pf_kddm_dart = 0
! pf_obs_order: 0 quicksort on sum(obloc**2) (= 1 up to roundoff, so an
!   arbitrary order; default), 1 read-in order (stable). Skipped obs go last.
integer(i_kind),public :: pf_obs_order = 0
! pf_dump > 0: task 0 writes up to pf_dump weight/ensemble columns of the first
!   tempering iteration to pf_dump.bin (input of the offline unit checks of the
!   pf_tools routines); 0 off (default)
integer(i_kind),public :: pf_dump = 0
! pf_merge_unresampled: .true. (default, v1) an ob (batch of co-located obs)
!   whose particles are not resampled is still merged, with the identity
!   indices; .false. its merges are skipped and the nearby variables only
!   accumulate its weights (DART assim_tools_mod.pf.f90 1995, 2219)
logical,public         :: pf_merge_unresampled = .true.
! pf_bin_rho > 0: merge-only bins of nearby obs (DART pf_make_bins). In loop
!   order an ob joins the first bin whose centroid has localization coefficient
!   (horizontal x vertical x time tapers, each with the smaller of the ob's and
!   the bin's scales) >= pf_bin_rho with it, else starts a new bin. Every ob
!   still accumulates its own localized weights; a bin of several obs is
!   resampled and merged once, after its last ob, localized about its centroid,
!   with indices drawn from the tempered weights of its most central ob.
!   Replaces the co-located batching. Requires pf_sample_weights = 1. 0 = off
!   (default); 1 bins only co-located obs (same position, log-p and time).
real(r_single),public  :: pf_bin_rho = 0.0
! pf_bin_sametype: .true. bins only obs of the same obtype (for obs types with
!   their own vertical localization later); .false. (default) any obs (but
!   with univaroz ozone obs only with ozone obs)
logical,public         :: pf_bin_sametype = .false.
! pf_resample_neff: an ob (or a bin / batch of several obs) is resampled only
!   if the Neff of its sampling weights is below pf_resample_neff * nanals
!   (pf_sample_weights = 1: its tempered accumulated weights; 0: the batch
!   likelihood, before 2026-12-11 a hard-coded 0.99). DART pf_resample_neff,
!   DART commit bdf34823e. Default 1.0 (since 2026-12-11, as DART and JEDI) =
!   always, unless the weights are uniform up to roundoff. Obs with no
!   tempering left (beta_y = 0) are never resampled or merged.
real(r_double),public  :: pf_resample_neff = 1.0_r_double
! pf_vloc_mode: vertical localization of radiances in the LPF.
!   0 (default): GC in log-p about the peak of the weighting function
!     (Press_Max_Weight_Function), cutoff lnsigcutoffsat*, as before.
!   1: banded support (the DART support rule with a band about the peak): an
!     assimilated radiance with half-width h > 0 has the vertical factor 1 for
!     |dlnp| <= h and taper((|dlnp| - h)/lnsigl) outside (lnsigl from
!     lnsigcutoffsat*, so the factor reaches 0 at h + lnsigl), for the state,
!     and for obs priors with the target's half-width added (an ob prior
!     depends on the levels of its own band); bin merges use the band of the
!     bin's channel. Such radiances are binned only with obs of the same
!     channel (satinfo row: same sensor, platform and channel); the bin
!     acceptance coefficient is the one of mode 0 (the band does not change
!     how much two shifted copies of the localization differ). Conventional
!     and ozone obs (h = 0) are unchanged. Requires pf_bin_rho > 0.
integer(i_kind),public :: pf_vloc_mode = 0
! pf_vloc_sensors / pf_vloc_halfwidth: the half-width h (in ln p, i.e. scale
!   heights) of the radiances of each sensor family, matched with the obtype up
!   to its first '_' (e.g. 'amsua' for amsua_n19, 'iasi' for
!   iasi_metop-b, 'avhrr3' for avhrr3_n19 (the obtype of AVHRR), 'cris-fsr' for
!   cris-fsr_n20; the PFVLOC log lines list the families); radiances of other families
!   get pf_vloc_halfwidth_default. Used with pf_vloc_mode = 1 only.
integer(i_kind),parameter,public :: pf_vloc_maxsens = 40
character(len=20),public :: pf_vloc_sensors(pf_vloc_maxsens) = ''
real(r_single),public    :: pf_vloc_halfwidth(pf_vloc_maxsens) = 0.0
real(r_single),public    :: pf_vloc_halfwidth_default = 0.0
! pf_vloc_bin: which obs a banded radiance (h > 0) may share a bin with.
!   0 (default): only obs of the same channel (satinfo row: sensor, platform
!     and channel), the analogue of DART's rule for obs types with a table.
!   1: any radiance of the same sensor family (same band half-width, all
!     platforms and channels); the acceptance coefficient (vertical: GC of the
!     peak distance) then keeps only channels whose bands nearly coincide, so
!     members' localizations still differ from the centroid's by at most what
!     pf_bin_rho allows. Far fewer single-ob merges (cheaper).
integer(i_kind),public :: pf_vloc_bin = 0

namelist /nam_enkf/datestring,datapath,iassim_order,nvars,&
                   covinflatemax,covinflatemin,deterministic,sortinc,&
                   mincorrlength_fact,corrlengthnh,corrlengthtr,corrlengthsh,&
                   varqc,huber,nlons,nlats,smoothparm,&
                   readin_localization, zhuberleft,zhuberright,&
                   obtimelnh,obtimeltr,obtimelsh,reducedgrid,&
                   lnsigcutoffnh,lnsigcutofftr,lnsigcutoffsh,&
                   lnsigcutoffsatnh,lnsigcutoffsattr,lnsigcutoffsatsh,&
                   lnsigcutoffpsnh,lnsigcutoffpstr,lnsigcutoffpssh,&
                   corrlengthfednh,corrlengthfedsh,corrlengthfedtr,&
                   lnsigcutofffednh,lnsigcutofffedsh,lnsigcutofffedtr,&
                   fgfileprefixes,fgsfcfileprefixes,anlfileprefixes, &
                   anlsfcfileprefixes,incfileprefixes,incsfcfileprefixes,&
                   statefileprefixes,statesfcfileprefixes, &
                   covl_minfact,covl_efold,lupd_obspace_serial,letkf_novlocal,&
                   analpertwtnh,analpertwtsh,analpertwttr,sprd_tol,&
                   analpertwtnh_rtpp,analpertwtsh_rtpp,analpertwttr_rtpp,&
                   nlevs,nanals,saterrfact,univaroz,regional,use_gfs_nemsio,use_gfs_ncio,&
                   paoverpb_thresh,latbound,delat,pseudo_rh,numiter,biasvar,&
                   lupd_satbiasc,cliptracers,simple_partition,adp_anglebc,angord,&
                   newpc4pred,nmmb,nhr_anal,nhr_state, fhr_assim,nbackgrounds,nstatefields, &
                   save_inflation,nobsl_max,lobsdiag_forenkf,netcdf_diag,forecast_impact,&
                   letkf_flag,massbal_adjust,use_edges,emiss_bc,iseed_perturbed_obs,npefiles,&
                   getkf,getkf_inflation,denkf,modelspace_vloc,dfs_sort,write_spread_diag,&
                   covinflatenh,covinflatesh,covinflatetr,lnsigcovinfcutoff,letkf_bruteforce_search,&
                   efsoi_cycling,efsoi_flag,imp_physics,lupp,cnvw_option,use_correlated_oberrs,&
                   eft,wmoist,adrate,andataname,&
                   gdatehr,datehr,&
                   tar_minlat,tar_maxlat,tar_minlon,tar_maxlon,tar_minlev,tar_maxlev,&
                   fv3_native, paranc, nccompress, write_fv3_incr,incvars_to_zero,write_ensmean, &
                   corrlengthrdrnh,corrlengthrdrsh,corrlengthrdrtr,&
                   lnsigcutoffrdrnh,lnsigcutoffrdrsh,lnsigcutoffrdrtr,&
                   l_use_enkf_directZDA,taperanalperts,taperanalperts_akbot,taperanalperts_aktop
namelist /nam_wrf/arw,nmm,nmm_restart
namelist /nam_fv3/fv3fixpath,nx_res,ny_res,ntiles,l_pres_add_saved,l_fv3reg_filecombined, &
                  fv3_io_layout_nx,fv3_io_layout_ny
namelist /satobs_enkf/sattypes_rad,dsis
namelist /ozobs_enkf/sattypes_oz

! local_pf namelist
namelist /local_pf/pf_flag,frac_neff,pf_alpha,pf_kddm,pf_bwnorm,min_res,max_iter,&
                   pf_profile,pf_diag,pf_beta_solver,pf_minw,&
                   pf_resample,pf_seed,pf_sample_weights,pf_skip_neff,&
                   pf_merge,pf_nmoments,pf_qm_moments,pf_kddm_all,pf_kddm_dart,pf_abs_floors,pf_bounds,pf_bounds_mode,&
                   pf_obs_order,pf_dump,pf_merge_unresampled,pf_bin_rho,pf_bin_sametype,&
                   pf_resample_neff,pf_vloc_mode,pf_vloc_sensors,pf_vloc_halfwidth,&
                   pf_vloc_halfwidth_default,pf_vloc_bin

contains

subroutine read_namelist()
integer i,j,nb,np
logical fexist
real(r_single) modelspace_vloc_cutoff, modelspace_vloc_thresh
! have all processes read namelist from file enkf.nml

! defaults
! time (analysis time YYYYMMDDHH)
datestring = "0000000000" ! if 0000000000 will not be used.
! default analysis hour
datehr = 00
! Initial hour for background forecasts
gdatehr = 00
! corrlength (length for horizontal localization in km)
! this corresponding GSI parameter is s_ens_h.
! corrlength is the distance at which the Gaspari-Cohn
! polynomial goes to zero.  s_ens_h is the scale of a
! Gaussian exp(-0.5*(r/L)**2) so
! corrlength ~ sqrt(2/0.15)*s_ens_h
corrlengthnh = 2800_r_single
corrlengthtr = 2800_r_single
corrlengthsh = 2800_r_single
! corrlength for radar (length for horizontal localization in km)
corrlengthrdrnh = 10
corrlengthrdrtr = 10
corrlengthrdrsh = 10
! corrlength (km) for GLM flash extent density
corrlengthfednh = 30_r_single
corrlengthfedtr = 30_r_single
corrlengthfedsh = 30_r_single
! read in localization length scales from an external file.
readin_localization = .false.
! min and max inflation.
covinflatemin = 1.0_r_single
covinflatemax = 1.e30_r_single
! lnsigcutoff (length for vertical localization in ln(p))
! **these are ignored if modelspace_vloc=.true.**
! this corresponding GSI parameter is -s_ens_v (if s_ens_v<0)
! lnsigcutoff is the distance at which the Gaspari-Cohn
! polynomial goes to zero.  s_ens_v is the scale of a
! Gaussian exp(-(r/L)**2) so
! lnsigcutoff ~ s_ens_v/sqrt(0.15)
lnsigcutoffnh = 2._r_single
lnsigcutofftr = 2._r_single
lnsigcutoffsh = 2._r_single
lnsigcutoffsatnh = -999._r_single ! value for satellite radiances
lnsigcutoffsattr = -999._r_single ! value for satellite radiances
lnsigcutoffsatsh = -999._r_single ! value for satellite radiances
lnsigcutoffpsnh = -999._r_single  ! value for surface pressure
lnsigcutoffpstr = -999._r_single  ! value for surface pressure
lnsigcutoffpssh = -999._r_single  ! value for surface pressure
lnsigcutoffrdrnh = 0.2_r_single  ! value for radar
lnsigcutoffrdrtr = 0.2_r_single  ! value for radar
lnsigcutoffrdrsh = 0.2_r_single  ! value for radar
lnsigcutofffednh = 2._r_single    ! value for GLM flash extent density
lnsigcutofffedtr = 2._r_single    ! value for GLM flash extent density 
lnsigcutofffedsh = 2._r_single    ! value for GLM flash extent density
! ob time localization
obtimelnh = 1.e10_r_single
obtimeltr = 1.e10_r_single
obtimelsh = 1.e10_r_single
! min localization reduction factor for adaptive localization
! based on HPaHt/HPbHT. Default (1.0) means no adaptive localization.
! 0.25 means minimum localization is 0.25*corrlength(nh,tr,sh).
covl_minfact = 1.0_r_single
! efolding distance for adapative localization.
! Localization reduction factor is 1. - exp( -((1.-paoverpb)/covl_efold) )
! When 1-pavoerpb=1-HPaHt/HPbHt=cov_efold localization scales reduced by
! factor of 1-1/e ~ 0.632. When paoverpb==>1, localization scales go to zero.
! When paoverpb==>1, localization scales not reduced.
covl_efold = 1.e-10_r_single
! path to data directory
datapath = " " ! mandatory
! tolerance for background check.
! obs are not used if they are more than sqrt(S+R) from mean,
! where S is ensemble variance and R is observation error variance.
sprd_tol = 9.9e31_r_single
! definition of tropics and mid-latitudes (for inflation).
latbound = 25._r_single ! this is where the tropics start
delat = 10._r_single    ! width of transition zone.
! RTPS inflation coefficients.
analpertwtnh = 0.0_r_single ! no inflation (1 means inflate all the way back to prior spread)
analpertwtsh = 0.0_r_single
analpertwttr = 0.0_r_single
! RTPP inflation coefficients.
analpertwtnh_rtpp = 0.0_r_single ! no inflation (1 means inflate all the way back to prior perturbation)
analpertwtsh_rtpp = 0.0_r_single
analpertwttr_rtpp = 0.0_r_single
! lnsigcovinfcutoff (length for vertical taper in inflation in ln(sigma))
lnsigcovinfcutoff = 1.0e30_r_single
! if ob space posterior variance divided by prior variance
! less than this value, ob is skipped during serial processing.
paoverpb_thresh = 1.0_r_single! don't skip any obs
! set to to 0 for the order they are read in, 1 for random order, or 2 for
! order of predicted posterior variance reduction (based on prior)
iassim_order = 0
! use 'pseudo-rh' analysis variable, as in GSI.
pseudo_rh = .false.
! if deterministic is true, use LETKF/EnSRF w/o perturbed obs.
! if false, use perturbed obs EnKF/LETKF.
deterministic = .true.
! if deterministic is false, re-order obs to minimize regression erros
! as described in Anderson (2003) (only used for serial filter).
sortinc = .true.
! type of GFS microphyics.
! 99: Zhao-Carr, 11: GFDL
imp_physics = 99
! lupp, if true output extra variables (deprecated, does not do anything)
lupp = .false.
! these are all mandatory.
! nlons and nlats are # of lons and lats
nlons = 0
nlats = 0
! total number of levels
nlevs = 0
! number of ensemble members
nanals = 0
! nvars is numer of 3d variables to update.
! for hydrostatic models, typically 5 (u,v,T,q,ozone).
nvars = 5
! background error variance for rad bias coeffs  (used in radbias.f90)
! default is (old) GSI value.
! if negative, bias coeff error variace is set to -biasvar/N, where
! N is number of obs per instrument/channel.
! if newpc4pred is .true., biasvar is not used - the estimated
! analysis error variance from the previous cycle is used instead
! (same as in the GSI).
biasvar = 0.1_r_single
! Evaluation FT for EFSOI
eft = 24
! Weigt for moist total energy norm (0 when dry total energy)
! applied in EFSOI calculation
wmoist = 0.0_r_single
! Advection coefficient for localization function
adrate = 0.0_r_single
! Name of analysis file at EFSOI evaluation time
andataname=''
! Target area for observation impact computation
tar_minlat = -90.0_r_single
tar_maxlat = 90.0_r_single
tar_minlon = 0.0_r_single
tar_maxlon = 360.0_r_single
tar_minlev = 0
tar_maxlev = 0

! factor to multiply sat radiance errors.
saterrfact = 1._r_single
! number of times to iterate state/bias correction update.
! (numiter = 1 means no iteration, but update done in both observation and model
! space)
! (for LETKF, numiter = 0 shuts off update in observation space)
numiter = 1

! varqc parameters
varqc = .false.
huber = .false. ! use huber norm instead of "flat-tail"
zhuberleft=1.e30_r_single
zhuberright=1.e30_r_single
! smoothing paramater for inflation (-1 for no smoothing)
smoothparm = -1
! if true, tracers are clipped to zero when read in, and just
! before they are written out.
cliptracers = .true.

! Initialize satellite files to ' '
sattypes_rad=' '
sattypes_oz=' '
dsis=' '

! Initialize first-guess and analysis file name prefixes.
! (blank means use default names)
fgfileprefixes = ''; anlfileprefixes=''; statefileprefixes=''
anlsfcfileprefixes=''; fgsfcfileprefixes = ''; statesfcfileprefixes=''
incfileprefixes = ''; incsfcfileprefixes = ''

! option for including convective clouds in the all-sky
cnvw_option=.false.

l_pres_add_saved=.true.

! read from namelist file, doesn't seem to work from stdin with mpich
open(912,file='enkf.nml',form="formatted")
read(912,nam_enkf)
read(912,satobs_enkf)
read(912,ozobs_enkf)
read(912,local_pf)
if (regional) then
  read(912,nam_wrf)
endif
if (fv3_native) then
  read(912,nam_fv3)
  nlons = nx_res; nlats = ny_res ! (total number of pts = ntiles*res*res)
endif
close(912)

! find number of satellite files
nsats_rad=0
do i=1,nsatmax_rad
  if(sattypes_rad(i) == ' ') cycle
  nsats_rad=nsats_rad+1
end do
if(nproc == 0)write(6,*) 'number of satellite radiance files used',nsats_rad

! find number of satellite files
nsats_oz=0
do i=1,nsatmax_oz
  if(sattypes_oz(i) == ' ') cycle
  nsats_oz=nsats_oz+1
end do
if(nproc == 0)write(6,*) 'number of satellite ozone files used',nsats_oz


! default value of vertical localization for sat radiances
! and surface pressure should be same as other data.
if (lnsigcutoffsatnh < 0._r_single) lnsigcutoffsatnh = lnsigcutoffnh
if (lnsigcutoffsattr < 0._r_single) lnsigcutoffsattr = lnsigcutofftr
if (lnsigcutoffsatsh < 0._r_single) lnsigcutoffsatsh = lnsigcutoffsh
if (lnsigcutoffpsnh < 0._r_single) lnsigcutoffpsnh = lnsigcutoffnh
if (lnsigcutoffpstr < 0._r_single) lnsigcutoffpstr = lnsigcutofftr
if (lnsigcutoffpssh < 0._r_single) lnsigcutoffpssh = lnsigcutoffsh
p5delat=0.5_r_single*delat
latboundpp=latbound+p5delat
latboundpm=latbound-p5delat
latboundmp=-latbound+p5delat
latboundmm=-latbound-p5delat
delatinv=1.0_r_single/delat

! if modelspace_vloc, use modulated ensemble to compute Kalman gain (but use
! this gain to update only original ensemble).
if (modelspace_vloc) then
  ! read in eigenvalues/vectors of vertical localization matrix on all tasks
  ! (text file vlocal_eig.dat must exist)
  inquire(file='vlocal_eig.dat',exist=fexist)
  if ( fexist ) then
     open(7,file='vlocal_eig.dat',status="old",action="read")
  else
     if (nproc .eq. 0) print *, 'error: vlocal_eig.dat does not exist'
     call stop2(19)
  endif
  read(7,*) neigv,modelspace_vloc_thresh,modelspace_vloc_cutoff
  if (neigv < 1) then
     if (nproc .eq. 0) print *, 'error: neigv must be greater than zero'
     call stop2(19)
  endif
  allocate(vlocal_evecs(neigv,nlevs+1))
  if (nproc .eq. 0) then
     print *,'model-space vertical localization enabled'
     print *,'lnsigcutoff* values read from namelist ignored!'
     print *,'neigv = ',neigv
     print *,'vertical localization cutoff distance (lnp units) =',&
            modelspace_vloc_cutoff
     print *,'eigenvector truncation threshold = ',modelspace_vloc_thresh
     print *,'vertical localization eigenvalues'
  endif
  do i = 1,neigv
     read(7,*) vlocal_eval
     if (nproc .eq. 0) print *,i,vlocal_eval
     do j = 1,nlevs
        read(7,*) vlocal_evecs(i,j)
     enddo
     ! nlevs+1 same as level 1 (2d variables treated as surface)
     vlocal_evecs(i,nlevs+1) = vlocal_evecs(i,1)
  enddo
  close(7)
  if (.not. lobsdiag_forenkf) then
    if (nproc .eq. 0) then
       print *,'lobsdiag_forenkf must be true if modelspace_vloc==.true.'
    endif
    call stop2(19)
  endif
  if (letkf_flag .and. .not. letkf_novlocal) then
     if (nproc .eq. 0) print *,"modelspace_vloc=T and letkf_flag=T, re-setting letkf_novlocal to T"
     letkf_novlocal = .true.
  endif
  if (letkf_flag .and. .not. getkf) then
     if (nproc .eq. 0) print *,"modelspace_vloc=T and getkf=F, re-setting getkf to T"
     getkf = .true.
  endif
  ! set vertical localization parameters to very large values
  ! (turns vertical localization off for serial filter)
  lnsigcutoffnh = 1.e30_r_single
  lnsigcutoffsh = 1.e30_r_single
  lnsigcutofftr = 1.e30_r_single
  lnsigcutoffsatnh = 1.e30_r_single
  lnsigcutoffsatsh = 1.e30_r_single
  lnsigcutoffsattr = 1.e30_r_single
  lnsigcutoffpsnh = 1.e30_r_single
  lnsigcutoffpssh = 1.e30_r_single
  lnsigcutoffpstr = 1.e30_r_single
endif

if (nanals <= numproc) then
   ! one ensemble member read in on each of first nanals tasks.
   ntasks_io = nanals
   nanals_per_iotask = 1
   allocate(nanal1(0:ntasks_io-1),nanal2(0:ntasks_io-1))
   do np=0,ntasks_io-1
      nanal1(np) = np+1
      nanal2(np) = np+1
   enddo
else
   ! set paranc to false
   if (nproc .eq. 0) print *,"nanals > numproc; forcing paranc=F"
   paranc = .false.
   if(fv3_io_layout_nx > 1 .or. fv3_io_layout_ny >1 ) then
     if (nproc .eq. 0) print *,"paranc=.T. is needed to deal with subdomain restart files for ,stop"
     call stop2(19)
   endif  
   nanals_per_iotask = 1
   do
      ntasks_io = nanals/nanals_per_iotask
      if (ntasks_io <= numproc .and. mod(nanals,nanals_per_iotask) .eq. 0) then
         exit
      else
         nanals_per_iotask = nanals_per_iotask + 1
      end if
   end do
   allocate(nanal1(0:ntasks_io-1),nanal2(0:ntasks_io-1))
   do np=0,ntasks_io-1
      nanal1(np) = 1 + np*nanals_per_iotask
      nanal2(np) = (np+1)*nanals_per_iotask
   enddo
endif

! have to do ob space update for serial filter (not for LETKF).
if ((.not. letkf_flag .or. lupd_obspace_serial) .and. numiter < 1) numiter = 1

if (nproc == 0) then

   print *,'namelist parameters:'
   print *,'--------------------'
   write(6,nam_enkf)
   write(6,nam_fv3)
   print *,'--------------------'

! check for mandatory namelist variables

   if (nlons == 0 .or. nlats == 0 .or. nlevs == 0 .or. nanals == 0) then
      print *,'must specify nlons,nlats,nlevs,nanals in namelist'
      print *,nlons,nlats,nlevs,nanals
      call stop2(19)
   end if
   if (numproc .lt. ntasks_io) then
      print *,'total number of mpi tasks must be >= ntasks_io'
      print *,'tasks, nanals, ntasks_io = ',numproc,nanals,ntasks_io
      call stop2(19)
   endif
   print *,'ntasks_io = ',ntasks_io
   print *,'nanals_per_iotask = ',nanals_per_iotask
   !do np=0,ntasks_io-1
   !   print *,'task,nanal1,nanal2',np+1,nanal1(np),nanal2(np)
   !enddo
   if (trim(datapath) == '') then
      print *,'need to specify datapath in namelist!'
      call stop2(19)
   end if
   if(regional .and. .not. arw .and. .not. nmm .and. .not. nmmb) then
      print *, 'must select either arw, nmm or nmmb regional dynamical core'
      call stop2(19)
   endif
   if (fv3_native .and. (trim(fv3fixpath) == '' .or. nx_res == 0 .or. ny_res == 0 )) then
      print *, 'must specify nx_res,ny_res and fv3fixpath when fv3_native is true'
      call stop2(19)
   endif
   if (pf_flag .and. pf_bin_rho > 0.0 .and. pf_sample_weights /= 1) then
     print *,'pf_bin_rho > 0 requires pf_sample_weights = 1 (bin resampling'// &
             ' uses the tempered accumulated weights of the most central ob)'
     call stop2(19)
   end if
   if (pf_flag .and. pf_vloc_mode /= 0) then
     if (pf_vloc_mode /= 1) then
       print *,'pf_vloc_mode must be 0 (GC about the peak) or 1 (banded support)'
       call stop2(19)
     end if
     if (pf_bin_rho <= 0.0) then
       print *,'pf_vloc_mode = 1 requires pf_bin_rho > 0 (the co-located batching'// &
               ' would localize all channels of a footprint with one band)'
       call stop2(19)
     end if
     if (modelspace_vloc) then
       print *,'pf_vloc_mode = 1 needs the ob-space vertical localization (modelspace_vloc = F)'
       call stop2(19)
     end if
     if (pf_vloc_bin /= 0 .and. pf_vloc_bin /= 1) then
       print *,'pf_vloc_bin must be 0 (same channel) or 1 (same sensor family)'
       call stop2(19)
     end if
     if (any(pf_vloc_halfwidth < 0.0) .or. pf_vloc_halfwidth_default < 0.0) then
       print *,'pf_vloc_halfwidth and pf_vloc_halfwidth_default must be >= 0'
       call stop2(19)
     end if
   end if
   if (letkf_flag .and. univaroz) then
     print *,'univaroz is not supported in LETKF!'
     call stop2(19)
   end if
   if (letkf_flag .and. .not. getkf .and. denkf) then
     print *,'denkf only works when letkf_flag=T *and* getkf=T'
     call stop2(19)
   end if
   if (lupd_satbiasc .and. letkf_flag) then
     print *,'lupd_satbiasc not supported with LETKF'
     call stop2(19)
   endif
   if (use_correlated_oberrs .and. .not. netcdf_diag) then
     print *,'use_correlated_oberrs only works with netcdf_diag'
     call stop2(19)
   endif
   if (use_correlated_oberrs .and. .not. letkf_novlocal) then
     print *,'use_correlated_oberrs implies modelspace_vloc,lobsdiag_forenkf=T'
     call stop2(19)
   endif
   if (use_correlated_oberrs .and. .not. lobsdiag_forenkf) then
     print *,'use_correlated_oberrs implies letkf_flag,modelspace_vloc,lobsdiag_forenkf=T'
     call stop2(19)
   endif
   if ((obtimelnh < 1.e10 .or. obtimeltr < 1.e10 .or. obtimelsh < 1.e10) .and. &
       letkf_flag) then
     print *,'warning: no time localization in LETKF!'
   endif


   print *, trim(adjustl(datapath))
   if (datestring .ne. '0000000000') print *, 'analysis time ',datestring
   if (neigv > 0) then
      print *,nanals,' (unmodulated) members'
      print *,neigv,' eigenvectors for vertical localization'
      print *,nanals*neigv,' modulated ensemble members'
   else
      print *,nanals,' members'
   endif

! check for deprecated namelist variables
   if (nvars > 0 .or. massbal_adjust) then
      print *,'WARNING: nvars and massbal_adjust are no longer used!'
      print *,'They are inferred from the anavinfo file instead.'
   endif

end if

! background forecast time for analysis
nbackgrounds=0
do while (nhr_anal(nbackgrounds+1) > 0)
   write(charfhr_anal(nbackgrounds+1),'(i2.2)') nhr_anal(nbackgrounds+1)
   if (trim(fgfileprefixes(nbackgrounds+1)) .eq. "") then
     ! default first-guess file prefix
     if (regional) then
      if (nbackgrounds > 1) then
        fgfileprefixes(nbackgrounds+1)="firstguess_fhr"//charfhr_anal(nbackgrounds+1)//"."
      else
        fgfileprefixes(nbackgrounds+1)="firstguess."
      endif
     else  ! global
      fgfileprefixes(nbackgrounds+1)="sfg_"//datestring//"_fhr"//charfhr_anal(nbackgrounds+1)//"_"
     endif
   endif
   if (trim(fgsfcfileprefixes(nbackgrounds+1)) .eq. "") then
      fgsfcfileprefixes(nbackgrounds+1)="bfg_"//datestring//"_fhr"//charfhr_anal(nbackgrounds+1)//"_"
   end if
   nbackgrounds = nbackgrounds+1
end do

! state fields
nstatefields=0
do while (nhr_state(nstatefields+1) > 0)
   write(charfhr_state(nstatefields+1),'(i2.2)') nhr_state(nstatefields+1)
   if (trim(statefileprefixes(nstatefields+1)) .eq. "") then
     ! default first-guess file prefix
     if (regional) then
      if (nstatefields > 1) then
        statefileprefixes(nstatefields+1)="firstguess_fhr"//charfhr_state(nstatefields+1)//"."
      else
        statefileprefixes(nstatefields+1)="firstguess."
      endif
     else  ! global
      statefileprefixes(nstatefields+1)="sfg_"//datestring//"_fhr"//charfhr_state(nstatefields+1)//"_"
     endif
   endif
   if (trim(statesfcfileprefixes(nstatefields+1)) .eq. "") then
      statesfcfileprefixes(nstatefields+1)="bfg_"//datestring//"_fhr"//charfhr_state(nstatefields+1)//"_"
   end if
   nstatefields = nstatefields+1
end do

do nb=1,nbackgrounds
   if (trim(anlfileprefixes(nb)) .eq. "") then
     ! default analysis file prefix
     if (regional) then
      if (nbackgrounds > 1) then
        anlfileprefixes(nb)="analysis_fhr"//charfhr_anal(nb)//"."
      else
        anlfileprefixes(nb)="analysis."
      endif
     else ! global
!      if (nbackgrounds > 1) then
        anlfileprefixes(nb)="sanl_"//datestring//"_fhr"//charfhr_anal(nb)//"_"
        incfileprefixes(nb)="incr_"//datestring//"_fhr"//charfhr_anal(nb)//"_"
!      else
!        anlfileprefixes(nb)="sanl_"//datestring//"_"
!      endif
     endif
   endif
   if (trim(anlsfcfileprefixes(nb)) .eq. "") then
     ! default analysis file prefix
     if (regional) then
      if (nbackgrounds > 1) then
        anlsfcfileprefixes(nb)="sfc_analysis_fhr"//charfhr_anal(nb)//"."
      else
        anlsfcfileprefixes(nb)="sfc_analysis."
      endif
     else ! global
!      if (nbackgrounds > 1) then
        anlsfcfileprefixes(nb)="banl_"//datestring//"_fhr"//charfhr_anal(nb)//"_"
        incsfcfileprefixes(nb)="sfcincr_"//datestring//"_fhr"//charfhr_anal(nb)//"_"
!      else
!        anlfileprefixes(nb)="sanl_"//datestring//"_"
!      endif
     endif
   endif
enddo

if (nproc .eq. 0) then
  print *,'number of background forecast times to be used for H(x) = ',nstatefields
  print *,'first-guess forecast hours for observation operator = ',&
  charfhr_state(1:nstatefields)
endif

if (nproc .eq. 0) then
  print *,'number of background forecast times to be updated = ',nbackgrounds
  print *,'first-guess forecast hours for analysis = ',&
  charfhr_anal(1:nbackgrounds)
endif

call init_constants(.false.) ! initialize constants.
call init_constants_derived()

if (nproc == 0) then
    if (analpertwtnh > 0) then
       print *,'using multiplicative inflation based on Pa/Pb'
    else if (analpertwtnh < 0) then
       print *,'using relaxation-to-prior inflation'
    else
       print *,'no inflation'
    endif
end if

! rescale covariance localization length
corrlengthnh = corrlengthnh * 1.e3_r_single/rearth
corrlengthtr = corrlengthtr * 1.e3_r_single/rearth
corrlengthsh = corrlengthsh * 1.e3_r_single/rearth
! rescale covariance localization length for radar observations
! note:(1) in namelist, the length is in unit of kilometer;
!      (2) here it is converted to be in unit of meter,
!      (3) then, it is re-scaled by radius of earth
!          (actually it is non-dimensionalized).
corrlengthrdrnh = corrlengthrdrnh * 1.e3_r_single/rearth
corrlengthrdrtr = corrlengthrdrtr * 1.e3_r_single/rearth
corrlengthrdrsh = corrlengthrdrsh * 1.e3_r_single/rearth
! rescale covariance localization length for GLM FED
corrlengthfednh = corrlengthfednh * 1.e3_r_single/rearth
corrlengthfedtr = corrlengthfedtr * 1.e3_r_single/rearth
corrlengthfedsh = corrlengthfedsh * 1.e3_r_single/rearth

! convert targe area boundary into radians
tar_minlat = tar_minlat * deg2rad
tar_maxlat = tar_maxlat * deg2rad
tar_minlon = tar_minlon * deg2rad
tar_maxlon = tar_maxlon * deg2rad

! use default vertical levels
tar_maxlev = min(nlevs,tar_maxlev)
if(tar_minlev < 1 .or. tar_maxlev < 1 .or. tar_maxlev < tar_minlev) then
   tar_minlev = 1
   tar_maxlev = nlevs
end if

! this var is .false. until this routine is called.
params_initialized = .true.

! reset lupd_obspace_serial to false if letkf not requested.
if (.not. letkf_flag .and. lupd_obspace_serial) then
  lupd_obspace_serial = .false.
  if (nproc == 0) then
   print *,'setting lupd_obspace_serial to .false., since letkf_flag is .false.'
  endif
endif

! set lupd_obspace_serial to .true. if letkf_flag is true
! and numiter > 0.
if (letkf_flag .and. .not. lupd_obspace_serial .and. numiter > 0) then
  lupd_obspace_serial = .true.
  if (nproc == 0) then
   print *,'setting lupd_obspace_serial to .true., since letkf_flag is .true. and numiter > 0'
  endif
endif

if (datapath(len_trim(datapath):len_trim(datapath)) .ne. '/') then
   ! add trailing slash if needed
   if (nproc .eq. 0) print *,'adding trailing slash to datapath..'
   datapath = trim(datapath)//'/'
endif

end subroutine read_namelist

subroutine cleanup_namelist
 if (allocated(nanal1)) deallocate(nanal1)
 if (allocated(nanal2)) deallocate(nanal2)
 if (allocated(vlocal_evecs)) deallocate(vlocal_evecs)
end subroutine cleanup_namelist

end module params

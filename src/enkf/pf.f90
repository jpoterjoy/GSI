module pf
!$$$  module documentation block
!
! module: pf                           Update model state variables with local PF.
!                                      
!
! prgmmr: poterjoy         org: noaa aoml               date: 2017-04-26
!        
! NOTE: This code is modified from the enkf module written by Jeff Whitaker. 
!
! Abstract: This module contains all the necessary code for running the local PF
!   of Poterjoy (2022) in GSI. It is based on the pre-existing enkf module. For 
!   details on parallelization strategy and code structure, read description in 
!   enkf.f90. For now, weights are calculated for each state variable, but they are 
!   only needed for each model grid point. To reduce the computational cost, future 
!   implimentations of the local PF should calculate weights only for grid points.
!
! Public Subroutines:
!   pf_update: performs the pf update (calls update_biascorr to perform
!   the bias coefficient update.  The EnKF/bias coefficient update is 
!   iterated numiter times. This 
!
! Public Variables: None
!
! Modules Used: kinds, constants, params, covlocal, mpisetup, loadbal, statevec,
!               kdtree2_module, enkf_obsmod, radinfo, radbias, gridinfo
!
! program history log:
!   2017-04-26:  JPOTERJOY: started modification for local PF 
!   2018-06-01:  JPOTERJOY: finalized code for testing with HWRF
!   2021-01-20:  JPOTERJOY: updated to reflect recent GSI upgrades 
!
! attributes:
!   language: f95
!
!$$$

! JPOTERJOY NOTES: - The current version is hard-coded to use iterative resampling
!                    with a max of three iterations. 
!
!                  - To maintain diversity in particles, the PF pre-calculates "beta"
!                    coefficients for each location in model and obs space. Dividing 
!                    the log of pre-normalized weights by each beta guarantees the 
!                    resulting weights have an effective ensemble size greater than 
!                    or equal to frac_neff*nanals, where frac_neff is specified in the
!                    namelist.
!
!                  - Radiance bias correction coefficients can be calculated
!                    by uncommenting lines indicated below (search for "bias
!                    correction" in iterative resampling loop. This part of the
!                    code has not yet been tested.
!
!                  - The code is not written for efficiency. More work is needed to 
!                    optimize various portions of the filter update steps.

use innovstats, only: print_innovstats
use mpimod, only: mpi_comm_world
use mpisetup, only: mpi_real4,mpi_sum,mpi_comm_io,mpi_in_place,numproc,nproc,&
                mpi_integer,mpi_wtime,mpi_status,mpi_real8,mpi_max,mpi_realkind,&
                mpi_2real,mpi_minloc,mpi_real
use covlocal, only:  taper
use kinds, only: r_double,i_kind,r_single,r_single,r_kind
use kdtree2_module, only: kdtree2_r_nearest, kdtree2_result
use loadbal, only: numobsperproc, numptsperproc, indxproc_obs, iprocob, &
                   indxproc, lnp_chunk, kdtree_obs, kdtree_grid, &
                   ensmean_obchunk, indxob_chunk, oblnp_chunk, nobs_max, &
                   obtime_chunk, grdloc_chunk, obloc_chunk, &
                   npts_max, anal_obchunk_prior, ensmean_chunk, anal_chunk, &
                   ensmean_chunk_prior
use controlvec, only: cvars3d,  ncdim, index_pres, clevels
use enkf_obsmod, only: oberrvar, ob, ensmean_ob, obloc, oblnp, &
                  nobstot, nobs_conv, nobs_oz, nobs_sat,&
                  obfit_prior, obfit_post, obsprd_prior, obsprd_post, obtime,&
                  obtype, oberrvarmean, numobspersat, deltapredx, biaspreds,&
                  oberrvar_orig, probgrosserr, prpgerr,&
                  corrlengthsq,lnsigl,obtimel,obloclat,obloclon,stattype,indxsat
use constants, only: pi, one, zero, two
use params, only: sprd_tol, datapath, nanals, pf_profile, pf_diag,&
                  datestring, pf_resample, pf_seed, pf_sample_weights, pf_skip_neff,&
                  pf_merge, pf_nmoments, pf_kddm_all, pf_kddm_dart, pf_obs_order, pf_dump,&
                  pf_merge_unresampled, pf_bin_rho, pf_bin_sametype, pf_resample_neff,&
                  pf_vloc_mode, pf_vloc_sensors, pf_vloc_halfwidth, pf_vloc_halfwidth_default,&
                  pf_vloc_bin, pf_vloc_maxsens, pf_abs_floors,&
                  sortinc,numiter,nlevs,nvars,&
                  zhuberleft,zhuberright,varqc,lupd_satbiasc,huber,univaroz,&
                  nbackgrounds,nhr_anal,fhr_assim,&
                  iseed_perturbed_obs, frac_neff, pf_alpha, pf_kddm, pf_bwnorm, &
                  min_res, max_iter, taperanalperts, pf_bounds, pf_bounds_mode, pf_beta_solver, pf_minw
use radinfo, only: npred,nusis,nuchan,jpch_rad,predx
use radbias, only: apply_biascorr, update_biascorr
use gridinfo, only: nlevs_pres, taper_vert
use sorting, only: quicksort, isort
use mpeu_util, only: getindex
use pf_tools, only: dart_pf_regularization => pf_regularization, &
                    dart_pf_regularization_minw => pf_regularization_minw, &
                    dart_pf_sample => pf_sample, pf_seed_value, pf_seed_words, &
                    dart_pf_update => pf_update, dart_pf_update_qm => pf_update_qm, index_sort, &
                    dart_pf_kddm_update => pf_kddm_update

implicit none

private
public :: pf_update

! pf_bounds: columns of nonnegative tracers (set in pf_update)
logical, allocatable :: lbnd_pf(:)

! the resampling random sequence is seeded once per run (pf_resample = 1)
logical, save :: pf_seeded = .false.

! Banded radiance vertical localization (pf_vloc_mode = 1, see pf_vloc_setup):
! obh(nob) half-width of the band of ob nob (0: plain GC about its log-p),
! obvc(nob) its binning class (banded radiance: satinfo row, or with
! pf_vloc_bin = 1 its sensor family; 0 otherwise),
! obh_chunk(nob1) obh of this task's ob nob1
logical, save :: vband = .false.
real(r_single), allocatable, save :: obh(:), obh_chunk(:)
integer(i_kind), allocatable, save :: obvc(:)

! Bin merges (pf_bin_rho > 0): this task's grid points and obs close to a bin
! centroid with their horizontal tapers, kept across the tempering iterations
! of a pf_update call while the bins do not change
type bin_cache_type
  integer(i_kind) :: ns = 0, no = 0
  integer(i_kind), allocatable :: sidx(:), oidx(:)
  real(r_single), allocatable :: stap(:), otap(:)
end type bin_cache_type

contains

subroutine pf_update()
!------------------------------------------------------------------------
!
!  Main assimilation routine for local particle filter: J. Poterjoy Apr. 2017
! 

use random_normal, only : rnorm, set_random_seed

! local variables.
integer(i_kind) nob,nob1,nob2,npob,nf,nf2,ii,nobx,nskip,i,nrej, &
                niter,maxiter,npt,nuse,ncount,nb,outniter,maxoutiter
real(r_single) dist,lnsig,obt,corrlengthinv,lnsiglinv,obtimelinv,hob
real(r_single) corrsqr
real(r_double) :: t1,t2,t3,t4,t5,t6,tbegin,tend,wepsilon,woepsilon
real(r_single) :: max_res,max_beta,m1,m2,m3, &
                c_t1,c_t2,c_t3,c_norm,c_ev,diff_u,diff_p,diff_q
real(r_single) r_nanals,r_nanalsm1,neff
real(r_single),allocatable, dimension(:,:) :: anal_obchunk
real(r_single),dimension(nobstot):: oberrvaruse
real(r_single) r
integer(i_kind), allocatable, dimension(:) :: indxassim,iskip
real(r_single), allocatable, dimension(:) :: taper_disob,taper_disgrd
integer(i_kind) ierr
! Gathered owner weights: hwop columns are stored in task order (all obs of task 0,
! then task 1, ...); colpos(nob) is the column of global ob nob.
integer(i_kind) np, nobl
integer(i_kind), allocatable, dimension(:) :: colpos, iskip_loc, iskip_g
integer, allocatable, dimension(:) :: ocounts, odispls, wcounts, wdispls
real(r_single), allocatable, dimension(:,:) :: hwop_loc
! Batched resampling indices: owners draw all index sets of the update pass
! (in obs-loop order) before the pass, then one exchange. rflag(nobx) = 1 if the
! batch ending at loop position nobx is resampled; its index set is column
! rdispls(np)+k of idx_all for the k-th resampled batch owned by task np-1.
integer(i_kind) nloc
integer(i_kind), allocatable, dimension(:) :: rflag
integer(i_kind), allocatable, dimension(:,:) :: idx_loc, idx_all
integer, allocatable, dimension(:) :: rcounts, rdispls, rused, icounts, idispls
! pf_sample_weights = 1: loop positions of the batches this task resamples
! (the decision is the owner's), exchanged to set rflag on all tasks
integer(i_kind), allocatable, dimension(:) :: pos_loc, pos_all
! pf_sample_weights = 1: loop positions of the batches whose sampling ob (the
! single ob, or the most central ob of a bin) has no tempering left (beta_y = 0)
! on this task; exchanged to set rflag = -1 on all tasks. As DART (by_on false)
! such a batch gets no resampling draw and no merge (whatever pf_merge_unresampled)
integer(i_kind) nfin
integer(i_kind), allocatable, dimension(:) :: fin_loc, fin_all
integer, allocatable, dimension(:) :: fcounts, fdispls
! pf_sample_weights = 0: the resampling decision is taken on every task, so the
! finished flags (beta_y = 0) of all obs are gathered before the update pass:
! finy_loc(nob1) of this task's obs, finy(nob) global. A batch (of co-located
! obs) whose obs are all finished gets rflag = -1 (no draw, no merge); bact =
! some ob of the current batch still has tempering left
integer(i_kind), allocatable, dimension(:) :: finy_loc, finy_g, finy
logical bact
! pf_sample_weights = 1: the prepass accumulates the running obs-space weights of
! this task's obs only while they can still be read: needpos(nob1) is the first
! loop position from which the weights of local ob nob1 are no longer used
! (its own position for a single ob; after the bin's last ob for the most
! central ob of a bin of several obs; 0 for the other bin members)
integer(i_kind), allocatable, dimension(:) :: needpos
! merge counts of the update pass (print only): merges done, of them with
! resampled indices, merges skipped because not resampled (pf_merge_unresampled)
integer(i_kind) nmdone, nmres, nmskip, nmfin
! Bins of nearby obs (pf_bin_rho > 0, see pf_make_bins): bin_of(nob) bin of ob
! nob (0 = not binned: skipped), bin_n members, bin_lastpos loop position of the
! last member, bin_med most central member, centroid bin_xyz/bin_lnp/bin_time,
! smallest member scales bin_corrsq/bin_lnsigl/bin_obtimel, bin_oz ozone class
logical use_bins, single, do_bin
integer(i_kind) nbins, ib, ibm, npb, nfb, nf2b, jj
integer(i_kind) nbmdone, nbmres, nbmskip, nbmfin
integer(i_kind), allocatable, dimension(:) :: bin_of, bin_n, bin_lastpos, bin_med, iskip_bins
real(r_single), allocatable, dimension(:,:) :: bin_xyz
real(r_single), allocatable, dimension(:) :: bin_lnp, bin_time, bin_corrsq, bin_lnsigl, bin_obtimel, bin_h
logical, allocatable, dimension(:) :: bin_oz
type(bin_cache_type), allocatable, dimension(:) :: binc
logical, allocatable, dimension(:) :: binc_done
type(kdtree2_result), dimension(:), allocatable :: bres1, bres2
logical newloc
! pf_dump columns
integer(i_kind) ndmp, nsel
real(r_single), allocatable, dimension(:,:) :: dmp
! pf_profile timers (per inner pass) and pf_diag sums
integer(i_kind), parameter :: ntp = 13
character(len=6), parameter :: tpname(ntp) = (/ 'wts   ','wgath ','order ','samp  ','sxch  ', &
     'batch ','kd    ','state ','obs   ','reg   ','kddm  ','oa    ','pass  ' /)
real(r_double) :: tp(ntp), tpmax(ntp), tpsum(ntp), tq, tw_wts, tw_gath, tcall
real(r_double) :: dg(16), dgs(16), dgm(2), dgmx(2), wd(nanals)
logical, allocatable, dimension(:,:,:) :: actx
logical, allocatable, dimension(:) :: acty
! kd-tree search results
type(kdtree2_result),dimension(:),allocatable :: sresults1,sresults2 
integer(i_kind) nn,nnn,nobm,nsame,nn1,nn2,oz_ind
real(r_single),dimension(nlevs_pres):: taperv
! state loops over (grid point, pressure level): nvl(l) control-vector levels
! (variables) on pressure level l, lvar(1:nvl(l),l) their indices; ttap time
! localization per background
integer(i_kind) nl, k
integer(i_kind), allocatable, dimension(:) :: nvl
integer(i_kind), allocatable, dimension(:,:) :: lvar
real(r_single) tv
real(r_single), allocatable, dimension(:) :: ttap
logical w2ok
logical lastiter, kdgrid, kdobs, do_update, wactive
! resampling seed (pf_seed_words)
integer :: nseedw
integer, allocatable :: seedw(:)
real(r_double) :: rdiscard

! New variables for local PF 
character(8)  :: date
character(10) :: time
character(255) :: msgstring
real(r_single) :: ens_var, ens_mean, em, ev
real(r_double) :: hw(nanals), w2(nanals), wt(nanals)
real(r_double) :: bd
! merges with the DART routines (pf_merge = 1 or pf_nmoments /= 2), in double
real(r_double) :: xo8(nanals), ens8(nanals), es8(nanals), incr8(nanals), m8, v8
integer :: io(nanals)
real(r_single) :: wn(nanals), ws, taper_coeff, taper_thresh
real(r_single) :: d(nanals), rnear
real(r_single) :: prior_ens(nanals), post_ens(nanals), samp_ens(nanals)
integer(i_kind) :: indx(nanals), n
real(r_single),parameter :: four = 4.0_r_single
real(r_single),parameter :: six = 6.0_r_single
real(r_single),allocatable, dimension(:,:,:,:) :: prior_chunk
real(r_single),allocatable, dimension(:) :: ensmean_obchunk_prior, buffertmp
real(r_single),allocatable, dimension(:,:,:,:) :: wo
real(r_single),allocatable, dimension(:,:) :: hwo
real(r_single),allocatable, dimension(:,:) :: hwop
real(r_single),allocatable, dimension(:,:,:) :: beta_x, res_x
real(r_single),allocatable, dimension(:) :: beta_y, res_y
real(r_single),allocatable, dimension(:,:,:) :: ensmean_chunk_prior_temp
real(r_single) normdepart, pnge, width
! oberrvar at or above this marks an ob that failed the background check
real(r_single), parameter :: oberr_screened = 1.0e30_r_single

allocate(ensmean_chunk_prior_temp(npts_max,ncdim,nbackgrounds))

tcall = mpi_wtime()

! allocate temporary arrays.
allocate(anal_obchunk(nanals,nobs_max))
allocate(sresults1(numptsperproc(nproc+1)),taper_disgrd(numptsperproc(nproc+1)))
allocate(sresults2(numobsperproc(nproc+1)),taper_disob(numobsperproc(nproc+1)))
use_bins = pf_bin_rho > zero
call pf_vloc_setup()
if (use_bins) allocate(bres1(max(1,numptsperproc(nproc+1))),bres2(max(1,numobsperproc(nproc+1))))
allocate(buffertmp(nobstot))
! index array that controls assimilation order
allocate(indxassim(nobstot),iskip(nobstot))

! New arrays for local PF
allocate(prior_chunk(nanals,npts_max,ncdim,nbackgrounds))
allocate(ensmean_obchunk_prior(nobs_max))

allocate(wo(nanals,npts_max,nlevs_pres,nbackgrounds))
allocate(beta_x(npts_max,nlevs_pres,nbackgrounds))
allocate(hwo(nanals,nobs_max),beta_y(nobs_max))
allocate(hwop(nanals,nobstot))
allocate(res_y(nobs_max))
allocate(res_x(npts_max,nlevs_pres,nbackgrounds))

! Layout of the gathered owner weights (fixed for the whole call)
allocate(colpos(nobstot),iskip_g(nobstot))
allocate(hwop_loc(nanals,max(1,numobsperproc(nproc+1))),iskip_loc(max(1,numobsperproc(nproc+1))))
allocate(ocounts(numproc),odispls(numproc),wcounts(numproc),wdispls(numproc))
allocate(rflag(nobstot),idx_loc(nanals,max(1,numobsperproc(nproc+1))))
allocate(pos_loc(max(1,numobsperproc(nproc+1))),needpos(max(1,numobsperproc(nproc+1))))
allocate(fin_loc(max(1,numobsperproc(nproc+1))),fcounts(numproc),fdispls(numproc))
allocate(finy_loc(max(1,numobsperproc(nproc+1))),finy_g(nobstot),finy(nobstot))
allocate(rcounts(numproc),rdispls(numproc),rused(numproc),icounts(numproc),idispls(numproc))
do np=1,numproc
  ocounts(np) = numobsperproc(np)
  if (np == 1) then
    odispls(np) = 0
  else
    odispls(np) = odispls(np-1) + ocounts(np-1)
  end if
  wcounts(np) = ocounts(np)*nanals
  wdispls(np) = odispls(np)*nanals
  do nobl=1,numobsperproc(np)
    colpos(indxproc_obs(np,nobl)) = odispls(np) + nobl
  end do
end do

! Seed the random sequence of the resampling once per run (as DART
! assim_tools_mod.pf.f90 1323-1334: time, task and pf_seed), with every seed
! word a hash of (time, pf_seed, task) so the task streams are not correlated
! (consecutive integer seeds give nearly equal first draws), and the first
! draws discarded
if (pf_resample == 1 .and. .not. pf_seeded) then
  call random_seed(size = nseedw)
  allocate(seedw(nseedw))
  call pf_seed_words(datestring, pf_seed, nproc, seedw)
  call random_seed(put = seedw)
  if (nproc == 0) write(6,'(a,i3,a,8(1x,i10))') ' PFSEED pf_seed',pf_seed,' task 0 seed words',seedw(1:min(nseedw,8))
  deallocate(seedw)
  do n=1,16
    call random_number(rdiscard)
  end do
  pf_seeded = .true.
end if

! variables on each pressure level, in control-vector order
allocate(nvl(nlevs_pres),ttap(nbackgrounds))
nvl = 0
do nn=1,ncdim
  nvl(index_pres(nn)) = nvl(index_pres(nn)) + 1
end do
allocate(lvar(max(1,maxval(nvl)),nlevs_pres))
nvl = 0
do nn=1,ncdim
  nl = index_pres(nn)
  nvl(nl) = nvl(nl) + 1
  lvar(nvl(nl),nl) = nn
end do

! define a few frequently used parameters
r_nanals=one/float(nanals)
r_nanalsm1=one/float(nanals-1)
taper_thresh = epsilon(taper_coeff)
neff = frac_neff*float(nanals)
wepsilon = 1E-30_r_double
!woepsilon = 1E-5_r_double * r_nanals

! initialize some arrays with first-guess values.
obfit_post(1:nobstot) = obfit_prior(1:nobstot)
obsprd_post(1:nobstot) = obsprd_prior(1:nobstot)
anal_obchunk = anal_obchunk_prior

! Check to see if kdtree structures are associated
kdgrid=associated(kdtree_grid)
kdobs=associated(kdtree_obs)

! The satellite bias correction loop is borrowed for the PF beta-inflation
! algorithm. Here, the PF is forced to go through at least 2 iterations 
! for sat radiance loop; beta factors for particle weights are estimated 
! on first iteration, thus requiring the minimum number of 2.

! pf_bounds: mask of nonnegative tracer columns
if (allocated(lbnd_pf)) deallocate(lbnd_pf)
allocate(lbnd_pf(ncdim))
call pf_bounds_setup(lbnd_pf)

! Initialize residuals
res_x = one - min_res
res_y = one - min_res
max_res = one - min_res

! Obs that failed the background check (enkf_obsmod screenobs sets oberrvar =
! 1e31) are not assimilated (DART excludes QC-failed obs): skipped in the obs
! loop (so not binned, never a bin median, not resampled or merged) and no
! tempering (res_y = 0: beta_y = 0, excluded from max_res and the stop test)
do nob1=1,numobsperproc(nproc+1)
  if (oberrvar(indxproc_obs(nproc+1,nob1)) >= oberr_screened) res_y(nob1) = zero
end do
if (nproc == 0) write(6,'(a,i9,a)') ' PFSCREEN',count(oberrvar(1:nobstot) >= oberr_screened), &
     ' obs with oberrvar >= 1e30 (failed background check) skipped'

if (nproc .eq. 0) then
  write(msgstring, '(A,F4.2)') &
       '   PF weights use min_res of ',min_res
  write(6,'(A)') trim(msgstring)
end if

! Obs quality control steps
nrej = 0
if (varqc) then
  if (huber) then ! "huber norm" QC
    do nob=1,nobstot
      normdepart = obfit_post(nob)/sqrt(oberrvar(nob))
      ! depends of 2 parameters: zhuberright, zhuberleft.
      if (normdepart < -zhuberleft) then
         pnge = zhuberleft/abs(normdepart)
      else if (normdepart > zhuberright) then
         pnge = zhuberright/abs(normdepart)
      else
         pnge = one
      end if
      ! eqn 17 in Dharssi, Lorenc and Inglesby
      ! divide ob error by prob of gross error not occurring.
      oberrvaruse(nob) = oberrvar(nob)/pnge
      ! pnge is the prob that the ob *does not* contain a gross error.
      ! assume rejected if prob of gross err > 50%.
      probgrosserr(nob) = one-pnge
      if (probgrosserr(nob) > 0.5_r_single) then 
         nrej=nrej+1
      endif
    end do
  else ! "flat-tail" QC.
    do nob=1,nobstot
      ! original form, gross error cutoff a multiple of ob error st dev.
      ! here gross err cutoff proportional to ensemble spread plus ob error
      ! Dharssi, Lorenc and Inglesby eqn (1) a = grosserrw*sqrt(S+R) 
      width = sprd_tol*sqrt(obsprd_prior(nob)+oberrvar(nob))
      pnge = prpgerr(nob)*sqrt(2.*pi*oberrvar(nob))/((one-prpgerr(nob))*(2.*width))
      normdepart = obfit_post(nob)/sqrt(oberrvar(nob))
      pnge = one - (pnge/(pnge+exp(-normdepart**2/2._r_single)))
      ! eqn 17 in Dharssi, Lorenc and Inglesby
      ! divide ob error by prob of gross error not occurring.
      oberrvaruse(nob) = oberrvar(nob)/pnge
      ! pnge is the prob that the ob *does not* contain a gross error.
      ! assume rejected if prob of gross err > 50%.
      probgrosserr(nob) = one-pnge
      if (probgrosserr(nob) > 0.5_r_single) then 
         nrej=nrej+1
      endif
    end do
  endif
else
  do nob=1,nobstot
     oberrvaruse(nob) = oberrvar(nob)
  end do
end if

! Avoid repeated divisions by 2 * oberrvar
oberrvaruse = one / (two * oberrvaruse)

! The outer iterations are for "iterative resampling." This approach
! break observations into parts, like iterative ensemble Kalman smoothers.
maxoutiter=max_iter

! Tempering loop
temperingloop: do outniter=1,maxoutiter

  ! Initialize vector for indicating whether a low-impact ob should be skipped.
  iskip = 0
  
  if (outniter == 1) then
    maxiter = max(numiter,2)
  else
    maxiter = 2
  endif

  ! Update first-guess arrays between outer iterations
  prior_chunk = anal_chunk
  anal_obchunk_prior = anal_obchunk

  ensmean_chunk_prior_temp = ensmean_chunk
  ensmean_obchunk_prior = ensmean_obchunk

  ! Reset regularization weights each outer iteration (hwop is fully
  ! overwritten by the gather below)
  beta_x = one
  beta_y = one

  if (nproc .eq. 0) then
    write(msgstring, '(A,I3,A,I3)') &
                      '   Performing outer PF iteration number ',outniter,' of ',maxoutiter
    write(6,'(A)') trim(msgstring)
  end if

  ! Each task calculates -log(importance weights) and the skip flag for the
  ! obs it owns (same arithmetic as the former per-ob broadcast loop) ...
  tq = mpi_wtime()
  do nob1=1,numobsperproc(nproc+1)

    nob = indxproc_obs(nproc+1,nob1)
    d = ( ob(nob) - ( anal_obchunk_prior(1:nanals,nob1) + ensmean_obchunk_prior(nob1)) )
    d = d*d*oberrvaruse(nob)
    d = d - minval(d)
    if (pf_minw == 1) then
      ! Temper the likelihood so its smallest normalized weight is at least
      ! 1e-15/nanals (DART assim_tools_mod.pf.f90 967)
      call dart_pf_regularization_minw(real(d,r_double), 1.0e-15_r_double/nanals, nanals, bd)
      hw = exp(-real(d,r_double)*bd)
    else
      hw = exp(-d)
    end if
    hw = hw / sum(hw)
    d = -log(hw)
    hwop_loc(1:nanals,nob1) = d

    ! Determine whether to skip ob
    iskip_loc(nob1) = 0
    hw = exp(-d)
    hw = hw / sum(hw)
    if (pf_skip_neff < one) then
      if (one > pf_skip_neff*nanals*sum(hw**2) ) then
        iskip_loc(nob1) = 1
      end if
    end if
    ! failed background check (oberrvar = 1e31): never assimilated
    if (oberrvar(nob) >= oberr_screened) iskip_loc(nob1) = 1

  end do

  tw_wts = mpi_wtime() - tq
  tq = mpi_wtime()

  ! ... and everyone gets copies of all of them in one exchange
  call mpi_allgatherv(hwop_loc,wcounts(nproc+1),mpi_real4, &
                      hwop,wcounts,wdispls,mpi_real4,mpi_comm_world,ierr)
  call mpi_allgatherv(iskip_loc,ocounts(nproc+1),mpi_integer, &
                      iskip_g,ocounts,odispls,mpi_integer,mpi_comm_world,ierr)
  do nob=1,nobstot
    iskip(nob) = iskip_g(colpos(nob))
  end do
  tw_gath = mpi_wtime() - tq

  ! First iteration caclulates beta coefficients for preventing weight collapse.
  ! Second iteration performs regularized update 
  do niter=1,maxiter

    ! For keeping track of obs at same location
    nsame = 0
    nmdone = 0
    nmres = 0
    nmskip = 0
    nmfin = 0
    nbmdone = 0
    nbmres = 0
    nbmskip = 0
    nbmfin = 0
    
    if (nproc .eq. 0) then
      write(msgstring, '(A,I3,A,I3)') &
                        '   Performing PF inner iteration number ',niter,' of ',maxiter
      write(6,'(A)') trim(msgstring)
    end if
   
    lastiter = niter == maxiter

    do_update = .true.
    nobm = 1
    ncount = 0
    t2 = zero
    t3 = zero
    t4 = zero
    t5 = zero
    t6 = zero
    tbegin = mpi_wtime()
    tp = zero
    if (niter == 1) then
      tp(1) = tw_wts
      tp(2) = tw_gath
    end if
    tq = mpi_wtime()
    
    ! Choose assimilation order 
    if (niter == 1 .and. pf_obs_order == 1) then
      ! read-in order (stable), skipped obs last
      n = 0
      do nob=1,nobstot
        if (iskip(nob) .ne. 1) then
          n = n + 1
          indxassim(n) = nob
        end if
      end do
      do nob=1,nobstot
        if (iskip(nob) .eq. 1) then
          n = n + 1
          indxassim(n) = nob
        end if
      end do
    else if (niter == 1) then
      do nob=1,nobstot
        if (iskip(nob) .eq. 1) then
          buffertmp(nob) = 99999999.0_r_single
        else
          buffertmp(nob) = sum( obloc(:,nob)**2 )
        endif
      end do
      call quicksort(nobstot, buffertmp, indxassim)
    endif

    ! Bins of nearby obs, formed redundantly on every task from the global ob
    ! positions in loop order (again only if the skipped obs, and so the order,
    ! change between tempering iterations; then the bin-merge cache is dropped)
    if (use_bins .and. niter == 1) then
      newloc = .not. allocated(bin_of)
      if (.not. newloc) newloc = any(iskip /= iskip_bins)
      if (newloc) then
        if (allocated(bin_of)) then
          deallocate(bin_of,bin_n,bin_lastpos,bin_med,bin_xyz,bin_lnp,bin_time, &
                     bin_corrsq,bin_lnsigl,bin_obtimel,bin_oz,bin_h,binc,binc_done,iskip_bins)
        end if
        allocate(iskip_bins(nobstot))
        iskip_bins = iskip
        call pf_make_bins(indxassim, iskip, nbins, bin_of, bin_n, bin_lastpos, bin_med, &
                          bin_xyz, bin_lnp, bin_time, bin_corrsq, bin_lnsigl, bin_obtimel, bin_oz, bin_h)
        allocate(binc(nbins),binc_done(nbins))
        binc_done = .false.
      end if
    end if
    tp(3) = mpi_wtime() - tq
  
    ! Reset obs and state-space weights each inner iteration
    hwo = zero
    wo = zero
    hw = zero

    ! Resampling indices for the update pass. The batches and their sampling
    ! weights (w2 = hw, the accumulated likelihood of the batch) depend only on
    ! hwop, iskip and the order, and the owner samples from its fixed prior
    ! anal_obchunk_prior, so all index sets can be drawn before the pass. This
    ! loop repeats the batching of obsloop below statement for statement.
    if (niter == 2) then
      tq = mpi_wtime()
      rflag = 0
      rcounts = 0
      nloc = 0
      nfin = 0
      newloc = .true.
      bact = .false.
      if (pf_sample_weights /= 1) then
        ! finished flags (beta_y = 0, set by the owner in pass 1) of all obs
        do nob1=1,numobsperproc(nproc+1)
          finy_loc(nob1) = 0
          if (beta_y(nob1) <= zero) finy_loc(nob1) = 1
        end do
        call mpi_allgatherv(finy_loc,ocounts(nproc+1),mpi_integer, &
                            finy_g,ocounts,odispls,mpi_integer,mpi_comm_world,ierr)
        do nob=1,nobstot
          finy(nob) = finy_g(colpos(nob))
        end do
      end if
      if (pf_sample_weights == 1) then
        ! loop positions after which the prepass weights of each local ob are unused
        needpos = 0
        do nobx=1,nobstot
          nob = indxassim(nobx)
          if ( iskip(nob) == 1 .or. iprocob(nob) /= nproc ) cycle
          single = .true.
          if (use_bins) single = bin_n(bin_of(nob)) == 1
          if (single) then
            needpos(indxob_chunk(nob)) = nobx
          else if (bin_med(bin_of(nob)) == nob) then
            needpos(indxob_chunk(nob)) = bin_lastpos(bin_of(nob)) + 1
          end if
        end do
      end if
      prepass: do nobx=1,nobstot
        nob = indxassim(nobx)
        if ( iskip(nob) == 1 ) cycle prepass
        ! with bins every ob is taken by itself (no co-located batching)
        single = .true.
        if (use_bins) single = bin_n(bin_of(nob)) == 1
        if (use_bins) then
          rnear = 9999_r_single
        else if (nobx < nobstot) then
          rnear = sum( (obloc(:,nob) - obloc(:,indxassim(nobx+1)))**2, 1)
        else
          rnear = 9999_r_single
        end if
        hw = hw + hwop(1:nanals,colpos(nob))
        hw = hw - minval(hw)
        if (pf_sample_weights /= 1) then
          if (finy(nob) == 0) bact = .true.
        end if
        if ( rnear .lt. taper_thresh ) cycle prepass
        hw = exp(-hw)
        hw = hw / sum(hw)

        if (pf_sample_weights == 1) then

          ! DART sampling weights (assim_tools_mod.pf.f90 1356-1371): the owner
          ! resamples from the ob's tempered accumulated obs-space weights,
          ! including the batch likelihood with localization 1, when their
          ! Neff < pf_resample_neff*nanals. hwo is the owner's running sum of the update
          ! pass, accumulated here without the updates (as obs_update below).
          ! (an ob in a bin of several obs is resampled with its bin, below)
          npob = iprocob(nob)
          if (nproc == npob .and. single) then
            nob1 = indxob_chunk(nob)
            if (beta_y(nob1) <= zero) then
              ! no tempering left (finished ob): no draw, no merge (DART by_on)
              nfin = nfin + 1
              fin_loc(nfin) = nobx
            else
              w2 = ( real(hwo(1:nanals,nob1),r_double) - log(real(nanals,r_double)*hw + wepsilon) ) &
                   * beta_y(nob1)
              w2 = w2 - minval(w2)
              w2 = exp(-w2)
              w2 = w2 / sum(w2)
              ! Neff test robust to roundoff (uniform weights: 1/sum(w2^2) = nanals
              ! up to a few ulps, which must not count as Neff < nanals)
              if (one/sum(w2*w2) < pf_resample_neff*nanals*(1.0_r_double - 1.0e-12_r_double)) then
                nloc = nloc + 1
                pos_loc(nloc) = nobx
                if (pf_resample == 1) then
                  call dart_pf_sample(w2, nanals, idx_loc(:,nloc))
                else
                  call pf_sample(anal_obchunk_prior(1:nanals,nob1), w2, nanals, idx_loc(:,nloc))
                end if
              end if
            end if
          end if

          ! Running obs-space weights of this task's obs close to the batch
          ! (the close list and arithmetic of obsloop/obs_update below)
          wt = float(nanals)*hw - one
          corrsqr = corrlengthsq(nob)
          corrlengthinv=one/corrsqr
          lnsiglinv=one/lnsigl(nob)
          obtimelinv=one/obtimel(nob)
          if (vband) hob = obh(nob)
          if ( newloc .or. &
              abs(obloclat(nob)-obloclat(nobm)) .gt. taper_thresh .or. &
              abs(obloclon(nob)-obloclon(nobm)) .gt. taper_thresh .or. &
              abs(corrlengthsq(nob)-corrlengthsq(nobm)) .gt. taper_thresh) then
            newloc = .false.
            nobm=nob
            nf = 0
            if (kdobs) then
               call kdtree2_r_nearest(tp=kdtree_obs,qv=obloc(:,nob),r2=corrsqr,&
                   nfound=nf,nalloc=numobsperproc(nproc+1),results=sresults2)
            else
              do nob1=1,numobsperproc(nproc+1)
                r = sum( (obloc(:,nob)-obloc_chunk(:,nob1))**2, 1 )
                if (r < corrsqr) then
                  nf = nf + 1
                  sresults2(nf)%idx = nob1
                  sresults2(nf)%dis = r
                end if
              end do
            end if
            do nob1=1,nf
              nob2 = sresults2(nob1)%idx
              if (univaroz .and. obtype(nob)(1:3) .eq. ' oz' .and. obtype(indxproc_obs(nproc+1,nob2))(1:3) .ne. ' oz') then
                 taper_disob(nob1) = 0.0_r_single
              else
                 dist = sqrt(sresults2(nob1)%dis*corrlengthinv)
                 taper_disob(nob1) = taper(dist)
              endif
            end do
          end if
          ! obs whose weights are still read: parallel only if there are enough
          ! of them to pay for the parallel region (same arithmetic either way)
          n = 0
          do nob1=1,nf
            if ( nobx < needpos(sresults2(nob1)%idx) ) n = n + 1
          end do
!$omp parallel do schedule(dynamic,1) private(nob1,nob2,lnsig,obt,taper_coeff,wn,ws) if(n > 16)
          pre_obs: do nob1=1,nf
            nob2 = sresults2(nob1)%idx
            ! weights no longer read in this prepass (reset to zero after it)
            if ( nobx >= needpos(nob2) ) cycle pre_obs
            lnsig = abs(oblnp(nob)-oblnp_chunk(nob2))
            ! banded radiances: distance beyond the bands of the ob and the target
            if (vband) lnsig = max(0.0_r_single, lnsig - (hob + obh_chunk(nob2)))
            ws = beta_y(nob2)
            if ( ws .lt. taper_thresh ) cycle pre_obs
            if (lnsig .lt. lnsigl(nob) .and. taper_disob(nob1) .gt. zero) then
              obt = abs(obtime(nob)-obtime_chunk(nob2))
              if (obt .lt. obtimel(nob)) then
                taper_coeff = taper_disob(nob1)*taper(lnsig*lnsiglinv)*taper(obt*obtimelinv)*pf_alpha
                if ( taper_coeff .gt. taper_thresh ) then
                  wn = log( wt*taper_coeff + one + wepsilon)
                  wn = hwo(1:nanals,nob2) - wn
                  wn = wn - minval(wn)
                  hwo(1:nanals,nob2) = wn
                end if
              end if
            end if
          end do pre_obs
!$omp end parallel do

          ! Bin of several obs ending here: its owner (that of the most central
          ! ob) resamples from that ob's tempered accumulated weights, which now
          ! include every ob of the bin (DART assim_tools_mod.pf.f90 1392-1416)
          if (.not. single) then
            ib = bin_of(nob)
            if (bin_lastpos(ib) == nobx) then
              ibm = bin_med(ib)
              if (nproc == iprocob(ibm)) then
                nob1 = indxob_chunk(ibm)
                if (beta_y(nob1) <= zero) then
                  ! no tempering left for the bin's ob: no draw, no merge (DART by_on)
                  nfin = nfin + 1
                  fin_loc(nfin) = nobx
                else
                  w2 = real(hwo(1:nanals,nob1),r_double) * beta_y(nob1)
                  w2 = w2 - minval(w2)
                  w2 = exp(-w2)
                  w2 = w2 / sum(w2)
                  if (one/sum(w2*w2) < pf_resample_neff*nanals*(1.0_r_double - 1.0e-12_r_double)) then
                    nloc = nloc + 1
                    pos_loc(nloc) = nobx
                    if (pf_resample == 1) then
                      call dart_pf_sample(w2, nanals, idx_loc(:,nloc))
                    else
                      call pf_sample(anal_obchunk_prior(1:nanals,nob1), w2, nanals, idx_loc(:,nloc))
                    end if
                  end if
                end if
              end if
            end if
          end if

          hw = zero
          cycle prepass

        end if

        ! pf_sample_weights = 0: a batch whose obs are all finished (beta_y = 0)
        ! gets no draw and no merge (rflag = -1, as the pf_sample_weights = 1
        ! path and DART); otherwise it is resampled if the Neff of its
        ! likelihood is below pf_resample_neff*nanals (was 0.99 hard-coded),
        ! with the roundoff-robust test of the pf_sample_weights = 1 path
        if (.not. bact) then
          rflag(nobx) = -1
        else if (one/sum(hw*hw) < pf_resample_neff*nanals*(1.0_r_double - 1.0e-12_r_double)) then
          npob = iprocob(nob)
          rflag(nobx) = 1
          rcounts(npob+1) = rcounts(npob+1) + 1
          if (nproc == npob) then
            nloc = nloc + 1
            nob1 = indxob_chunk(nob)
            w2 = hw
            if (pf_resample == 1) then
              call dart_pf_sample(w2, nanals, idx_loc(:,nloc))
            else
              call pf_sample(anal_obchunk_prior(1:nanals,nob1), w2, nanals, idx_loc(:,nloc))
            end if
          end if
        end if
        bact = .false.
        hw = zero
      end do prepass
      hw = zero
      if (pf_sample_weights == 1) then
        ! the update pass accumulates hwo again (with the updates)
        hwo = zero
        nobm = 1
        ! numbers of resampled batches per owner
        call mpi_allgather(nloc,1,mpi_integer,rcounts,1,mpi_integer,mpi_comm_world,ierr)
      end if
      do np=1,numproc
        if (np == 1) then
          rdispls(np) = 0
        else
          rdispls(np) = rdispls(np-1) + rcounts(np-1)
        end if
        icounts(np) = rcounts(np)*nanals
        idispls(np) = rdispls(np)*nanals
      end do
      if (pf_sample_weights == 1) then
        ! loop positions of the resampled batches, in owner order
        allocate(pos_all(max(1,rdispls(numproc)+rcounts(numproc))))
        call mpi_allgatherv(pos_loc,rcounts(nproc+1),mpi_integer, &
                            pos_all,rcounts,rdispls,mpi_integer,mpi_comm_world,ierr)
        do n=1,rdispls(numproc)+rcounts(numproc)
          rflag(pos_all(n)) = 1
        end do
        deallocate(pos_all)
        ! loop positions of the finished batches (no draw, no merge): rflag = -1
        call mpi_allgather(nfin,1,mpi_integer,fcounts,1,mpi_integer,mpi_comm_world,ierr)
        do np=1,numproc
          if (np == 1) then
            fdispls(np) = 0
          else
            fdispls(np) = fdispls(np-1) + fcounts(np-1)
          end if
        end do
        allocate(fin_all(max(1,fdispls(numproc)+fcounts(numproc))))
        call mpi_allgatherv(fin_loc,fcounts(nproc+1),mpi_integer, &
                            fin_all,fcounts,fdispls,mpi_integer,mpi_comm_world,ierr)
        do n=1,fdispls(numproc)+fcounts(numproc)
          rflag(fin_all(n)) = -1
        end do
        deallocate(fin_all)
      end if
      tp(4) = mpi_wtime() - tq
      tq = mpi_wtime()
      allocate(idx_all(nanals,max(1,rdispls(numproc)+rcounts(numproc))))
      call mpi_allgatherv(idx_loc,icounts(nproc+1),mpi_integer, &
                          idx_all,icounts,idispls,mpi_integer,mpi_comm_world,ierr)
      rused = 0
      tp(5) = mpi_wtime() - tq
    end if

    ! Loop over obs that have not been rejected or skipped
    obsloop: do nobx=1,nobstot

      ! Keep track of number of obs
      ncount = ncount + 1
       
      if (lastiter .and. nproc == 0 .and. mod(nobx, 1000) == 0 ) then
        write(msgstring, '(A,I7)') '   Assimilating ob number ',nobx
        write(6,'(A)') trim(msgstring)
      end if
     
      if ( niter == 1 .and. nproc == 0 .and. mod(nobx, 1000) == 0 ) then
        write(msgstring, '(A,I7)') '   Processing ob number ',nobx
        write(6,'(A)') trim(msgstring)
      end if

      t1 = mpi_wtime()

      ! Current ob and the task owning its prior
      nob = indxassim(nobx)
      npob = iprocob(nob)

      ! Skip obs if impact is small
      if ( iskip(nob) == 1 ) then
        cycle obsloop
      end if

      ! Get distance to next ob to decide whether to batch importance weights
      ! (with bins every ob is taken by itself)
      single = .true.
      if (use_bins) single = bin_n(bin_of(nob)) == 1
      if (use_bins) then
        rnear = 9999_r_single
      else if (nobx < nobstot) then
        rnear = sum( (obloc(:,nob) - obloc(:,indxassim(nobx+1)))**2, 1)
      else
        rnear = 9999_r_single
      end if

      ! Running total of -log importance weights
      hw = hw + hwop(1:nanals,colpos(nob))
      hw = hw - minval(hw)
      
      ! Accumulate weights for obs at same location
      if ( rnear .lt. taper_thresh ) then
        nsame=nsame+1
        cycle obsloop
      else
         ! Current weights for marginals
! TEMP         
!        call pf_regularization_minw(real(hw), woepsilon, nanals, ws)
!        hw = exp(-hw*ws)
        hw = exp(-hw)         
        hw = hw / sum(hw)
        wt = float(nanals)*hw - one
        ! Resampling indices (only used in the update pass, niter == 2),
        ! drawn by the owner before the pass (see prepass)
        if (niter == 2) then
          if (rflag(nobx) == 1 .and. single) then
            rused(npob+1) = rused(npob+1) + 1
            indx = idx_all(1:nanals,rdispls(npob+1)+rused(npob+1))
          else
            do nn = 1, nanals
              indx(nn) = nn
            end do
          end if
        end if
      end if

      t2 = t2 + mpi_wtime() - t1
      t1 = mpi_wtime()
      
      !-------------------------------------------------------------------
      ! Values needed for time and space localization
      corrsqr = corrlengthsq(nob)
      corrlengthinv=one/corrsqr
      lnsiglinv=one/lnsigl(nob)
      obtimelinv=one/obtimel(nob)
      if (vband) hob = obh(nob)

      !  Only need to recalculate nearest points when lat/lon is different
      if ( nobx == 1 .or. &
          abs(obloclat(nob)-obloclat(nobm)) .gt. taper_thresh .or. &
          abs(obloclon(nob)-obloclon(nobm)) .gt. taper_thresh .or. &
          abs(corrlengthsq(nob)-corrlengthsq(nobm)) .gt. taper_thresh) then
           
        ! Store ob index for next iteration
        nobm=nob

        ! Find observations and model points near current ob being assimilated
        ! (using a kd-tree for speed).

        ! Obs space part
        nf = 0
        if (kdobs) then
           call kdtree2_r_nearest(tp=kdtree_obs,qv=obloc(:,nob),r2=corrsqr,&
               nfound=nf,nalloc=numobsperproc(nproc+1),results=sresults2)
        else
          ! use brute force search if number of obs on this proc <= 3
          do nob1=1,numobsperproc(nproc+1)
            r = sum( (obloc(:,nob)-obloc_chunk(:,nob1))**2, 1 )
            if (r < corrsqr) then
              nf = nf + 1
              sresults2(nf)%idx = nob1
              sresults2(nf)%dis = r
            end if     
          end do
        end if

        do nob1=1,nf
          ! ozone obs only affect ozone (if univaroz is .true.).
          nob2 = sresults2(nob1)%idx
          if (univaroz .and. obtype(nob)(1:3) .eq. ' oz' .and. obtype(indxproc_obs(nproc+1,nob2))(1:3) .ne. ' oz') then
             taper_disob(nob1) = 0.0_r_single
          else
             dist = sqrt(sresults2(nob1)%dis*corrlengthinv)
             taper_disob(nob1) = taper(dist)
          endif
        end do

        ! Model space part
        nf2=0

        ! Search analysis grid points for those within corrlength of 
        ! ob being assimilated (using a kd-tree for speed).
        if (kdgrid) then
          call kdtree2_r_nearest(tp=kdtree_grid,qv=obloc(:,nob),r2=corrsqr,&
               nfound=nf2,nalloc=numptsperproc(nproc+1),results=sresults1)
        else
          ! use brute force search if number of grid points on this proc <= 3
          do npt=1,numptsperproc(nproc+1)
            r = sum( (obloc(:,nob)-grdloc_chunk(:,npt))**2, 1 )
            if (r < corrsqr) then
              nf2 = nf2 + 1
              sresults1(nf2)%idx = npt
              sresults1(nf2)%dis = r
            end if
          end do
        end if

        ! Get localization coefficient corresponding to neighboring grid points
        do nob1=1,nf2
          dist = sqrt(sresults1(nob1)%dis*corrlengthinv)
          taper_disgrd(nob1) = taper(dist)
        end do
        
      end if
      
      t3 = t3 + mpi_wtime() - t1
      t1 = mpi_wtime()

      !-------------------------------------------------------------------
      ! Skip update when Neff > threshold
      if ( niter == 2 .and. indx(1) .gt. 0 ) then
        do_update = .true.
        ! DART: no merges when the particles are not resampled
        if (.not. single) then
          ! an ob in a bin of several obs is merged with its bin
          do_update = .false.
        else if (rflag(nobx) == -1) then
          ! finished ob (beta_y = 0): no merge (DART)
          do_update = .false.
          nmfin = nmfin + 1
        else if (rflag(nobx) /= 1 .and. .not. pf_merge_unresampled) then
          do_update = .false.
          nmskip = nmskip + 1
        else
          nmdone = nmdone + 1
          if (rflag(nobx) == 1) nmres = nmres + 1
        end if
      else
        do_update = .false.         
      endif

      ! Update marginal weights and state variables
      oz_ind = getindex(cvars3d, 'oz')
      if (univaroz .and. obtype(nob)(1:3) .eq. ' oz' .and. oz_ind > 0) then ! ozone obs only affect ozone
        nn1 = (oz_ind-1)*nlevs+1
        nn2 = oz_ind*nlevs
      else
        nn1 = 1
        nn2 = ncdim
      end if

      ! Model space update. Called for regularization on first iteration and state update on second iteration.
      ! Parallel over (nearby grid point, pressure level): loadbal scatters each
      ! task's grid points over the globe, so a task has only a few points close to
      ! an ob and a loop over points alone leaves most threads idle. For each point
      ! and level, the level's weight column is updated first, then the variables on
      ! that level are merged, with their (shared) moment weights computed once.
      ! Every column gets the same arithmetic as before (bit-identical results).
      ! The obs-space update below (independent: other arrays) runs in the same
      ! parallel region, so threads done with the state loop go on to it.
      if (nf2 > 0 .or. nf > 0) then

        ! time localization of each background (as before, once per ob)
        do nb=1,nbackgrounds
          obt = abs(obtime(nob)-(nhr_anal(nb)-fhr_assim))
          ttap(nb) = taper(obt*obtimelinv)
        end do

!$omp parallel private(ii,nl,i,nb,k,nn,lnsig,tv,taper_coeff,prior_ens,post_ens,samp_ens,ens_mean,ens_var,wn,w2,d,em,ws,wactive,w2ok,xo8,ens8,es8,incr8,m8,v8,io,nob1,nob2,obt)
!$omp do collapse(2) schedule(dynamic,4)
        do ii=1,nf2 ! loop over nearby horiz grid points
          do nl=1,nlevs_pres ! and pressure levels
            i = sresults1(ii)%idx
            do nb=1,nbackgrounds ! loop over background time levels
              !taper_disgrd is horizontal localization and ttap the time localization
              taper_coeff=taper_disgrd(ii)*ttap(nb)*pf_alpha

              tv = zero
              lnsig = abs(lnp_chunk(i,nl)-oblnp(nob))
              ! banded radiances: distance beyond the band (factor 1 inside)
              if (vband) lnsig = max(0.0_r_single, lnsig - hob)
              ! taper(lnsig*lnsiglinv) is vertical localization
              if(lnsig < lnsigl(nob)) then
                 tv=taper_coeff*taper(lnsig*lnsiglinv)
              end if

              ! Skip weights that are never used: in pass 1 those of finished
              ! (zero-residual) levels, which get beta_x = 0 without looking at
              ! wo; in later passes those with beta_x = 0 (no update, no KDDM)
              if (niter == 1) then
                wactive = res_x(i,nl,nb) > taper_thresh
              else
                wactive = beta_x(i,nl,nb) > zero
              end if

              if (tv .gt. taper_thresh .and. wactive) then
                wn = log( wt*tv + one + wepsilon)
                wn = wo(1:nanals,i,nl,nb) - wn
                wn = wn - minval(wn)
                wo(1:nanals,i,nl,nb) = wn
              end if

              if (.not. do_update) cycle

              ws = beta_x(i,nl,nb)
              taper_coeff = tv*ws
              if (.not. (taper_coeff .gt. taper_thresh)) cycle

              ! variables on this level (control vector order)
              w2ok = .false.
              state_update: do k=1,nvl(nl)

                nn = lvar(k,nl)
                if (nn < nn1 .or. nn > nn2) cycle state_update

                ! Particles from previous updates
                prior_ens = prior_chunk(1:nanals,i,nn,nb) + ensmean_chunk_prior_temp(i,nn,nb)
                if (all(prior_ens == prior_ens(1))) cycle state_update

                post_ens(1:nanals) = anal_chunk(1:nanals,i,nn,nb) + ensmean_chunk(i,nn,nb)
                if (all(post_ens == post_ens(1))) cycle state_update

                ! Weights for computing moments (the same for all variables of the level)
                if (.not. w2ok) then
                  w2 = exp(-wo(1:nanals,i,nl,nb)*ws)
                  w2 = w2 / sum(w2)
                  w2ok = .true.
                end if

                if (pf_merge /= 0 .or. pf_nmoments /= 2) then
                  ! DART merge (pf_tools pf_update or pf_update_qm), in double
                  xo8 = real(prior_ens,r_double)
                  m8 = sum(w2*xo8)
                  v8 = sum( w2*(xo8 - m8)**2 ) / (1.0_r_double - sum(w2*w2))
                  ens8 = real(post_ens,r_double)
                  es8 = xo8(indx)
                  if (pf_merge == 1) then
                    call index_sort(xo8, io, nanals)
                    call dart_pf_update_qm(ens8, m8, v8, incr8, nanals, real(taper_coeff,r_double), &
                                           es8, xo8, w2, io)
                  else
                    call dart_pf_update(ens8, m8, v8, incr8, nanals, real(taper_coeff,r_double), &
                                        es8, xo8, w2, pf_nmoments)
                  end if
                  ens8 = ens8 + incr8
                  ! pf_bounds: keep merged tracer particles >= 0 (pf_bound_col, pf_bounds_mode)
                  if (pf_bounds) then
                    if (lbnd_pf(nn)) call pf_bound_col(ens8, es8)
                  end if
                  m8 = sum(ens8)/real(nanals,r_double)
                  ensmean_chunk(i,nn,nb) = real(m8,r_single)
                  anal_chunk(1:nanals,i,nn,nb) = real(ens8 - m8,r_single)
                  cycle state_update
                end if

                ! Calculate posterior mean
                ens_mean = sum(w2*prior_ens)
                ensmean_chunk(i,nn,nb) = ens_mean

                ! Remove posterior mean
                post_ens = post_ens - ens_mean
                prior_ens = prior_ens - ens_mean
                samp_ens = prior_ens(indx)

                ens_var = sum( w2*prior_ens*prior_ens ) / (one - sum(w2*w2))
                post_ens = taper_coeff*samp_ens + (one - taper_coeff)*post_ens

                em = sum(post_ens)*r_nanals
                d = post_ens - em
                em = sum(d*d)*r_nanalsm1

                if (cf2_rescale(em, ens_var, ens_mean)) then
                  anal_chunk(1:nanals,i,nn,nb) = d * sqrt(ens_var/em)
                else
                  anal_chunk(1:nanals,i,nn,nb) = d
                endif

                ! pf_bounds: keep merged tracer particles >= 0 (pf_bound_col, pf_bounds_mode);
                ! the resampled particle is samp_ens + ens_mean
                if (pf_bounds) then
                  if (lbnd_pf(nn)) then
                    ens8 = real(anal_chunk(1:nanals,i,nn,nb),r_double) + real(ens_mean,r_double)
                    if (any(ens8 < 0.0_r_double)) then
                      es8 = real(samp_ens,r_double) + real(ens_mean,r_double)
                      call pf_bound_col(ens8, es8)
                      m8 = sum(ens8)/real(nanals,r_double)
                      ensmean_chunk(i,nn,nb) = real(m8,r_single)
                      anal_chunk(1:nanals,i,nn,nb) = real(ens8 - m8,r_single)
                    end if
                  end if
                end if

              end do state_update ! end loop over the variables of the level
            end do ! end loop over background time levels
          end do ! end loop over pressure levels
        end do ! end loop over nearby horiz grid points
!$omp end do nowait

      ! Obs-space update performed on each iteration
!$omp do schedule(dynamic,1)
        obs_update: do nob1=1,nf

          nob2 = sresults2(nob1)%idx
          lnsig = abs(oblnp(nob)-oblnp_chunk(nob2))
          ! banded radiances: distance beyond the bands of the ob and the target
          if (vband) lnsig = max(0.0_r_single, lnsig - (hob + obh_chunk(nob2)))
          ws = beta_y(nob2)

          if ( ws .lt. taper_thresh ) cycle obs_update

          ! Pass 1: weights of finished (zero-residual) obs are never used
          ! (beta_y = 0 is set without looking at hwo)
          if ( niter == 1 .and. res_y(nob2) <= taper_thresh ) cycle obs_update

          if (lnsig .lt. lnsigl(nob) .and. taper_disob(nob1) .gt. zero) then

            obt = abs(obtime(nob)-obtime_chunk(nob2))
            if (obt .lt. obtimel(nob)) then

              ! Update only when sample variance and localization coefficient are non-zero
          
              taper_coeff = taper_disob(nob1)*taper(lnsig*lnsiglinv)*taper(obt*obtimelinv)*pf_alpha

              if ( taper_coeff .gt. taper_thresh ) then

                 ! Running sum of -log( localized weights)
                wn = log( wt*taper_coeff + one + wepsilon)
                wn = hwo(1:nanals,nob2) - wn
                wn = wn - minval(wn)
                hwo(1:nanals,nob2) = wn
                
                if (do_update) then
                  
                  prior_ens = anal_obchunk_prior(1:nanals,nob2) + ensmean_obchunk_prior(nob2)
                  if (all(prior_ens == prior_ens(1))) cycle obs_update
                   
                  post_ens = anal_obchunk(1:nanals,nob2) + ensmean_obchunk(nob2)
                  if (all(post_ens == post_ens(1))) cycle obs_update
                 
                  ! Weights for computing moments
                  w2 = exp(-hwo(1:nanals,nob2)*ws)
                  w2 = w2 / sum(w2)
                  
! TEMP
!if ( one / sum(w2*w2) .lt. neff ) then
!  call pf_regularization(hwo(1:nanals,nob2)*ws, nanals, neff, em)
!  ws = ws * em
!  w2 = exp(-hwo(1:nanals,nob2)*ws)
!  w2 = w2 / sum(w2)
!  beta_y(nob2) = ws
!end if                

                  if (pf_merge /= 0 .or. pf_nmoments /= 2) then
                    ! DART merge (pf_tools pf_update or pf_update_qm), in double
                    xo8 = real(prior_ens,r_double)
                    m8 = sum(w2*xo8)
                    v8 = sum( w2*(xo8 - m8)**2 ) / (1.0_r_double - sum(w2*w2))
                    ens8 = real(post_ens,r_double)
                    es8 = xo8(indx)
                    if (pf_merge == 1) then
                      call index_sort(xo8, io, nanals)
                      call dart_pf_update_qm(ens8, m8, v8, incr8, nanals, real(taper_coeff*ws,r_double), &
                                             es8, xo8, w2, io)
                    else
                      call dart_pf_update(ens8, m8, v8, incr8, nanals, real(taper_coeff*ws,r_double), &
                                          es8, xo8, w2, pf_nmoments)
                    end if
                    ens8 = ens8 + incr8
                    m8 = sum(ens8)/real(nanals,r_double)
                    ensmean_obchunk(nob2) = real(m8,r_single)
                    anal_obchunk(1:nanals,nob2) = real(ens8 - m8,r_single)
                    cycle obs_update
                  end if

                  ! Calculate posterior mean
                  ens_mean = sum(w2*prior_ens)
                  ensmean_obchunk(nob2) = ens_mean
                  
                  ! Remove posterior mean
                  post_ens = post_ens - ens_mean
                  prior_ens = prior_ens - ens_mean
                  samp_ens = prior_ens(indx)

                  ! Modify taper coefficient with ws
                  taper_coeff = taper_coeff * ws

                  ens_var = sum( w2*prior_ens*prior_ens ) / (one - sum(w2*w2))
                  post_ens = taper_coeff*samp_ens + (one - taper_coeff)*post_ens

                  em = sum(post_ens)*r_nanals
                  d = post_ens - em
                  em = sum(d*d)*r_nanalsm1
                  
                  if (cf2_rescale(em, ens_var, ens_mean)) then
                    anal_obchunk(1:nanals,nob2) = d * sqrt(ens_var/em)
                  else
                    anal_obchunk(1:nanals,nob2) = d
                  endif

                end if ! first iteration
              end if ! check if update is needed
            end if ! check if within time cutoff
          end if ! check if in localization region
       end do obs_update ! obs update loop
!$omp end do
!$omp end parallel
      end if ! nf2 > 0 or nf > 0

      ! (t4 = state and obs-space updates of the ob, t5 = bin obs-space merges)
      t4 = t4 + mpi_wtime() - t1
      t1 = mpi_wtime()
      t5 = t5 + mpi_wtime() - t1
      t1 = mpi_wtime()

      ! Merge of a bin of several obs, after its last ob (update pass). The
      ! weights already include every ob of the bin, each with its own
      ! localization; the merge is localized about the bin centroid with the
      ! smallest scales of its members (DART assim_tools_mod.pf.f90 2305-2456).
      if (use_bins .and. niter == 2 .and. .not. single) then
        ib = bin_of(nob)
        if (bin_lastpos(ib) == nobx) then
          ibm = bin_med(ib)
          npb = iprocob(ibm)
          do_bin = .true.
          if (rflag(nobx) == 1) then
            rused(npb+1) = rused(npb+1) + 1
            indx = idx_all(1:nanals,rdispls(npb+1)+rused(npb+1))
            nbmres = nbmres + 1
          else if (rflag(nobx) == -1) then
            ! the bin's ob is finished (beta_y = 0): no merge (DART)
            do_bin = .false.
            nbmfin = nbmfin + 1
          else if (pf_merge_unresampled) then
            do nn = 1, nanals
              indx(nn) = nn
            end do
          else
            do_bin = .false.
            nbmskip = nbmskip + 1
          end if

          if (do_bin) then
            nbmdone = nbmdone + 1

            ! This task's grid points and obs close to the centroid (cached)
            if (.not. binc_done(ib)) then
              corrsqr = bin_corrsq(ib)
              corrlengthinv = one/corrsqr
              nf2b = 0
              if (kdgrid) then
                call kdtree2_r_nearest(tp=kdtree_grid,qv=bin_xyz(:,ib),r2=corrsqr,&
                     nfound=nf2b,nalloc=numptsperproc(nproc+1),results=bres1)
              else
                do npt=1,numptsperproc(nproc+1)
                  r = sum( (bin_xyz(:,ib)-grdloc_chunk(:,npt))**2, 1 )
                  if (r < corrsqr) then
                    nf2b = nf2b + 1
                    bres1(nf2b)%idx = npt
                    bres1(nf2b)%dis = r
                  end if
                end do
              end if
              nfb = 0
              if (kdobs) then
                call kdtree2_r_nearest(tp=kdtree_obs,qv=bin_xyz(:,ib),r2=corrsqr,&
                     nfound=nfb,nalloc=numobsperproc(nproc+1),results=bres2)
              else
                do nob1=1,numobsperproc(nproc+1)
                  r = sum( (bin_xyz(:,ib)-obloc_chunk(:,nob1))**2, 1 )
                  if (r < corrsqr) then
                    nfb = nfb + 1
                    bres2(nfb)%idx = nob1
                    bres2(nfb)%dis = r
                  end if
                end do
              end if
              allocate(binc(ib)%sidx(nf2b),binc(ib)%stap(nf2b))
              n = 0
              do jj=1,nf2b
                dist = taper(sqrt(bres1(jj)%dis*corrlengthinv))
                if (dist > zero) then
                  n = n + 1
                  binc(ib)%sidx(n) = bres1(jj)%idx
                  binc(ib)%stap(n) = dist
                end if
              end do
              binc(ib)%ns = n
              allocate(binc(ib)%oidx(nfb),binc(ib)%otap(nfb))
              n = 0
              do jj=1,nfb
                nob2 = bres2(jj)%idx
                ! ozone bins only merge ozone obs (univaroz)
                if (bin_oz(ib) .and. obtype(indxproc_obs(nproc+1,nob2))(1:3) .ne. ' oz') cycle
                dist = taper(sqrt(bres2(jj)%dis*corrlengthinv))
                if (dist > zero) then
                  n = n + 1
                  binc(ib)%oidx(n) = nob2
                  binc(ib)%otap(n) = dist
                end if
              end do
              binc(ib)%no = n
              binc_done(ib) = .true.
            end if

            lnsiglinv = one/bin_lnsigl(ib)
            obtimelinv = one/bin_obtimel(ib)
            if (bin_oz(ib) .and. oz_ind > 0) then
              nn1 = (oz_ind-1)*nlevs+1
              nn2 = oz_ind*nlevs
            else
              nn1 = 1
              nn2 = ncdim
            end if

            ! State merges (beta and localization as in the ob updates above),
            ! parallel over (grid point, pressure level) as the ob updates, the
            ! moment weights computed once per level
            do nb=1,nbackgrounds
              obt = abs(bin_time(ib)-(nhr_anal(nb)-fhr_assim))
              ttap(nb) = taper(obt*obtimelinv)
            end do
!$omp parallel do collapse(2) schedule(dynamic,4) private(jj,nl,i,nb,k,nn,lnsig,tv,taper_coeff,ws,w2,w2ok)
            do jj=1,binc(ib)%ns
              do nl=1,nlevs_pres
                i = binc(ib)%sidx(jj)
                do nb=1,nbackgrounds
                  taper_coeff = binc(ib)%stap(jj)*ttap(nb)*pf_alpha
                  tv = zero
                  lnsig = abs(lnp_chunk(i,nl)-bin_lnp(ib))
                  if (vband) lnsig = max(0.0_r_single, lnsig - bin_h(ib))
                  if (lnsig < bin_lnsigl(ib)) tv = taper_coeff*taper(lnsig*lnsiglinv)
                  ws = beta_x(i,nl,nb)
                  if (.not. (tv*ws > taper_thresh)) cycle
                  w2ok = .false.
                  do k=1,nvl(nl)
                    nn = lvar(k,nl)
                    if (nn < nn1 .or. nn > nn2) cycle
                    if (.not. w2ok) then
                      w2 = exp(-wo(1:nanals,i,nl,nb)*ws)
                      w2 = w2 / sum(w2)
                      w2ok = .true.
                    end if
                    call pf_merge_colw(prior_chunk(1:nanals,i,nn,nb), ensmean_chunk_prior_temp(i,nn,nb), &
                                       anal_chunk(1:nanals,i,nn,nb), ensmean_chunk(i,nn,nb), &
                                       w2, tv*ws, indx, pf_bounds .and. lbnd_pf(nn))
                  end do
                end do
              end do
            end do
!$omp end parallel do
            t4 = t4 + mpi_wtime() - t1
            t1 = mpi_wtime()

            ! Obs-space merges
!$omp parallel do schedule(dynamic,1) private(jj,nob2,lnsig,obt,taper_coeff,ws)
            do jj=1,binc(ib)%no
              nob2 = binc(ib)%oidx(jj)
              ws = beta_y(nob2)
              if ( ws .lt. taper_thresh ) cycle
              lnsig = abs(bin_lnp(ib)-oblnp_chunk(nob2))
              if (vband) lnsig = max(0.0_r_single, lnsig - (bin_h(ib) + obh_chunk(nob2)))
              if (lnsig .ge. bin_lnsigl(ib)) cycle
              obt = abs(bin_time(ib)-obtime_chunk(nob2))
              if (obt .ge. bin_obtimel(ib)) cycle
              taper_coeff = binc(ib)%otap(jj)*taper(lnsig*lnsiglinv)*taper(obt*obtimelinv)*pf_alpha
              if ( taper_coeff .gt. taper_thresh ) then
                call pf_merge_col(anal_obchunk_prior(1:nanals,nob2), ensmean_obchunk_prior(nob2), &
                                  anal_obchunk(1:nanals,nob2), ensmean_obchunk(nob2), &
                                  hwo(1:nanals,nob2), ws, taper_coeff*ws, indx)
              end if
            end do
!$omp end parallel do
            t5 = t5 + mpi_wtime() - t1
            t1 = mpi_wtime()
          end if
        end if
      end if

      ! Reset hw
      hw = zero
     
! JPOTERJOY: sanity check
!if (nproc .eq. npob .and. lastiter) then
!  nob1 = indxob_chunk(nob)
!  print *, 'ob:',ob(nob)
!  print *, 'ob err:',oberrvaruse(nob)
!  print *, 'hwo:',hwo(:,nob1)
!  print *, 'hw:',hw
!  print *, 'indx:',indx
!  print *, 'hx prior:',anal_obchunk_prior(:,nob1) + ensmean_obchunk_prior(nob1)
!  print *, 'hx post:',anal_obchunk(:,nob1) + ensmean_obchunk(nob1)
!end if
 
    end do obsloop ! loop over obs to assimilate

    if (allocated(idx_all)) deallocate(idx_all)

    if (niter == 1) then

      tq = mpi_wtime()

      ! pf_diag: active (non-zero residual) variables and their untempered
      ! Neff before the residuals are updated (print only)
      if (pf_diag) then
        dg = zero
        allocate(actx(npts_max,nlevs_pres,nbackgrounds),acty(nobs_max))
        actx = .false.
        acty = .false.
        do nb=1,nbackgrounds
          do nn=1,nlevs_pres
            do i=1,numptsperproc(nproc+1)
              dg(1) = dg(1) + one
              if ( res_x(i,nn,nb) > taper_thresh ) then
                actx(i,nn,nb) = .true.
                dg(2) = dg(2) + one
                wd = exp(-real(wo(1:nanals,i,nn,nb),r_double))
                wd = wd / sum(wd)
                dg(5) = dg(5) + one / (sum(wd*wd)*nanals)
              end if
            end do
          end do
        end do
        do nob1=1,numobsperproc(nproc+1)
          dg(8) = dg(8) + one
          if ( res_y(nob1) > taper_thresh ) then
            acty(nob1) = .true.
            dg(9) = dg(9) + one
            wd = exp(-real(hwo(1:nanals,nob1),r_double))
            wd = wd / sum(wd)
            dg(12) = dg(12) + one / (sum(wd*wd)*nanals)
          end if
        end do
      end if

      ! pf_dump: -log weight columns of active state and obs variables of the
      ! first iteration (every 37th with non-uniform weights), before beta
      if (pf_dump > 0 .and. outniter == 1 .and. nproc == 0) then
        allocate(dmp(nanals,pf_dump))
        open(919,file='pf_dump.bin',form='unformatted',access='stream',status='replace')
        write(919) int(nanals,4), real(neff,4)
        ndmp = 0
        nsel = 0
        dmpx: do nb=1,nbackgrounds
          do nn=1,nlevs_pres
            do i=1,numptsperproc(nproc+1)
              if ( res_x(i,nn,nb) > taper_thresh .and. maxval(wo(1:nanals,i,nn,nb)) > zero ) then
                nsel = nsel + 1
                if (mod(nsel,37) == 0) then
                  ndmp = ndmp + 1
                  dmp(:,ndmp) = wo(1:nanals,i,nn,nb)
                  if (ndmp == pf_dump) exit dmpx
                end if
              end if
            end do
          end do
        end do dmpx
        write(919) int(ndmp,4)
        write(919) dmp(:,1:ndmp)
        ndmp = 0
        nsel = 0
        do nob1=1,numobsperproc(nproc+1)
          if ( res_y(nob1) > taper_thresh .and. maxval(hwo(1:nanals,nob1)) > zero ) then
            nsel = nsel + 1
            if (mod(nsel,37) == 0) then
              ndmp = ndmp + 1
              dmp(:,ndmp) = hwo(1:nanals,nob1)
              if (ndmp == pf_dump) exit
            end if
          end if
        end do
        write(919) int(ndmp,4)
        write(919) dmp(:,1:ndmp)
        deallocate(dmp)
      end if

      ! Calculate regularization terms
      if (nproc == 0) then
        write(6,*) 'Calculating obs space regularization factors'
      end if

!$omp parallel do schedule(dynamic,1) private(nob1,ws,bd)
      
      do nob1=1,numobsperproc(nproc+1)

        if ( res_y(nob1) > taper_thresh ) then

          if (pf_beta_solver == 1) then
            call dart_pf_regularization(real(hwo(:,nob1),r_double), nanals, real(neff,r_double), bd)
            ws = real(bd,r_single)
          else
            call pf_regularization(hwo(:,nob1), nanals, neff, ws)
          end if

          ! Track residual of beta factors
          if (res_y(nob1) - ws < taper_thresh) then
            beta_y(nob1) = res_y(nob1)
            res_y(nob1) = zero
          else
            beta_y(nob1) = ws
            res_y(nob1) = res_y(nob1) - ws
          endif
           
        else

          beta_y(nob1) = zero
  
       end if
            
      end do

!$omp end parallel do

      ! Find global max residual over the real obs only: res_y is padded to
      ! nobs_max and the padded entries stay at 1 - min_res. As in DART, the
      ! tempering stops on the obs-space residuals (state residuals are not tested).
      max_res = zero
      if (numobsperproc(nproc+1) > 0) max_res = maxval(res_y(1:numobsperproc(nproc+1)))
      call mpi_allreduce(max_res,ws,1,mpi_real4,mpi_max,mpi_comm_world,ierr)
      max_res = ws

      ! Calculate regularization terms
      if (nproc == 0) then
        write(6,*) 'Calculating state space regularization factors'
      end if

!$omp parallel do schedule(dynamic,1) private(nb,nn,i,ws,bd)

      do i=1,npts_max
        do nn=1,nlevs_pres
          do nb=1,nbackgrounds

            if ( res_x(i,nn,nb) > taper_thresh ) then

              if (pf_beta_solver == 1) then
                call dart_pf_regularization(real(wo(:,i,nn,nb),r_double), nanals, real(neff,r_double), bd)
                ws = real(bd,r_single)
              else
                call pf_regularization(wo(:,i,nn,nb), nanals, neff, ws)
              end if

              ! Track residual of beta factors
              if (res_x(i,nn,nb) - ws < taper_thresh) then
                beta_x(i,nn,nb) = res_x(i,nn,nb)
                res_x(i,nn,nb) = zero
              else
                beta_x(i,nn,nb) = ws
                res_x(i,nn,nb) = res_x(i,nn,nb) - ws
              end if

            else

              beta_x(i,nn,nb) = zero

            end if

          end do
        end do
      end do

!$omp end parallel do
      
      if (nproc .eq. 0) write(*,*) 'Current max residual:',max_res
!      if (nproc .eq. 0) write(*,*) 'hwo(1,:):',hwo(1,:)
!      if (nproc .eq. 0) write(*,*) 'beta_y:',beta_y

      ! pf_diag: beta statistics of the active variables, residuals after this
      ! pass. State "variables" are (grid point, pressure level, time) weight
      ! columns shared by all variables on that level.
      if (pf_diag) then
        dgm = zero
        do nb=1,nbackgrounds
          do nn=1,nlevs_pres
            do i=1,numptsperproc(nproc+1)
              if (actx(i,nn,nb)) then
                dg(3) = dg(3) + beta_x(i,nn,nb)
                if (beta_x(i,nn,nb) < one) dg(4) = dg(4) + one
                if (beta_x(i,nn,nb) <= zero) dg(15) = dg(15) + one
              end if
              if ( res_x(i,nn,nb) <= taper_thresh ) dg(6) = dg(6) + one
              dg(7) = dg(7) + res_x(i,nn,nb)
              dgm(1) = max(dgm(1), real(res_x(i,nn,nb),r_double))
            end do
          end do
        end do
        do nob1=1,numobsperproc(nproc+1)
          if (acty(nob1)) then
            dg(10) = dg(10) + beta_y(nob1)
            if (beta_y(nob1) < one) dg(11) = dg(11) + one
            if (beta_y(nob1) <= zero) dg(16) = dg(16) + one
          end if
          if ( res_y(nob1) <= taper_thresh ) dg(13) = dg(13) + one
          dg(14) = dg(14) + res_y(nob1)
          dgm(2) = max(dgm(2), real(res_y(nob1),r_double))
        end do
        deallocate(actx,acty)
        call mpi_allreduce(dg,dgs,16,mpi_real8,mpi_sum,mpi_comm_world,ierr)
        call mpi_allreduce(dgm,dgmx,2,mpi_real8,mpi_max,mpi_comm_world,ierr)
        if (nproc == 0) then
          if (outniter == 1) write(6,'(a)') ' PFDIAG columns: n, n_active (residual > 0 at start of pass; the others are'// &
               ' skipped), mean beta, frac beta<1, mean untempered Neff/Ne, n beta=0 (skipped in'// &
               ' update pass), then after this pass: n finished, mean residual, max residual'
          write(6,'(a,i3,a,2(1x,i9),3(1x,f9.6),2(1x,i9),2(1x,f9.6))') ' PFDIAG it',outniter,' state', &
               nint(dgs(1)),nint(dgs(2)),dgs(3)/max(dgs(2),one),dgs(4)/max(dgs(2),one), &
               dgs(5)/max(dgs(2),one),nint(dgs(15)),nint(dgs(6)),dgs(7)/max(dgs(1),one),dgmx(1)
          write(6,'(a,i3,a,2(1x,i9),3(1x,f9.6),2(1x,i9),2(1x,f9.6))') ' PFDIAG it',outniter,' obs  ', &
               nint(dgs(8)),nint(dgs(9)),dgs(10)/max(dgs(9),one),dgs(11)/max(dgs(9),one), &
               dgs(12)/max(dgs(9),one),nint(dgs(16)),nint(dgs(13)),dgs(14)/max(dgs(8),one),dgmx(2)
        end if
      end if

      tp(10) = mpi_wtime() - tq
      
    end if  ! first iteration
    
    ! JPOTERJOY: sanity check
    !if (nproc .eq. 0) then
    !  do n = 1,nobs_max
    !    hw = one / sum( hwo(:,n)**2 )
    !    print *, n,'min Neff:',minval(hw),'sum hwo:',sum(hw)
    !  end do
    !end if
  
    ! pf_dump: state columns (prior, current particles, -log weights, beta) of
    ! the first iteration after the update pass, before KDDM (every 37th with
    ! beta > 0, non-uniform weights and non-constant particles)
    if (pf_dump > 0 .and. outniter == 1 .and. lastiter .and. nproc == 0) then
      allocate(dmp(3*nanals+1,pf_dump))
      ndmp = 0
      nsel = 0
      dmpc: do nb=1,nbackgrounds
        do nn=1,ncdim
          nnn=index_pres(nn)
          do i=1,numptsperproc(nproc+1)
            if ( beta_x(i,nnn,nb) > taper_thresh .and. maxval(wo(1:nanals,i,nnn,nb)) > zero ) then
              prior_ens = prior_chunk(1:nanals,i,nn,nb) + ensmean_chunk_prior_temp(i,nn,nb)
              post_ens = anal_chunk(1:nanals,i,nn,nb) + ensmean_chunk(i,nn,nb)
              if (all(prior_ens == prior_ens(1)) .or. all(post_ens == post_ens(1))) cycle
              nsel = nsel + 1
              if (mod(nsel,37) == 0) then
                ndmp = ndmp + 1
                dmp(1:nanals,ndmp) = prior_ens
                dmp(nanals+1:2*nanals,ndmp) = post_ens
                dmp(2*nanals+1:3*nanals,ndmp) = wo(1:nanals,i,nnn,nb)
                dmp(3*nanals+1,ndmp) = beta_x(i,nnn,nb)
                if (ndmp == pf_dump) exit dmpc
              end if
            end if
          end do
        end do
      end do dmpc
      write(919) int(ndmp,4)
      write(919) dmp(:,1:ndmp)
      close(919)
      deallocate(dmp)
    end if

    ! Additional corrections to state variables using KDDM
    if (pf_kddm > 0 .and. lastiter) then

      tq = mpi_wtime()

      if (nproc .eq. 0) then
        call date_and_time( date, time )
        write(msgstring,*) 'KDDM begin time: ',time(1:2),':',time(3:4),':',time(5:6)
        write(6,'(A)') trim(msgstring)
      endif

      ! Loop through everything in obs array
!$omp parallel do schedule(dynamic,1) private(nob1,prior_ens,post_ens,w2,ws,incr8)
      obs_kddm: do nob1=1,numobsperproc(nproc+1)

        ws = beta_y(nob1)
        if ( ws .lt. taper_thresh ) cycle obs_kddm

        prior_ens = anal_obchunk_prior(:,nob1) + ensmean_obchunk_prior(nob1)
        post_ens = anal_obchunk(:,nob1) + ensmean_obchunk(nob1)
                
        w2 = exp(-hwo(:,nob1)*ws)
        w2 = w2/sum(w2)

        if (any(w2 /= w2(1))) then

          ! DART trigger: only where the posterior leaves the prior range
          if (pf_kddm_all == 0) then
            if ( .not. ( maxval(post_ens) > maxval(prior_ens) .or. &
                         minval(post_ens) < minval(prior_ens) ) ) cycle obs_kddm
          end if

!          call pf_kddm_update(post_ens,prior_ens,w2,nanals,pf_bwnorm)
          if (pf_kddm == 1 .and. pf_kddm_dart == 0) then
            call pf_kddm_update2(post_ens,prior_ens,w2)
          else
            call dart_pf_kddm_update(real(post_ens,r_double), real(prior_ens,r_double), w2, nanals, &
                                     pf_kddm, real(pf_bwnorm,r_double), incr8)
            post_ens = real(real(post_ens,r_double) + incr8, r_single)
          end if
           
          if (any(post_ens /= post_ens(1))) then
            ensmean_obchunk(nob1) = sum(post_ens)*r_nanals
            anal_obchunk(:,nob1) = post_ens - ensmean_obchunk(nob1)
          endif

        endif

      end do obs_kddm
!$omp end parallel do
  
      ! Loop through everything in state array
!$omp parallel do schedule(dynamic,1) private(i,nn,nnn,n,nb,prior_ens,post_ens,samp_ens,w2,em,ws,incr8)
      do i=1,npts_max
        do nb=1,nbackgrounds        
          state_kddm: do nn=1,ncdim

            ! Get index in weighting matrix
            nnn=index_pres(nn)

            ws = beta_x(i,nnn,nb)
            if ( ws .lt. taper_thresh ) cycle state_kddm

            prior_ens = prior_chunk(1:nanals,i,nn,nb) + ensmean_chunk_prior_temp(i,nn,nb)
            post_ens = anal_chunk(1:nanals,i,nn,nb) + ensmean_chunk(i,nn,nb)

            w2 = exp(-wo(1:nanals,i,nnn,nb)*ws)
            w2 = w2/sum(w2)  

            if (any(w2 /= w2(1))) then

              ! DART trigger: only where the posterior leaves the prior range
              if (pf_kddm_all == 0) then
                if ( .not. ( maxval(post_ens) > maxval(prior_ens) .or. &
                             minval(post_ens) < minval(prior_ens) ) ) cycle state_kddm
              end if

!              call pf_kddm_update(post_ens,prior_ens,w2,nanals,pf_bwnorm)
              samp_ens = post_ens   ! pf_bounds: pre-KDDM values
              if (pf_kddm == 1 .and. pf_kddm_dart == 0) then
                call pf_kddm_update2(post_ens,prior_ens,w2)
              else
                call dart_pf_kddm_update(real(post_ens,r_double), real(prior_ens,r_double), w2, nanals, &
                                         pf_kddm, real(pf_bwnorm,r_double), incr8)
                post_ens = real(real(post_ens,r_double) + incr8, r_single)
              end if
              ! pf_bounds: a tracer value KDDM (either routine) pushes below 0 (mode 1:
              ! keeps its pre-KDDM value; mode 2: clip + rescale to the KDDM mean)
              if (pf_bounds) then
                if (lbnd_pf(nn)) then
                  if (pf_bounds_mode == 2) then
                    incr8 = real(post_ens,r_double)
                    call pf_bound_col(incr8, real(samp_ens,r_double))
                    post_ens = real(incr8,r_single)
                  else
                    where (post_ens < 0.0_r_single .and. samp_ens >= 0.0_r_single) post_ens = samp_ens
                  end if
                end if
              end if
              
              if (any(post_ens /= post_ens(1))) then
                em = sum(post_ens) * r_nanals
                ensmean_chunk(i,nn,nb) = em
                anal_chunk(1:nanals,i,nn,nb) = post_ens - em
              endif

            endif

          enddo state_kddm

        enddo

      enddo
!$omp end parallel do

      if (nproc .eq. 0) then
        call date_and_time( date, time )
        write(msgstring,*) 'KDDM end time: ',time(1:2),':',time(3:4),':',time(5:6)
        write(6,'(A)') trim(msgstring)
      endif

      tp(11) = mpi_wtime() - tq

    endif ! KDDM step

    t6 = t6 + mpi_wtime() - t1
  
    ! Additional bookkeeping following serial assimilation
    tend = mpi_wtime()
    if (nproc .eq. 0) then

      write(6,8003) niter,'timing on proc',nproc,' = ',tend-tbegin,t2,t3,t4,t5,t6
     
      nuse = 0
      do nob1=1,ncount
        nob = indxassim(nob1)
        if (iskip(nob) .ne. 1) then
          nuse = nuse + 1
        endif
      enddo
      nskip = nobstot-nuse

      if (lastiter) then
        print *,nskip,' out of',nobstot,'obs skipped,',nuse,' obs used'
        print *,nsame,' out of',nobstot,'have same location'
        print *,nrej,' obs rejected by varqc'
        if (pf_diag .or. .not. pf_merge_unresampled .or. use_bins) &
          write(6,'(a,i3,a,i9,a,i9,a,i9,a,i9)') ' PFMERGE it',outniter,' merges',nmdone, &
               ' (resampled',nmres,'), skipped (not resampled)',nmskip,', skipped (finished, beta_y=0)',nmfin
        if (use_bins) &
          write(6,'(a,i3,a,i9,a,i9,a,i9,a,i9)') ' PFMERGE it',outniter,' bin merges',nbmdone, &
               ' (resampled',nbmres,'), skipped (not resampled)',nbmskip,', skipped (finished, beta_y=0)',nbmfin
      end if
      
    endif
    8003  format(i2,1x,a14,1x,i5,1x,a3,9(f7.2,1x))

    t1 = mpi_wtime()
    tq = t1

    ! distribute the O-A stats to all processors.
    buffertmp=zero
    do nob1=1,numobsperproc(nproc+1)
      nob2=indxproc_obs(nproc+1,nob1)
      buffertmp(nob2) = ensmean_obchunk(nob1)
    enddo

    call mpi_allreduce(buffertmp,obfit_post,nobstot,mpi_real4,mpi_sum,mpi_comm_world,ierr)

    ! JPOTERJOY: sanity check
    !if (nproc == 0 .and. lastiter) then
    !  do nob1=1,nobstot
    !    write(*,*)'nob: ',nob1,'hx:',obfit_post(nob1),'y:',ob(nob1)
    !  end do
    !end if
  
    obfit_post = ob - obfit_post
    if (nproc == 0) print *,'time to broadcast obfit_post = ',mpi_wtime()-t1,' secs, niter =',niter

    ! distribute the HPaHT stats to all processors.
    t1 = mpi_wtime()
    buffertmp=zero
    do nob1=1,numobsperproc(nproc+1)
      nob2=indxproc_obs(nproc+1,nob1)
      buffertmp(nob2) = sum(anal_obchunk(:,nob1)**2)*r_nanalsm1
    end do
   
    call mpi_allreduce(buffertmp,obsprd_post,nobstot,mpi_real4,mpi_sum,mpi_comm_world,ierr)

    if (nproc == 0) print *,'time to broadcast obsprd_post = ',mpi_wtime()-t1
    tp(12) = mpi_wtime() - tq

    ! pf_profile: max (and mean) over tasks of the times of this pass (print only).
    ! state/obs = weight accumulation + merges (pass 1 has no merges); in the
    ! update pass tasks run through the obs loop unsynchronized, so load imbalance
    ! shows up as waiting in oa.
    if (pf_profile) then
      tp(6) = t2
      tp(7) = t3
      tp(8) = t4
      tp(9) = t5
      tp(13) = mpi_wtime() - tbegin + tp(1) + tp(2)
      call mpi_allreduce(tp,tpmax,ntp,mpi_real8,mpi_max,mpi_comm_world,ierr)
      call mpi_allreduce(tp,tpsum,ntp,mpi_real8,mpi_sum,mpi_comm_world,ierr)
      if (nproc == 0) then
        if (outniter == 1 .and. niter == 1) write(6,'(a,13(1x,a7))') ' PFPROF it pass      ', &
             (tpname(n),n=1,ntp)
        write(6,'(a,i3,1x,i2,a,13(1x,f7.2))') ' PFPROF',outniter,niter,' max  ',tpmax
        write(6,'(a,i3,1x,i2,a,13(1x,f7.2))') ' PFPROF',outniter,niter,' mean ',tpsum/numproc
      end if
    end if
    
    ! print innovation statistics for posterior on root task.
    if (nproc == 0 .and. niter == 2) then
      print *,'innovation statistics for current iteration:'
      call print_innovstats(obfit_post, obsprd_post)
    end if
    
    ! satellite bias correction update.

    ! NOTE: Coefficients are only estimated on first outer iteration.
  
    ! JPOTERJOY: uncomment for satellite bias correction
    !  if (nobs_sat > 0 .and. lupd_satbiasc .and. niter > 1 .and. outniter == 1) call update_biascorr(niter)  
  
  enddo ! niter loop

  if (max_res < taper_thresh) then
    if (nproc == 0) then
      write(msgstring, '(A,I3)') &
                        '   Total number of PF iterations: ',outniter
      write(6,'(A)') trim(msgstring)
    end if
    exit temperingloop
  end if

enddo temperingloop ! tempering loop


! optionally 'deflate' perturbations to reduce spread near top of model
if (taperanalperts) then
  do i=1,npts_max
    do nb=1,nbackgrounds
      do nn=1,ncdim
        nnn=index_pres(nn)
        if (nnn == nlevs+1) nnn=-1 ! 2d field
        if (nnn > 0) then
          anal_chunk(:,i,nn,nb) = taper_vert(nnn)*anal_chunk(:,i,nn,nb)
        endif
      enddo
    enddo
  enddo 
endif

! Prior variables that need to be updated if EnKF step follows LPF
if (min_res > zero) then
  anal_obchunk_prior = anal_obchunk
  buffertmp=zero
  do nob1=1,numobsperproc(nproc+1)
    nob2 = indxproc_obs(nproc+1,nob1)
    buffertmp(nob2) = ensmean_obchunk(nob1)
  end do
  call mpi_allreduce(buffertmp,ensmean_ob,nobstot,mpi_real4,mpi_sum,mpi_comm_world,ierr)
end if

!! TEMP
!!anal_chunk = zero
!!ensmean_chunk = zero
!!$omp parallel do schedule(dynamic,1) private(w2,i,nb,nn,nnn)
!do i=1,npts_max
!  do nb=1,nbackgrounds
!    do nn=1,ncdim
!      nnn=index_pres(nn)
!      if (beta_x(i,nnn,nb) .gt. zero) then
!        w2 = exp(-wo(1:nanals,i,nnn,nb)*beta_x(i,nnn,nb))
!        w2 = w2/sum(w2)
!      else
!        w2 = r_nanals
!      end if
!!      anal_chunk(1:nanals,i,nn,nb) = w2 - sum(w2)*r_nanals
!!      ensmean_chunk(i,nn,nb) = sum(w2)*r_nanals
!!      anal_chunk(1:nanals,i,nn,nb) = zero
!!      ensmean_chunk(i,nn,nb) = one / sum(w2**2)
!!      anal_chunk(1:nanals,i,nn,nb) = zero
!      ensmean_chunk(i,nn,nb) = beta_x(i,nnn,nb)
!!      ensmean_chunk(i,nn,nb) = res_x(i,nnn,nb)
!!      ensmean_chunk(i,nn,nb) = sqrt( sum( anal_chunk(1:nanals,i,nn,nb)*anal_chunk(1:nanals,i,nn,nb) ) * r_nanalsm1 )
!      anal_chunk(1:nanals,i,nn,nb) = zero
!   end do
!  end do
!end do
!!$omp end parallel do

! free local temporary arrays.
deallocate(ensmean_chunk_prior_temp)
deallocate(ensmean_obchunk_prior)
deallocate(taper_disob,taper_disgrd)
deallocate(prior_chunk)
deallocate(beta_x)
deallocate(beta_y)
deallocate(res_x)
deallocate(res_y)
deallocate(wo)
deallocate(hwo)
deallocate(hwop)
deallocate(colpos,iskip_g,hwop_loc,iskip_loc,ocounts,odispls,wcounts,wdispls)
deallocate(rflag,idx_loc,rcounts,rdispls,rused,icounts,idispls,pos_loc,needpos)
deallocate(fin_loc,fcounts,fdispls)
deallocate(finy_loc,finy_g,finy)
deallocate(nvl,lvar,ttap)

! these allocated in loadbal, no longer needed
if (min_res == 0.0) then
  deallocate(anal_obchunk)
  deallocate(anal_obchunk_prior)
end if
deallocate(sresults1,sresults2)
if (use_bins) then
  deallocate(bres1,bres2)
  if (allocated(bin_of)) &
    deallocate(bin_of,bin_n,bin_lastpos,bin_med,bin_xyz,bin_lnp,bin_time, &
               bin_corrsq,bin_lnsigl,bin_obtimel,bin_oz,bin_h,binc,binc_done,iskip_bins)
end if
deallocate(indxassim,buffertmp)

if (pf_profile) then
  tq = mpi_wtime() - tcall
  call mpi_allreduce(tq,tpmax(1),1,mpi_real8,mpi_max,mpi_comm_world,ierr)
  if (nproc == 0) write(6,'(a,f9.2,a,i3)') ' PFPROF pf_update call: max over tasks (s) ', &
       tpmax(1),'  outer iterations used ',min(outniter,maxoutiter)
end if

end subroutine pf_update

subroutine pf_bound_col(x, xs)
!------------------------------------------------------------------------
! pf_bounds: keep one column of a nonnegative tracer >= 0.
! mode 1: x < 0 takes xs (resampled particle). mode 2: if any x < 0, clip at 0
! and rescale by (pre-clip mean)/(clipped mean) (clip only if that mean <= 0).
!------------------------------------------------------------------------
real(r_double), intent(inout) :: x(nanals)
real(r_double), intent(in)    :: xs(nanals)
real(r_double) :: m0, mc
if (.not. any(x < 0.0_r_double)) return
if (pf_bounds_mode == 2) then
  m0 = sum(x)/real(nanals,r_double)
  x = max(x, 0.0_r_double)
  mc = sum(x)/real(nanals,r_double)
  if (m0 > 0.0_r_double .and. mc > 0.0_r_double) x = x*(m0/mc)
else
  where (x < 0.0_r_double) x = xs
end if
end subroutine pf_bound_col

subroutine pf_bounds_setup(lb)
!------------------------------------------------------------------------
! pf_bounds: lb(nn) = .true. for the control-vector columns of nonnegative
! tracers (q, oz, cw, ql, qi, qr, qs, qg).
!------------------------------------------------------------------------
logical, intent(out) :: lb(ncdim)
integer(i_kind) :: iv, m
character(len=2), parameter :: vn(8) = (/ 'q ','oz','cw','ql','qi','qr','qs','qg' /)
lb = .false.
if (.not. pf_bounds) return
do iv=1,8
  m = getindex(cvars3d, trim(vn(iv)))
  if (m <= 0) cycle
  lb(clevels(m-1)+1:clevels(m)) = .true.
end do
if (nproc == 0) write(6,'(a,i6,a,i2)') ' PFBOUNDS',count(lb),' bounded (>= 0) control-vector columns, mode',pf_bounds_mode
end subroutine pf_bounds_setup

subroutine pf_merge_col(prior_pert, prior_mean, pert, mean, wlog, ws, tc, indx)
!------------------------------------------------------------------------
! Merge of one column (state variable or ob prior) for a bin merge: the
! arithmetic of the per-ob merges in pf_update. prior_pert/prior_mean: the
! particles at the start of this tempering iteration, pert/mean: the current
! ones (updated), wlog: accumulated -log weights, ws: beta, tc: beta times the
! localization coefficient, indx: resampling indices.
!------------------------------------------------------------------------
real(r_single), intent(in)    :: prior_pert(nanals), prior_mean, wlog(nanals), ws, tc
real(r_single), intent(inout) :: pert(nanals), mean
integer(i_kind), intent(in)   :: indx(nanals)

real(r_double) :: w2(nanals)

! Weights for computing moments
w2 = exp(-wlog*ws)
w2 = w2 / sum(w2)

call pf_merge_colw(prior_pert, prior_mean, pert, mean, w2, tc, indx)

end subroutine pf_merge_col

subroutine pf_merge_colw(prior_pert, prior_mean, pert, mean, w2, tc, indx, bnd)
!------------------------------------------------------------------------
! pf_merge_col with the normalized moment weights w2 = exp(-wlog*ws)/sum
! given (computed once for all variables of a pressure level).
!------------------------------------------------------------------------
real(r_single), intent(in)    :: prior_pert(nanals), prior_mean, tc
real(r_double), intent(in)    :: w2(nanals)
real(r_single), intent(inout) :: pert(nanals), mean
integer(i_kind), intent(in)   :: indx(nanals)
logical, intent(in), optional :: bnd   ! pf_bounds: column of a nonnegative tracer

real(r_single) :: prior_ens(nanals), post_ens(nanals), samp_ens(nanals), d(nanals)
real(r_single) :: ens_mean, ens_var, em
real(r_double) :: xo8(nanals), ens8(nanals), es8(nanals), incr8(nanals), m8, v8
integer :: io(nanals)

prior_ens = prior_pert + prior_mean
if (all(prior_ens == prior_ens(1))) return
post_ens = pert + mean
if (all(post_ens == post_ens(1))) return

if (pf_merge /= 0 .or. pf_nmoments /= 2) then
  ! DART merge (pf_tools pf_update or pf_update_qm), in double
  xo8 = real(prior_ens,r_double)
  m8 = sum(w2*xo8)
  v8 = sum( w2*(xo8 - m8)**2 ) / (1.0_r_double - sum(w2*w2))
  ens8 = real(post_ens,r_double)
  es8 = xo8(indx)
  if (pf_merge == 1) then
    call index_sort(xo8, io, nanals)
    call dart_pf_update_qm(ens8, m8, v8, incr8, nanals, real(tc,r_double), es8, xo8, w2, io)
  else
    call dart_pf_update(ens8, m8, v8, incr8, nanals, real(tc,r_double), es8, xo8, w2, pf_nmoments)
  end if
  ens8 = ens8 + incr8
  if (present(bnd)) then
    if (bnd) call pf_bound_col(ens8, es8)
  end if
  m8 = sum(ens8)/real(nanals,r_double)
  mean = real(m8,r_single)
  pert = real(ens8 - m8,r_single)
  return
end if

! v1 algebra: posterior mean, blend, rescale to the posterior variance
ens_mean = sum(w2*prior_ens)
mean = ens_mean
post_ens = post_ens - ens_mean
prior_ens = prior_ens - ens_mean
samp_ens = prior_ens(indx)
ens_var = sum( w2*prior_ens*prior_ens ) / (one - sum(w2*w2))
post_ens = tc*samp_ens + (one - tc)*post_ens
em = sum(post_ens)*(one/float(nanals))
d = post_ens - em
em = sum(d*d)*(one/float(nanals-1))
if (cf2_rescale(em, ens_var, ens_mean)) then
  pert = d * sqrt(ens_var/em)
else
  pert = d
endif
! pf_bounds: keep merged tracer particles >= 0; the resampled particle is samp_ens + ens_mean
if (present(bnd)) then
  if (bnd) then
    ens8 = real(pert,r_double) + real(ens_mean,r_double)
    if (any(ens8 < 0.0_r_double)) then
      es8 = real(samp_ens,r_double) + real(ens_mean,r_double)
      call pf_bound_col(ens8, es8)
      m8 = sum(ens8)/real(nanals,r_double)
      mean = real(m8,r_single)
      pert = real(ens8 - m8,r_single)
    end if
  end if
end if

end subroutine pf_merge_colw

pure logical function cf2_rescale(em, ens_var, ens_mean)
!------------------------------------------------------------------------
! v1/CF2 merge (pf_merge = 0, pf_nmoments = 2): rescale the blended
! perturbations (sample variance em) to the posterior variance ens_var only
! if their spread is above roundoff. With pf_abs_floors = .false. (default)
! the test is relative to the variable's scale (10 single-precision ulps of
! max(|mean|, posterior std)); the absolute epsilon (1.19e-7) used before
! skipped the rescale for every variable whose variance is below that in
! its own units (q in kg/kg, ozone, cloud), so their spread shrank at each
! merge. pf_abs_floors = .true. keeps the old absolute test.
!------------------------------------------------------------------------
real(r_single), intent(in) :: em, ens_var, ens_mean
real(r_single) :: scl
if (pf_abs_floors) then
  cf2_rescale = em .gt. epsilon(em)
else
  scl = 10.0_r_single*epsilon(em)*max(abs(ens_mean), sqrt(max(ens_var,0.0_r_single)), tiny(em))
  cf2_rescale = em .gt. scl*scl
end if
end function cf2_rescale

subroutine pf_vloc_setup()
!------------------------------------------------------------------------
! Half-widths of the banded radiance vertical localization (pf_vloc_mode = 1),
! once per run: obh(nob) = the half-width of the radiance's sensor family
! (obtype up to its first '_', matched with pf_vloc_sensors; otherwise
! pf_vloc_halfwidth_default), 0 for conventional and ozone obs; obvc(nob) = its
! satinfo row (indxsat: sensor, platform and channel) if obh > 0, else 0; with
! pf_vloc_bin = 1 its family (index in pf_vloc_sensors, pf_vloc_maxsens+1 for
! the default half-width) instead of the satinfo row.
!------------------------------------------------------------------------
integer(i_kind) :: nob, nob1, i, k, ns
integer(i_kind) :: nfam
character(len=20) :: fam
character(len=20), allocatable :: famname(:)
integer(i_kind), allocatable :: famcount(:)
real(r_single), allocatable :: famh(:)

vband = pf_vloc_mode == 1
if (.not. vband) return
if (allocated(obh)) then
  if (size(obh) == nobstot .and. size(obh_chunk) == max(1,numobsperproc(nproc+1))) return
  deallocate(obh, obh_chunk, obvc)
end if
allocate(obh(nobstot), obvc(nobstot), obh_chunk(max(1,numobsperproc(nproc+1))))
obh = zero
obvc = 0
allocate(famname(nobs_sat+1), famcount(nobs_sat+1), famh(nobs_sat+1))
nfam = 0
do nob = nobs_conv+nobs_oz+1, nobstot
  ns = nob - (nobs_conv+nobs_oz)
  k = index(obtype(nob), '_')
  if (k > 1) then
    fam = obtype(nob)(1:k-1)
  else
    fam = obtype(nob)
  end if
  obh(nob) = pf_vloc_halfwidth_default
  k = pf_vloc_maxsens + 1
  do i = 1, size(pf_vloc_sensors)
    if (len_trim(pf_vloc_sensors(i)) == 0) cycle
    if (trim(adjustl(pf_vloc_sensors(i))) == trim(adjustl(fam))) then
      obh(nob) = pf_vloc_halfwidth(i)
      k = i
      exit
    end if
  end do
  if (obh(nob) > zero) then
    if (pf_vloc_bin == 1) then
      obvc(nob) = k
    else
      obvc(nob) = indxsat(ns)
    end if
  end if
  if (nproc == 0) then
    do i = 1, nfam
      if (famname(i) == fam) exit
    end do
    if (i > nfam) then
      nfam = nfam + 1
      famname(nfam) = fam
      famcount(nfam) = 0
      famh(nfam) = obh(nob)
    end if
    famcount(i) = famcount(i) + 1
  end if
end do
do nob1 = 1, numobsperproc(nproc+1)
  obh_chunk(nob1) = obh(indxproc_obs(nproc+1,nob1))
end do
if (nproc == 0) then
  write(6,'(a,i9,a,i9,a)') ' PFVLOC banded radiance localization: ',count(obh > zero), &
       ' of ',nobs_sat,' radiances banded'
  do i = 1, nfam
    write(6,'(a,a20,a,i9,a,f6.3)') ' PFVLOC family ',famname(i),' obs ',famcount(i), &
         ' half-width (ln p) ',famh(i)
  end do
end if
deallocate(famname, famcount, famh)

end subroutine pf_vloc_setup

subroutine pf_make_bins(indxassim, iskip, nbins, bin_of, bin_n, bin_lastpos, bin_med, &
                        bin_xyz, bin_lnp, bin_time, bin_corrsq, bin_lnsigl, bin_obtimel, bin_oz, bin_h)
!------------------------------------------------------------------------
! Bins of nearby obs for the merges (pf_bin_rho > 0); the GSI form of DART
! pf_make_bins (assim_tools_mod.pf.f90 3826-4039, LPF 747a7e45f). Every task
! forms the same bins from the global obloc (unit vectors), oblnp, obtime and
! localization scales. Obs are taken in loop order (indxassim), skipped obs
! (iskip = 1) are not binned (bin_of = 0). An ob joins the lowest-numbered bin
! of its class (with univaroz ozone obs only with ozone obs; with
! pf_bin_sametype only the same obtype; with pf_vloc_mode = 1 a banded
! radiance only with obs of its channel or family, obvc) whose centroid has the coefficient
!   taper(chord/corrlength) * taper(|dlnp|/lnsigl) * taper(|dt|/obtimel)
! >= pf_bin_rho with it, each scale the smaller of the ob's and the bin's (the
! bin's = the smallest of its members), otherwise it starts a new bin. The
! centroid (members weighted equally: normalized mean unit vector, mean log-p,
! mean time) is updated as obs join. The most central member (largest
! coefficient with the final centroid, first in loop order on ties) gives the
! bin's resampling weights. Bins are found through a grid of cubic cells on
! the unit vector of their centroid (side >= the largest chord at which the
! horizontal taper can reach pf_bin_rho), so only the 27 cells around an ob
! are searched.
!------------------------------------------------------------------------
integer(i_kind), intent(in)  :: indxassim(nobstot), iskip(nobstot)
integer(i_kind), intent(out) :: nbins
integer(i_kind), allocatable, intent(out) :: bin_of(:), bin_n(:), bin_lastpos(:), bin_med(:)
real(r_single), allocatable, intent(out) :: bin_xyz(:,:), bin_lnp(:), bin_time(:), &
                                            bin_corrsq(:), bin_lnsigl(:), bin_obtimel(:)
logical, allocatable, intent(out) :: bin_oz(:)
real(r_single), allocatable, intent(out) :: bin_h(:)

real(r_double), allocatable :: ssum(:,:)
real(r_single), allocatable :: best(:), xyz(:,:), blnp(:), btime(:), bcsq(:), blns(:), bobt(:)
integer(i_kind), allocatable :: n(:), lastpos(:), med(:), first(:)
logical, allocatable :: boz(:)
integer(i_kind), allocatable :: head(:), nxt(:), prv(:), cellb(:)
real(r_double) :: lo, hi, mid, hcell, rr
real(r_single) :: rho, maxcsq
integer(i_kind) :: nobx, nob, b, sel, ncell, ic(3), cnew, jx, jy, jz, i, nmulti, nmo, nmax
integer(i_kind) :: hist(6)
logical :: isoz

allocate(bin_of(nobstot))
allocate(ssum(5,nobstot), best(nobstot), xyz(3,nobstot), blnp(nobstot), btime(nobstot), &
         bcsq(nobstot), blns(nobstot), bobt(nobstot), n(nobstot), lastpos(nobstot), &
         med(nobstot), first(nobstot), boz(nobstot), nxt(nobstot), prv(nobstot), cellb(nobstot))

! Largest normalized distance at which the taper reaches pf_bin_rho
lo = 0.0_r_double
hi = 1.0_r_double
do i = 1, 60
  mid = 0.5_r_double*(lo + hi)
  if (taper(real(mid,r_single)) >= pf_bin_rho) then
    lo = mid
  else
    hi = mid
  end if
end do
maxcsq = zero
do nob = 1, nobstot
  if (iskip(nob) /= 1) maxcsq = max(maxcsq, corrlengthsq(nob))
end do
hcell = hi*sqrt(real(maxcsq,r_double))*1.01_r_double + 1.0e-6_r_double
ncell = max(1, min(200, int(2.0_r_double/hcell)))
allocate(head(ncell**3))
head = 0

nbins = 0
bin_of = 0
do nobx = 1, nobstot
  nob = indxassim(nobx)
  if (iskip(nob) == 1) cycle
  isoz = univaroz .and. obtype(nob)(1:3) == ' oz'

  ! First (lowest-numbered) bin in the cells around the ob that takes it
  sel = 0
  call bin_cell(obloc(:,nob), ic)
  do jz = max(0, ic(3)-1), min(ncell-1, ic(3)+1)
    do jy = max(0, ic(2)-1), min(ncell-1, ic(2)+1)
      do jx = max(0, ic(1)-1), min(ncell-1, ic(1)+1)
        b = head(1 + jx + ncell*(jy + ncell*jz))
        do while (b > 0)
          if (sel == 0 .or. b < sel) then
            if (bin_accepts(b)) sel = b
          end if
          b = nxt(b)
        end do
      end do
    end do
  end do

  if (sel == 0) then
    nbins = nbins + 1
    sel = nbins
    ssum(:,sel) = 0.0_r_double
    n(sel) = 0
    bcsq(sel) = corrlengthsq(nob)
    blns(sel) = lnsigl(nob)
    bobt(sel) = obtimel(nob)
    boz(sel) = isoz
    first(sel) = nob
  end if

  ! Add the ob to the centroid sums
  ssum(1:3,sel) = ssum(1:3,sel) + real(obloc(:,nob),r_double)
  ssum(4,sel) = ssum(4,sel) + real(oblnp(nob),r_double)
  ssum(5,sel) = ssum(5,sel) + real(obtime(nob),r_double)
  n(sel) = n(sel) + 1
  lastpos(sel) = nobx
  bin_of(nob) = sel
  bcsq(sel) = min(bcsq(sel), corrlengthsq(nob))
  blns(sel) = min(blns(sel), lnsigl(nob))
  bobt(sel) = min(bobt(sel), obtimel(nob))

  ! Centroid
  if (n(sel) == 1) then
    xyz(:,sel) = obloc(:,nob)
    blnp(sel) = oblnp(nob)
    btime(sel) = obtime(nob)
  else
    rr = sqrt(sum(ssum(1:3,sel)**2))
    xyz(:,sel) = real(ssum(1:3,sel)/rr,r_single)
    blnp(sel) = real(ssum(4,sel)/n(sel),r_single)
    btime(sel) = real(ssum(5,sel)/n(sel),r_single)
  end if

  ! Cell of the (new or moved) centroid
  call bin_cell(xyz(:,sel), ic)
  cnew = 1 + ic(1) + ncell*(ic(2) + ncell*ic(3))
  if (n(sel) == 1) then
    call cell_insert(sel, cnew)
  else if (cnew /= cellb(sel)) then
    if (prv(sel) > 0) then
      nxt(prv(sel)) = nxt(sel)
    else
      head(cellb(sel)) = nxt(sel)
    end if
    if (nxt(sel) > 0) prv(nxt(sel)) = prv(sel)
    call cell_insert(sel, cnew)
  end if
end do

! Most central members
best(1:nbins) = -one
med(1:nbins) = 0
do nobx = 1, nobstot
  nob = indxassim(nobx)
  b = bin_of(nob)
  if (b == 0) cycle
  rho = coef(nob, b, bcsq(b), blns(b), bobt(b))
  if (rho > best(b)) then
    best(b) = rho
    med(b) = nob
  end if
end do

allocate(bin_n(nbins), bin_lastpos(nbins), bin_med(nbins), bin_xyz(3,nbins), bin_lnp(nbins), &
         bin_time(nbins), bin_corrsq(nbins), bin_lnsigl(nbins), bin_obtimel(nbins), bin_oz(nbins))
bin_n = n(1:nbins)
bin_lastpos = lastpos(1:nbins)
bin_med = med(1:nbins)
bin_xyz = xyz(:,1:nbins)
bin_lnp = blnp(1:nbins)
bin_time = btime(1:nbins)
bin_corrsq = bcsq(1:nbins)
bin_lnsigl = blns(1:nbins)
bin_obtimel = bobt(1:nbins)
bin_oz = boz(1:nbins)
! band of a bin (pf_vloc_mode = 1): banded radiances are binned by channel, so
! all members share it (the smallest is taken anyway); 0 = plain GC
allocate(bin_h(nbins))
bin_h = zero
if (vband) then
  bin_h = huge(1.0_r_single)
  do nobx = 1, nobstot
    nob = indxassim(nobx)
    b = bin_of(nob)
    if (b > 0) bin_h(b) = min(bin_h(b), obh(nob))
  end do
end if

if (nproc == 0) then
  ! bins of 1, 2, 3-5, 6-10, 11-20, > 20 obs
  hist = 0
  nmulti = 0
  nmo = 0
  nmax = 0
  do b = 1, nbins
    nmax = max(nmax, n(b))
    if (n(b) > 1) then
      nmulti = nmulti + 1
      nmo = nmo + n(b)
    end if
    if (n(b) == 1) then
      hist(1) = hist(1) + 1
    else if (n(b) == 2) then
      hist(2) = hist(2) + 1
    else if (n(b) <= 5) then
      hist(3) = hist(3) + 1
    else if (n(b) <= 10) then
      hist(4) = hist(4) + 1
    else if (n(b) <= 20) then
      hist(5) = hist(5) + 1
    else
      hist(6) = hist(6) + 1
    end if
  end do
  write(6,'(a,i9,a,i9,a,f6.3,a,i4)') ' PFBINS ',count(bin_of > 0),' obs in ',nbins, &
       ' bins; pf_bin_rho = ',pf_bin_rho,'; cells per dim ',ncell
  write(6,'(a,i9,a,i9,a,f8.2,a,i6)') ' PFBINS bins of >1 obs ',nmulti,' with ',nmo, &
       ' obs (mean ',real(nmo)/real(max(nmulti,1)),'), largest ',nmax
  write(6,'(a,6(1x,i9))') ' PFBINS sizes 1, 2, 3-5, 6-10, 11-20, >20:',hist
end if

deallocate(ssum, best, xyz, blnp, btime, bcsq, blns, bobt, n, lastpos, med, first, boz, &
           head, nxt, prv, cellb)

contains

! Localization coefficient between ob nob and the centroid of bin b, with the
! given scales
real(r_single) function coef(nob, b, csq, lns, obt)
integer(i_kind), intent(in) :: nob, b
real(r_single), intent(in) :: csq, lns, obt
real(r_single) :: r2
coef = zero
r2 = sum( (obloc(:,nob) - xyz(:,b))**2 )
if (r2 >= csq) return
coef = taper(sqrt(r2/csq))
if (coef <= zero) return
coef = coef * taper(abs(oblnp(nob) - blnp(b))/lns)
if (coef <= zero) return
coef = coef * taper(abs(obtime(nob) - btime(b))/obt)
end function coef

! Whether bin b takes ob nob (the current ob of the loop above)
logical function bin_accepts(b)
integer(i_kind), intent(in) :: b
bin_accepts = .false.
if (boz(b) .neqv. isoz) return
if (pf_bin_sametype) then
  if (obtype(nob) /= obtype(first(b))) return
end if
! banded radiances only with obs of the same channel (DART: types with a
! vertical table are binned only with their own type)
if (vband) then
  if (obvc(nob) /= obvc(first(b))) return
end if
bin_accepts = coef(nob, b, min(corrlengthsq(nob), bcsq(b)), min(lnsigl(nob), blns(b)), &
                   min(obtimel(nob), bobt(b))) >= pf_bin_rho
end function bin_accepts

! Cell (0-based in each direction) of a unit vector
subroutine bin_cell(u, icell)
real(r_single), intent(in) :: u(3)
integer(i_kind), intent(out) :: icell(3)
icell = min(ncell-1, max(0, int((real(u,r_double) + 1.0_r_double)*ncell/2.0_r_double)))
end subroutine bin_cell

! Put bin b at the head of cell c's list
subroutine cell_insert(b, c)
integer(i_kind), intent(in) :: b, c
prv(b) = 0
nxt(b) = head(c)
if (head(c) > 0) prv(head(c)) = b
head(c) = b
cellb(b) = c
end subroutine cell_insert

end subroutine pf_make_bins

! JPOTERJOY: additional subroutines for local PF

subroutine pf_regularization(lw, ens_size, Neff, beta)
!------------------------------------------------------------------------
!
!  Calculate regularization factors for particle filter: J. Poterjoy Jun. 2019
! 

integer,  intent(in)        :: ens_size
real(r_single), intent(in)  :: lw(ens_size)
real(r_single), intent(in)  :: Neff
real(r_single), intent(out) :: beta

real(r_single) :: Neff_init, Neff_final, ke, km, ks, &
                  tol, fke, fkm, fks, Neff_use
real(r_double) :: w(ens_size), ws
integer  :: i

! Initial weights and Neff
w = exp(-lw)
ws = sum(w)
w = w/ws
Neff_init = one / sum( w**2 )
!Neff_use = min(Neff,float(count( lw > one/epsilon(lw) ) ))
Neff_use = Neff

! Inflate if effective ensemble size is smaller than threshold
if ( ( Neff_init < Neff_use ) .or. ( ws == zero ) ) then

   ! Initial start and end bounds
   ks = zero
   ke = one

   ! Apply bisection method to solve for k
   tol = 0.00001_r_single
   do i = 1,1000
 
      ! Mid point
      km = (ke + ks) / two
  
      ! Evaluate function at end points
      w = exp(-lw*ks)
      if (sum(w) == zero) then
         fks = Neff_use - one
      else
         w = w / sum(w)
         fks = Neff_use - one / sum(w**2)
      end if

      w = exp(-lw*ke)
      w = w / sum(w)
      fke = Neff_use - one / sum(w**2)

      ! Evaluate function at mid points
      w = exp(-lw*km)
      if (sum(w) == zero) then
         fkm = Neff_use - one
      else
         w = w / sum(w)
         fkm = Neff_use - one / sum(w**2)
      end if

      ! Exit critera
      if ( abs(fke-fks) < tol ) exit
 
      ! New end points 
      if ( fkm * fks > zero ) then
        ks = km
      else
        ke = km
      end if

   end do

   beta = km

   ! Underflow errors can still lead to wrong result
   w = exp( -lw*beta)
   w = w / sum(w)
   Neff_final = one / sum(w**2)
   ! Target Neff is not always obtainable when multiple members have zero weights.
   ! Set beta to max value when min value of 2 is not reached.
   if (Neff_final < Neff_use - 1.0_r_single) then
      beta = zero
      write(*,*) 'Warning: setting beta to 0'
      write(*,*) 'Neff:',Neff_final
      write(*,*) 'min w:',minval(w)
      write(*,*) 'iterations:',i
   end if

   ! Sanity check
   if (Neff_use < Neff) then
      write(*,*) ' Starting Neff: ',Neff_init,' Target Neff: ',Neff_use,'New Neff: ',Neff_final,'beta: ',beta,'iterations: ',i
   end if

else

   beta = one

end if


end subroutine pf_regularization


subroutine pf_regularization_minw(lw, minwt, ens_size, beta)
!------------------------------------------------------------------------
!
!  Calculate regularization factors for particle filter: J. Poterjoy Jun. 2019
! 

integer,  intent(in)        :: ens_size
real(r_single), intent(in)  :: lw(ens_size)
real(r_double), intent(in)  :: minwt
real(r_single), intent(out) :: beta
real(r_single) :: ke, km, ks
real(r_double) :: w(ens_size), ws, fke, fkm, fks, tol
integer  :: i

! Initial weights and minw
w = exp(-lw)
ws = sum(w)
w = w/ws

! Inflate if min normalized weight is smaller than threshold
if ( ( minval(w) < minwt ) .or. ( ws == zero ) ) then

   ! Initial start and end bounds
   ks = zero
   ke = one
  
   ! Apply bisection method to solve for k
   tol = minwt
   beta_search: do i = 1,1000 
 
      ! Mid point
      km = (ke + ks) / two
  
      ! Evaluate function at end points
      w = exp(-lw*ks)
      if (sum(w) == zero) then
         fks = minwt
      else
         w = w / sum(w)
         fks = minwt - minval(w)
      end if

      w = exp(-lw*ke)
      w = w / sum(w)
      fke = minwt - minval(w)

      ! Evaluate function at mid points
      w = exp(-lw*km)
      w = w / sum(w)
      fkm = minwt - minval(w)

      ! Exit critera
      if ( abs(fke-fks) < tol ) exit beta_search
 
      ! New end points 
      if ( fkm * fks > zero ) then
        ks = km
      else
        ke = km
      end if

   end do beta_search

   beta = km

   w = exp(-lw*beta)
   w = w / sum(w)

   !Sanity check
   !write(*,*) ' Target min w: ',minwt,'New min w: ',minval(w),'beta: ',beta,'iterations: ',i

else

   beta = one

end if


end subroutine pf_regularization_minw


subroutine pf_sample(hx, w, ens_size, indx2)
!------------------------------------------------------------------------
!
!  Perform sampling step of particle filter: J. Poterjoy Apr. 2017
! 

integer(i_kind),  intent(in)    :: ens_size
real(r_single),   intent(in)    :: hx(ens_size)
real(r_double),   intent(in)    :: w(ens_size)
integer(i_kind),  intent(out)   :: indx2(ens_size)

real(r_single) :: cw(0:ens_size), base, frac, r(ens_size)
integer(i_kind)  :: i, j, indx1(ens_size), m, ind(ens_size)

! Find sorting indices and sort weights
!call random_number(r)
!call quicksort(nanals, r, ind)
!call quicksort(nanals, real(w), ind)
call quicksort(nanals, hx, ind)

! Perform systematic resampling
cw(0) = zero
do i = 1, ens_size
   cw(i) = cw(i - 1) + w(ind(i))
end do

! Divide interval into ens_size parts and choose new particles
! based on the interval they accumulate in
base = one / ens_size / two

j = 1
do i = 1, ens_size

   frac = base + (i - one) / real(ens_size)

   ! Search in the cumulative range to see where frac falls
   m = 0
   do while (m == 0)
      if(cw(j - 1) < frac .and. frac <= cw(j)) then         
       indx1(i) = j
       m = 1
     else
       j = j + 1
     end if
   end do

end do

! Unsort indices
indx1 = ind(indx1)

! If a particle is removed, it is replaced by a duplicated
! particle. This is accomplished by looping through indx1
! and flagging replicated indices with a zero, and
! indicating their location in indx2
do i = 1, ens_size
  ! Search for first occurrence of i in indx1
  m = 0
  do j = 1, ens_size
    if (indx1(j) == i) then
      m = j
      exit
    end if
  end do
  if (m == 0) then
    ! i is not in indx1: particle dropped
    indx2(i) = 0
  else
    ! i appears in indx1: particle survives with same index
    indx2(i) = i
    ! Flag that occurrence in indx1 as used
    indx1(m) = 0
  end if
end do

! Replace the removed indices with duplicated ones
do i = 1, ens_size

  if (indx2(i) == 0) then
    do m = 1,ens_size
      if (indx1(m) /= 0) exit
    end do
    indx2(i) = indx1(m)
    indx1(m) = 0
  endif
  
end do

end subroutine pf_sample


subroutine pf_kddm_update(ens1, ens2, w, ens_size, pf_bwnorm)
!------------------------------------------------------------------------
!
!  Apply kernel density distribution mapping method proposed by Seth McGinnis
!  to map a sample of particles into posterior particles:  J. Poterjoy Apr. 2017
! 

integer(i_kind),  intent(in)  :: ens_size
real(r_single),   intent(in)  :: ens2(ens_size),pf_bwnorm
real(r_single),intent(inout)  :: ens1(ens_size)
real(r_double),    intent(in) :: w(ens_size)
integer(i_kind),  parameter   :: npoints = 1000
integer                       :: i, j, m, ind(ens_size)
real(r_single)                :: xd(npoints), cda(npoints), qf(ens_size), x(ens_size)
real(r_single)                :: w2, w1, d, q

! NOTE: Specification of npoints needs to consider bandwidth and range of domain
!       for cdfs estimated during probability mapping

! Use kernels to approximate quantiles and posterior cdf
call pf_get_q_cda(ens1,ens2,ens_size,npoints,w,xd,qf,cda,pf_bwnorm)

!! Sorting indices for quantiles
call quicksort(ens_size, qf, ind)

! Invert posterior cdf to find values at prior quantiles
m = 1
do i = 1,ens_size

  ! Get index of sorted quantiles
  j = ind(i)
  q = qf(j)

 ! Check if qf is on edge of domain 
  if ( q <= cda(1) ) then
    x(j) = xd(1)
  else if ( q >= cda(npoints) ) then
    x(j) = xd(npoints)
  else 

    ! Advance index for matching quantile in target cdf
    do while (cda(m) < q )
      m = m + 1
    end do

    ! Interpolate to get x
    d = one / (cda(m) - cda(m-1))
    if ( d > 1E-10_r_single ) then
      w1 = ( cda(m) - q ) * d
      w2 = ( q - cda(m-1) ) * d
      x(j) = w1 * xd(m-1) + w2 * xd(m)
    else
      x(j) = xd(m)
    end if

  end if

end do

! Return remapped samples in x
ens1 = x

end subroutine pf_kddm_update


subroutine pf_get_q_cda(ens1,ens2,ens_size,npoints,w,x,qf,cda,pf_bwnorm)
!------------------------------------------------------------------------
!
! Gaussian kernel density estimation:  J. Poterjoy Apr. 2017
! 
! This subroutine returns prior quantiles and posterior cdf
! estimated using Gaussian kernels.

integer(i_kind),intent(in)    :: ens_size, npoints
real(r_single), intent(in)    :: ens1(ens_size), ens2(ens_size), pf_bwnorm
real(r_double), intent(in)    :: w(ens_size)
real(r_single), intent(out)   :: x(npoints)
real(r_single), intent(out)   :: qf(ens_size), cda(npoints)
integer(i_kind)               :: i
real(r_single)                :: bw, xmin, xmax, v2, range
real(r_single)                :: ens3(ens_size)

! Use Scott's rule to choose bandwidth, but allow for broadening
v2 = sum(ens1)/ens_size
ens3 = ens1 - v2
v2 = sum( ens3 * ens3 ) / (ens_size - 1)
bw = pf_bwnorm * sqrt(v2) * ens_size**(-one/5.0_r_single)

! Domain for calculating posterior cdf
xmin = min(minval(ens2),minval(ens1))
xmax = max(maxval(ens2),maxval(ens1))
range = (xmax-xmin)/(npoints-one)
do i=1,npoints
  x(i) = xmin + (i-one)*range
end do

! Estimate quantiles and cdfs by taking sum over Gaussian cdfs
qf  = zero
cda = zero
bw = one / (sqrt(two)*bw)
do i = 1,ens_size
   ! Prior quantiles
   qf = qf + ( one + erf( (ens1 - ens1(i) )*bw ) )
   ! Posterior cdf
   cda = cda + w(i) * ( one + erf( (x - ens2(i) )*bw ) )
end do
qf = qf / (two * ens_size)
cda = cda / two

end subroutine pf_get_q_cda


SUBROUTINE pf_kddm_update2(xa, xo, w)
    
    ! --- Inputs/Outputs (1D for a single state element) ---
    real(r_single), INTENT(INOUT) :: xa(nanals)
    real(r_single), INTENT(IN)    :: xo(nanals)
    real(r_double), INTENT(IN)    :: w(nanals)
    
    ! --- Local Variables ---
    INTEGER :: j, k
    INTEGER :: tmp_idx, sort_idx(nanals)
    
    real(r_double) :: mean_xo, variance, std_xo, bw_scale
    real(r_double) :: Z, sum_erf, min_cdf, max_cdf, q_target, interp_w
    real(r_double) :: tmp_val
    
    ! Working Arrays
    real(r_double) :: xd(nanals), w_sort(nanals)
    real(r_double) :: qf(nanals), cdfxa(nanals), qf_bounded(nanals)
    real(r_double) :: xa_new(nanals), r_nanals, r_nanalsm1

    r_nanals=one/float(nanals)
    r_nanalsm1=one/float(nanals-1)
    
    ! 3. Calculate Standard Deviation for Bandwidth
    variance = zero
    mean_xo = sum(xo) * r_nanals
    DO j = 1, nanals
        variance = variance + (xo(j) - mean_xo)**2
    END DO
    variance = variance * r_nanalsm1 ! Unbiased estimator
    std_xo = SQRT(MAX(variance, 1.0E-16_r_single)) 
    
    bw_scale = 1.0_r_single * SQRT(two) * std_xo * (nanals**(-0.2_r_single))    
    bw_scale = MAX(bw_scale, 1.0E-12_r_single) ! Safety floor
    bw_scale = one / bw_scale
    
    ! 4. Sort Particles and Weights (Insertion Sort for small Ne)
    DO j = 1, nanals
        xd(j) = xo(j)
        sort_idx(j) = j
    END DO
    
    DO j = 2, nanals
        tmp_val = xd(j)
        tmp_idx = sort_idx(j)
        k = j - 1
        DO WHILE (k >= 1)
            IF (xd(k) <= tmp_val) EXIT
            xd(k+1) = xd(k)
            sort_idx(k+1) = sort_idx(k)
            k = k - 1
        END DO
        xd(k+1) = tmp_val
        sort_idx(k+1) = tmp_idx
    END DO
    
    DO j = 1, nanals
        w_sort(j) = w(sort_idx(j))
    END DO
    
    ! 5. Calculate Prior Quantiles (qf)
    DO j = 1, nanals
        sum_erf = zero
        DO k = 1, nanals
            ! Z_prior = (xa_j - xa_k) / bw
            Z = (xa(j) - xa(k)) * bw_scale
            sum_erf = sum_erf + (Z / SQRT(1.0 + Z*Z))
        END DO
        qf(j) = 0.5_r_single + 0.5_r_single * (sum_erf * r_nanals)
    END DO
    
    ! 6. Calculate Posterior CDF (cdfxa)
    DO k = 1, nanals
        sum_erf = zero
        DO j = 1, nanals
            ! Z_post = (xd_k - xd_j) / bw
            Z = (xd(k) - xd(j)) * bw_scale
            sum_erf = sum_erf + w_sort(j) * (Z / SQRT(one + Z*Z))
        END DO
        cdfxa(k) = 0.5_r_single + 0.5_r_single * sum_erf
    END DO
    
    ! 7. Bound Quantiles
    min_cdf = cdfxa(1)
    max_cdf = cdfxa(nanals)
    DO j = 1, nanals
        qf_bounded(j) = MAX(min_cdf, MIN(max_cdf, qf(j)))
    END DO
    
!    ! 8. Continuous Mapping (1D Linear Interpolation)
!    DO j = 1, nanals
!        q_target = qf_bounded(j)
!        
!        ! Catch bounds explicitly
!        IF (q_target <= cdfxa(1)) THEN
!            xa_new(j) = xd(1)
!        ELSE IF (q_target >= cdfxa(nanals)) THEN
!            xa_new(j) = xd(nanals)
!        ELSE
!            ! Search interval
!            DO k = 1, nanals - 1
!                IF (q_target >= cdfxa(k) .AND. q_target <= cdfxa(k+1)) THEN
!                    ! Protect against divide-by-zero if CDF is totally flat
!                    IF (cdfxa(k+1) > cdfxa(k)) THEN
!                        interp_w = (q_target - cdfxa(k)) / (cdfxa(k+1) - cdfxa(k))
!                    ELSE
!                        interp_w = zero
!                    END IF
!                    xa_new(j) = xd(k) + interp_w * (xd(k+1) - xd(k))
!                    EXIT
!                END IF
!            END DO
!        END IF
!    END DO

    ! Continuous Mapping with Deterministic Extrapolation
    DO j = 1, nanals
        q_target = qf(j) ! Notice: Use raw qf(j), NOT the hard-bounded version

        IF (q_target <= cdfxa(1)) THEN
            ! Extrapolate using the slope between the first two sorted particles
            IF (cdfxa(2) > cdfxa(1)) THEN
                interp_w = (q_target - cdfxa(1)) / (cdfxa(2) - cdfxa(1))
                xa_new(j) = xd(1) + interp_w * (xd(2) - xd(1))
            ELSE
                xa_new(j) = xd(1)
            END IF

        ELSE IF (q_target >= cdfxa(nanals)) THEN
            ! Extrapolate using the slope between the last two sorted particles
            IF (cdfxa(nanals) > cdfxa(nanals-1)) THEN
                interp_w = (q_target - cdfxa(nanals-1)) / (cdfxa(nanals) - cdfxa(nanals-1))
                xa_new(j) = xd(nanals-1) + interp_w * (xd(nanals) - xd(nanals-1))
            ELSE
                xa_new(j) = xd(nanals)
            END IF

        ELSE
            ! Standard Interpolation (Inside the bounds)
            DO k = 1, nanals - 1
                IF (q_target >= cdfxa(k) .AND. q_target <= cdfxa(k+1)) THEN
                    IF (cdfxa(k+1) > cdfxa(k)) THEN
                        interp_w = (q_target - cdfxa(k)) / (cdfxa(k+1) - cdfxa(k))
                    ELSE
                        interp_w = zero
                    END IF
                    xa_new(j) = xd(k) + interp_w * (xd(k+1) - xd(k))
                    EXIT
                END IF
            END DO
        END IF
    END DO

    ! 9. Update final array for the current state element
    DO j = 1, nanals
        xa(j) = xa_new(j)
    END DO
    
END SUBROUTINE pf_kddm_update2


end module pf

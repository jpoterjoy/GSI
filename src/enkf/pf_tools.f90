module pf_tools
!$$$  module documentation block
!
! module: pf_tools          Local particle filter numerics ported from DART
!
! prgmmr: poterjoy         org: umd                     date: 2026-11-11
!
! Abstract: Single-column routines of the DART local PF, ported verbatim (same
!   routine names, arguments and comments) from
!     DART assimilation_code/modules/assimilation/assim_tools_mod.pf.f90,
!     branch LPF, commit 747a7e45f (2026-11-11):
!       pf_regularization       (safeguarded Newton for beta)       DART 3299-3385
!       pf_regularization_minw  (bisection for the weight floor)    DART 3392-3470
!       pf_sample               (random systematic resampling)      DART 3478-3559
!       pf_update               (Cornish-Fisher merge, 2-4 moments) DART 3564-3691
!       pf_kurt                 (bias-corrected weighted kurtosis)  DART 3694-3734
!       pf_update_qm            (rank quantile-mapping merge)       DART 3738-3822
!       pf_kddm_update          (KDDM, extrapolated or bounded)     DART 5409-5556
!   so the text can be diffed against DART. The only changes: DART's r8 is
!   r_double here; error_handler(E_MSG) is a write to unit 6;
!   random_uniform(inc_ran_seq) is random_uniform(), a wrapper of the Fortran
!   random_number generator (seeded once per run in pf.f90 through
!   random_normal's set_random_seed, see pf_seed_value); index_sort (DART
!   sort_mod) is a stable merge sort here; pf_qm_moments comes from params.
!   All internals are real(r_double); pf.f90 converts its real(r_single)
!   ensembles, weights and beta when calling these routines.
!
! Public Subroutines: pf_regularization, pf_regularization_minw, pf_sample,
!   pf_update, pf_kurt, pf_update_qm, pf_kddm_update, index_sort
! Public Functions: random_uniform, pf_seed_value
! Public Subroutine (GSI only): pf_seed_words (scrambled per-task seed vector)
!
! attributes:
!   language: f95
!
!$$$

use kinds, only: r_double, i_kind
use params, only: pf_qm_moments, pf_abs_floors

implicit none

private
public :: pf_regularization, pf_regularization_minw, pf_sample, pf_update, &
          pf_kurt, pf_update_qm, pf_kddm_update, index_sort, random_uniform, &
          pf_seed_value, pf_seed_words

integer, parameter :: r8 = r_double

contains

function random_uniform()
!------------------------------------------------------------------------
! Uniform random number on [0,1) from the Fortran generator (stands in for
! DART's random_uniform(inc_ran_seq); the generator is seeded once per run).
!------------------------------------------------------------------------
real(r8) :: random_uniform
call random_number(random_uniform)
end function random_uniform


function pf_seed_value(datestring, pf_seed, task)
!------------------------------------------------------------------------
! Seed of the resampling random sequence, as in DART (assim_tools_mod.pf.f90
! 1323-1334): the time (days and seconds since 1601-01-01, DART's Gregorian
! base) of the analysis (DART: of the first ob), plus the task, plus
! 100*pf_seed, so separate cycles, tasks and pf_seed values use different
! random numbers.
!------------------------------------------------------------------------
character(len=10), intent(in) :: datestring   ! yyyymmddhh
integer(i_kind),   intent(in) :: pf_seed, task
integer(i_kind) :: pf_seed_value
integer(i_kind) :: iy, im, id, ih, a, y2, m2, ran_seed
integer(8)      :: jdn, days, secs

ran_seed = 0
if (datestring /= '0000000000') then
   read(datestring,'(i4,3i2)') iy, im, id, ih
   ! Julian day number (Fliegel and van Flandern); JDN(1601-01-01) = 2305814
   a  = (14 - im)/12
   y2 = iy + 4800 - a
   m2 = im + 12*a - 3
   jdn = id + (153*m2 + 2)/5 + 365_8*y2 + y2/4 - y2/100 + y2/400 - 32045
   days = jdn - 2305814_8
   secs = 3600_8*ih
   ran_seed = int(mod(days*86400_8 + secs, 2000000_8)) * 1000
endif
pf_seed_value = ran_seed + 100*pf_seed + task + 1

end function pf_seed_value


subroutine pf_seed_words(datestring, pf_seed, task, seed)
!------------------------------------------------------------------------
! Seed vector of the Fortran generator for the resampling of one task.
! Every seed word is a hash of (analysis time, pf_seed, task, word index),
! so the per-task streams are not lattice-correlated: consecutive integer
! seeds give nearly equal first draws with the ifort generator (A5 audit
! F5), and with 100*pf_seed + task, task t of pf_seed s had the seed of
! task t+100 of pf_seed s-1. Deterministic for a given (time, pf_seed, task).
! The words are in [1, 2147483398], valid for ifort's L'Ecuyer generator.
!------------------------------------------------------------------------
character(len=10), intent(in)  :: datestring
integer(i_kind),   intent(in)  :: pf_seed, task
integer,           intent(out) :: seed(:)
integer(8), parameter :: m32 = 4294967295_8
integer(8) :: h, t0
integer    :: i

t0 = int(pf_seed_value(datestring, 0, -1), 8)    ! time part only
do i = 1, size(seed)
   h = mix32(iand(t0, m32))
   h = mix32(ieor(h, iand(int(pf_seed,8) + 2654435769_8, m32)))
   h = mix32(ieor(h, iand(int(task,8) + 1013904223_8, m32)))
   h = mix32(ieor(h, iand(int(i,8)*2246822519_8, m32)))
   seed(i) = int(1_8 + mod(h, 2147483398_8))
end do

contains

function mix32(x0)
! 32-bit integer finalizer (xor-shift-multiply, multiplier 0x45d9f3b); all
! intermediate products stay below 2**59, so no integer overflow
integer(8), intent(in) :: x0
integer(8) :: mix32, x
x = iand(x0, m32)
x = iand(ieor(x, ishft(x,-16)) * 73244475_8, m32)
x = iand(ieor(x, ishft(x,-16)) * 73244475_8, m32)
mix32 = ieor(x, ishft(x,-16))
end function mix32

end subroutine pf_seed_words


subroutine index_sort(x, indx, num)
!------------------------------------------------------------------------
! Indices that sort x in ascending order (stand-in for DART sort_mod
! index_sort): stable bottom-up merge sort.
!------------------------------------------------------------------------
integer,  intent(in)  :: num
real(r8), intent(in)  :: x(num)
integer,  intent(out) :: indx(num)

integer :: tmp(num), width, lo, mid, hi, i, j, k

do i = 1, num
   indx(i) = i
end do
width = 1
do while (width < num)
   lo = 1
   do while (lo <= num - width)
      mid = lo + width - 1
      hi  = min(lo + 2*width - 1, num)
      i = lo; j = mid + 1; k = lo
      do while (i <= mid .and. j <= hi)
         if (x(indx(j)) < x(indx(i))) then
            tmp(k) = indx(j); j = j + 1
         else
            tmp(k) = indx(i); i = i + 1
         end if
         k = k + 1
      end do
      do while (i <= mid)
         tmp(k) = indx(i); i = i + 1; k = k + 1
      end do
      do while (j <= hi)
         tmp(k) = indx(j); j = j + 1; k = k + 1
      end do
      indx(lo:hi) = tmp(lo:hi)
      lo = lo + 2*width
   end do
   width = 2*width
end do

end subroutine index_sort

!------------------------------------------------------------------------
! Routines below: DART assim_tools_mod.pf.f90 at 747a7e45f
!------------------------------------------------------------------------

subroutine pf_regularization(lw, ens_size, Neff, beta)
!------------------------------------------------------------------------
! Find the tempering coefficient beta in [0,1] for which the weights
! exp(-beta*lw) have an effective ensemble size of Neff (find_beta.m).
!
! Uses Newton's method on Neff(beta) - Neff, safeguarded by a bisection
! bracket, starting from a guess interpolated between Neff(0) = Ne and
! Neff(1). Returns 1 if the untempered weights already meet the target,
! and 0 (with a warning) if the result misses it.
!------------------------------------------------------------------------
integer,  intent(in)    :: ens_size
real(r8), intent(in)    :: lw(ens_size)
real(r8), intent(in)    :: Neff
real(r8), intent(out)   :: beta

real(r8) :: ks, ke, f, sw, S2, Nf, Nf1, dN, beta_new, guess
real(r8) :: c(ens_size), w(ens_size)
integer  :: i

c = lw - minval(lw)

! Effective ensemble size without tempering (beta = 1)
w   = exp(-c)
sw  = sum(w)
Nf1 = sw*sw / sum(w*w)
if (Nf1 >= Neff) then
   beta = 1.0_r8
   return
end if

! Bracket [ks, ke] and initial guess
ks = 0.0_r8
ke = 1.0_r8
beta = 0.5_r8
if (real(ens_size, r8) > Nf1) then
   guess = (ens_size - Neff) / (ens_size - Nf1)
   if (guess > ks .and. guess < ke) beta = guess
end if

do i = 1, 30
   w  = exp(-c*beta)
   sw = sum(w)
   w  = w / sw
   S2 = sum(w*w)
   Nf = 1.0_r8 / S2
   f  = Nf - Neff
   if (abs(f) < 1.0e-6_r8 .or. ke - ks < 1.0e-8_r8) exit

   ! Tighten the bracket around the root (Neff decreases with beta)
   if (f > 0.0_r8) then
      ks = beta
   else
      ke = beta
   end if

   ! Newton step using dNeff/dbeta = 2*Nf^2*(sum(w^2*c) - sum(w*c)*S2)
   dN = 2.0_r8 * Nf*Nf * (sum(w*w*c) - sum(w*c)*S2)
   if (dN < 0.0_r8) then
      beta_new = beta - f/dN
   else
      beta_new = -1.0_r8
   end if

   ! Bisect if Newton leaves the bracket
   if (beta_new <= ks .or. beta_new >= ke) then
      beta = 0.5_r8*(ks + ke)
   else
      beta = beta_new
   end if
end do

! Reject a result that misses the target
w  = exp(-c * beta)
sw = sum(w)
if (sw > 0.0_r8) then
   Nf = sw*sw / sum(w*w)
else
   Nf = 0.0_r8
end if

if (Nf <= Neff - 1.0_r8 .or. Nf /= Nf) then
   ! (GSI: plain write instead of DART's error_handler(E_MSG))
   write(6, *) 'pf_regularization: WARNING! Neff is ', Nf, ' but target is ', Neff
   beta = 0.0_r8
end if

end subroutine pf_regularization

subroutine pf_regularization_minw(lw, minwt, ens_size, beta)
!------------------------------------------------------------------------
!
!  Calculate regularization factors for particle filter: J. Poterjoy Jun. 2019
! 

integer,  intent(in)    :: ens_size
real(r8), intent(in)    :: lw(ens_size), minwt
real(r8), intent(out)   :: beta

real(r8) :: ke, km, ks, tol, fke, fkm, fks
real(r8) :: w(ens_size), ws
integer  :: i

! Initial weights and minw
w = exp(-lw)
ws = sum(w)
w = w/ws

! Inflate if min normalized weight is smaller than threshold
if ( ( minval(w) < minwt ) .or. ( ws == 0.0_r8 ) ) then

   ! Initial start and end bounds
   ks = 0.0_r8
   ke = 1.0_r8
  
   ! Apply bisection method to solve for k
   tol = minwt
   beta_search: do i = 1,1000 
 
      ! Mid point
      km = (ke + ks) / 2.0_r8
  
      ! Evaluate function at end points
      w = exp(-lw*ks)
      if (sum(w) == 0.0_r8) then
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
      if ( fkm * fks > 0.0_r8 ) then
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

   beta = 1.0_r8

end if


end subroutine pf_regularization_minw

subroutine pf_sample(w, ens_size, indx2)
!------------------------------------------------------------------------
! Perform sampling step of particle filter using Systematic Resampling
! (matches systematic_sampling.m in the MATLAB LPF).
! Preserves the identity mapping (indx2(i) = i) for surviving particles
! to minimize unphysical state shocks, but isolates and randomly
! shuffles the "excess" duplicate particles into the vacated slots
! to destroy sequential index bias.
!------------------------------------------------------------------------

integer,    intent(in)   :: ens_size
real(r8),   intent(in)   :: w(ens_size)
integer,    intent(out)  :: indx2(ens_size)

real(r8) :: cw(0:ens_size), unif, u
integer  :: i, j, idx, temp
integer  :: raw_draw(ens_size)
integer  :: excess_list(ens_size), num_excess

! --- 1. Systematic Draw ---
! One uniform offset, then ens_size equally spaced points on the
! cumulative weights
cw(0) = 0.0_r8
do i = 1, ens_size
  cw(i) = cw(i - 1) + w(i)
end do
cw(ens_size) = 1.01_r8   ! make sure every point lands in a bin

unif = random_uniform()
j = 1
do i = 1, ens_size
  u = (unif + real(i - 1, r8)) / real(ens_size, r8)
  do while (cw(j) <= u)
    j = j + 1
  end do
  raw_draw(i) = j
end do

! --- 2. Survivor Mapping (Optimal Transport) ---
! Explicitly preserve mapping for particles that survive at least once
indx2 = 0
do i = 1, ens_size
  do j = 1, ens_size
    if (raw_draw(j) == i) then
      indx2(i) = i        ! Lock the surviving particle in its original slot
      raw_draw(j) = 0     ! Flag this specific draw as "used"
      exit
    end if
  end do
end do

! --- 3. Collect and Shuffle Excess Duplicates ---
! Gather the remaining unused draws (the duplicates)
num_excess = 0
do j = 1, ens_size
  if (raw_draw(j) /= 0) then
    num_excess = num_excess + 1
    excess_list(num_excess) = raw_draw(j)
  end if
end do

! Fisher-Yates shuffle ONLY on the excess list
do i = num_excess, 2, -1
  unif = random_uniform()
  j = min(int(unif * real(i, r8)) + 1, i)
  
  temp = excess_list(i)
  excess_list(i) = excess_list(j)
  excess_list(j) = temp
end do

! --- 4. Fill Vacated Slots Randomly ---
! Distribute the shuffled duplicates into the remaining empty slots
idx = 1
do i = 1, ens_size
  if (indx2(i) == 0) then
    indx2(i) = excess_list(idx)
    idx = idx + 1
  end if
end do

end subroutine pf_sample

subroutine pf_update(ens, ens_mean, ens_var, incr, ens_size, loc, ens_s, xo, w, n_moments)
!------------------------------------------------------------------------
! Merge resampled and current particles with the localization weight,
! then fit up to four moments of the weighted posterior with a
! Cornish-Fisher mapping (matches pf_merge_cf2.m in the MATLAB LPF).
!
! Perturbations of both sets about the posterior mean are blended with the
! localization weight. Each particle is then standardized and mapped by
!
!   z + dS/6 (z^2 - 1) + dK/24 (z^3 - 3z) - dS^2/36 (2z^3 - 5z)
!
! where dS and dK are the target-minus-particle skewness and excess
! kurtosis. Both kurtoses come from the same bias-corrected estimator
! (pf_kurt). Each difference d is scaled by its reliability
! d^2/(d^2 + v), where v is its sampling variance (6/Neff + 6/Ne for
! skewness, 24/Neff + 24/Ne for kurtosis, with Neff that of the weights),
! then clipped (|dS| <= 2.85/max|z|, |dK| <= 4/max|z|^2) to keep the map
! close to monotone. The result is re-standardized to the posterior mean
! and variance; with n_moments = 2 only the mean and variance are fitted.
!------------------------------------------------------------------------

integer,  intent(in)  :: ens_size
real(r8), intent(in)  :: ens(ens_size)     ! Current particles
real(r8), intent(in)  :: ens_mean          ! Target posterior mean
real(r8), intent(in)  :: ens_var           ! Target posterior variance
real(r8), intent(out) :: incr(ens_size)    ! Increment
real(r8), intent(in)  :: loc               ! Localization coefficient
real(r8), intent(in)  :: ens_s(ens_size)   ! Resampled particles
real(r8), intent(in)  :: xo(ens_size)      ! Particles the weights refer to
real(r8), intent(in)  :: w(ens_size)       ! Normalized posterior weights of xo
integer,  intent(in)  :: n_moments         ! Moments to fit (2, 3, or 4)

real(r8) :: Ne_r8, sig_p, sig_t, max_z, s2, s3, s4, denom_3, neff, lim, sz, mz, tol_p, gate
real(r8) :: skew_t, skew_p, delta_S, kurt_t, kurt_p, delta_K, ew
real(r8) :: xa(ens_size), dx_p(ens_size), dx_t(ens_size), z(ens_size), z_new(ens_size)
real(r8) :: z2(ens_size), dt2(ens_size), wd2(ens_size)
logical  :: ok_p, ok_t

Ne_r8 = real(ens_size, r8)

! Blend perturbations about the posterior mean
xa = loc*(ens_s - ens_mean) + (1.0_r8 - loc)*(ens - ens_mean)

! Standardize the blended particles
dx_p  = xa - sum(xa)/Ne_r8
sig_p = sqrt(sum(dx_p*dx_p)/(Ne_r8 - 1.0_r8))

! Where the spread is zero, use the resampled particles. GSI: the floors and
! gates are relative to the variable's scale (pf_abs_floors = .false.); the
! absolute DART values assume O(1) variables and inflate e.g. ozone (std
! ~1e-8) to a target std of 1e-6.
if (pf_abs_floors) then
   tol_p = 1.0e-12_r8
else
   tol_p = 1.0e-12_r8*max(abs(ens_mean), sqrt(max(ens_var, 0.0_r8)), tiny(1.0_r8))
end if
if (sig_p <= tol_p) then
   incr = ens_s - ens
   return
end if

z     = dx_p/sig_p
if (pf_abs_floors) then
   sig_t = sqrt(max(ens_var, 1.0e-12_r8))
   gate  = 1.0e-5_r8
else
   sig_t = sqrt(max(ens_var, 0.0_r8))
   gate  = 1.0e-5_r8*sig_p
end if

if (n_moments >= 3) then

   ! Products computed once and reused below
   z2   = z*z
   dx_t = xo - ens_mean
   dt2  = dx_t*dx_t
   wd2  = w*dt2

   s2    = sum(w*w)
   s3    = sum(w*w*w)
   neff  = 1.0_r8/s2
   max_z = maxval(abs(z))
   if (max_z < 1.0e-6_r8) max_z = 1.0_r8

   ! Skewness: target (weighted, bias-corrected) minus particles (G1)
   denom_3 = 1.0_r8 - 3.0_r8*s2 + 2.0_r8*s3
   if (sig_t > gate .and. denom_3 > 1.0e-4_r8) then
      skew_t = (sum(wd2*dx_t)/denom_3)/(sig_t*sig_t*sig_t)
   else
      skew_t = 0.0_r8
   end if
   skew_p = sum(z2*z)*Ne_r8/((Ne_r8 - 1.0_r8)*(Ne_r8 - 2.0_r8))

   delta_S = skew_t - skew_p
   delta_S = delta_S**3/(delta_S**2 + 6.0_r8/neff + 6.0_r8/Ne_r8)  ! reliability shrinkage
   lim     = 2.85_r8/max_z
   delta_S = min(max(delta_S, -lim), lim)
   z_new   = z + (delta_S/6.0_r8)*(z2 - 1.0_r8)

   if (n_moments >= 4) then

      ! Excess kurtosis: target and particles from the same bias-corrected
      ! estimator; no correction where the target estimate is undefined.
      ! Particles have equal weights (V2 = 1/Ne, V3 = 1/Ne^2, V4 = 1/Ne^3);
      ! the estimate is scale-free, so the standardized z is used.
      ew = 1.0_r8/Ne_r8
      mz = sum(z2)*ew
      call pf_kurt(ew, ew*ew, ew*ew*ew, mz, sum(z2*z2)*ew, kurt_p, ok_p)
      s4 = sum((w*w)*(w*w))
      call pf_kurt(s2, s3, s4, sum(wd2), sum(wd2*dt2), kurt_t, ok_t)
      if (ok_p .and. ok_t .and. sig_t > gate) then
         delta_K = kurt_t - kurt_p
         delta_K = delta_K**3/(delta_K**2 + 24.0_r8/neff + 24.0_r8/Ne_r8)  ! reliability shrinkage
         lim     = 4.0_r8/(max_z*max_z)
         delta_K = min(max(delta_K, -lim), lim)
      else
         delta_K = 0.0_r8
      end if

      z_new = z_new + (delta_K/24.0_r8)*z*(z2 - 3.0_r8) &
                    - (delta_S*delta_S/36.0_r8)*z*(2.0_r8*z2 - 5.0_r8)
   end if

   ! Re-standardize so the first two moments are exact
   z_new = z_new - sum(z_new)/Ne_r8
   sz    = sqrt(sum(z_new*z_new)/(Ne_r8 - 1.0_r8))
   if (sz > 1.0e-12_r8) then
      z = z_new/sz
   else
      z = 0.0_r8
   end if

end if

xa = ens_mean + sig_t*z

! Where the result is not finite, use the resampled particle
where (.not. (abs(xa) <= huge(xa))) xa = ens_s

incr = xa - ens

end subroutine pf_update

subroutine pf_kurt(V2, V3, V4, m2, m4, kurt, ok)
!------------------------------------------------------------------------
! Excess kurtosis from weighted samples, with the fourth central moment
! and the squared variance both bias-corrected for the weights (wkurt.m).
!
! For normalized weights w (V2 = sum(w**2), V3, V4 likewise) and weighted
! central moments m2, m4 about the weighted mean, independent sampling gives
!
!   E[m4]   = (1 - 4V2 + 6V3 - 3V4) mu4 + (6V2 - 6V3 - 9V2^2 + 9V4) mu2^2
!   E[m2^2] = (V2 - 2V3 + V4) mu4 + (1 - 3V2 + 2V3 + 3V2^2 - 3V4) mu2^2
!
! which is inverted for unbiased estimates of mu4 and mu2^2. With equal
! weights these are the usual unbiased estimators. ok is false where the
! system is ill-conditioned or the estimate of mu2^2 is not positive.
!------------------------------------------------------------------------

real(r8), intent(in)  :: V2, V3, V4    ! Sums of squared, cubed, 4th-power weights
real(r8), intent(in)  :: m2, m4        ! Weighted 2nd and 4th central moments
real(r8), intent(out) :: kurt
logical,  intent(out) :: ok

real(r8) :: a1, a2, b1, b2, det, mu4, mu22

a1 = 1.0_r8 - 4.0_r8*V2 + 6.0_r8*V3 - 3.0_r8*V4
a2 = 6.0_r8*V2 - 6.0_r8*V3 - 9.0_r8*V2*V2 + 9.0_r8*V4
b1 = V2 - 2.0_r8*V3 + V4
b2 = 1.0_r8 - 3.0_r8*V2 + 2.0_r8*V3 + 3.0_r8*V2*V2 - 3.0_r8*V4
det = a1*b2 - a2*b1

kurt = 0.0_r8
ok   = .false.
if (det > 1.0e-12_r8) then
   mu4  = ( b2*m4 - a2*m2*m2)/det
   mu22 = (-b1*m4 + a1*m2*m2)/det
   if (mu22 > 0.0_r8) then
      kurt = mu4/mu22 - 3.0_r8
      ok   = abs(kurt) <= huge(kurt)
   end if
end if

end subroutine pf_kurt

subroutine pf_update_qm(ens, ens_mean, ens_var, incr, ens_size, loc, ens_s, xo, w, io)
!------------------------------------------------------------------------
! Merge resampled and current particles by rank quantile mapping
! (matches pf_merge_qm.m in the MATLAB LPF; selected with pf_merge = 1).
!
! The particles are blended with the localization weight as in pf_update,
! but only the ranks of the blend are kept. The particle with rank k is
! given the weighted target quantile at (k - 1/2)/Ne. The target CDF has a
! knot at each sorted particle xo, at the middle of its cumulative weight,
! is linear between knots, and has a tail on each side of width
! sqrt(5)*h, with h = sqrt(2)*Neff^(-1/5) times the target standard
! deviation (the KDDM bandwidth rule with the weights' Neff), so particles
! can move a limited distance beyond the range of xo. The result is
! shifted and scaled to the exact posterior mean and variance
! (pf_qm_moments = 2), shifted to the mean only (1), or left as mapped (0).
!------------------------------------------------------------------------

integer,  intent(in)  :: ens_size
real(r8), intent(in)  :: ens(ens_size)     ! Current particles
real(r8), intent(in)  :: ens_mean          ! Target posterior mean
real(r8), intent(in)  :: ens_var           ! Target posterior variance
real(r8), intent(out) :: incr(ens_size)    ! Increment
real(r8), intent(in)  :: loc               ! Localization coefficient
real(r8), intent(in)  :: ens_s(ens_size)   ! Resampled particles
real(r8), intent(in)  :: xo(ens_size)      ! Particles the weights refer to
real(r8), intent(in)  :: w(ens_size)       ! Normalized posterior weights of xo
integer,  intent(in)  :: io(ens_size)      ! Sort order of xo (ascending)

real(r8) :: b(ens_size), y(ens_size), xa(ens_size)
real(r8) :: xk(0:ens_size+1), pk(0:ens_size+1)
real(r8) :: Ne_r8, sig_t, neff, r, cw, q, dp, f, mu, sd, tol_p
integer  :: ib(ens_size), j, k

Ne_r8 = real(ens_size, r8)

! Ranks of the blended particles
b = loc*(ens_s - ens_mean) + (1.0_r8 - loc)*(ens - ens_mean)
call index_sort(b, ib, ens_size)

! Target CDF knots: sorted xo at mid-point cumulative weights, plus tails
! (variance floor absolute only with pf_abs_floors, see pf_update)
if (pf_abs_floors) then
   sig_t = sqrt(max(ens_var, 1.0e-12_r8))
else
   sig_t = sqrt(max(ens_var, 0.0_r8))
end if
neff  = 1.0_r8 / sum(w*w)
r     = sqrt(5.0_r8) * sqrt(2.0_r8) * neff**(-0.2_r8) * sig_t
cw = 0.0_r8
do j = 1, ens_size
   xk(j) = xo(io(j))
   pk(j) = cw + 0.5_r8*w(io(j))
   cw    = cw + w(io(j))
end do
xk(0) = xk(1) - r;         pk(0) = 0.0_r8
xk(ens_size+1) = xk(ens_size) + r;  pk(ens_size+1) = 1.0_r8

! Inverse CDF at q = (k - 1/2)/Ne; j is the last knot with pk(j) <= q
j = 0
do k = 1, ens_size
   q = (real(k, r8) - 0.5_r8) / Ne_r8
   do while (j < ens_size .and. pk(j+1) <= q)
      j = j + 1
   end do
   dp = pk(j+1) - pk(j)
   f  = (q - pk(j)) / max(dp, 1.0e-300_r8)
   f  = min(max(f, 0.0_r8), 1.0_r8)
   y(k) = xk(j) + f*(xk(j+1) - xk(j))
end do

! Assign the quantiles by rank, then fit the posterior mean and variance
do k = 1, ens_size
   xa(ib(k)) = y(k)
end do
mu = sum(xa)/Ne_r8
sd = sqrt(sum((xa - mu)**2)/(Ne_r8 - 1.0_r8))
if (pf_abs_floors) then
   tol_p = 1.0e-12_r8
else
   tol_p = 1.0e-12_r8*max(abs(mu), tiny(1.0_r8))
end if
if (sd <= tol_p) then
   xa = ens_s
else if (pf_qm_moments == 2) then
   xa = ens_mean + (xa - mu)*(sig_t/sd)
else if (pf_qm_moments == 1) then
   xa = xa - mu + ens_mean
end if

! Where the result is not finite, use the resampled particle
where (.not. (abs(xa) <= huge(xa))) xa = ens_s

incr = xa - ens

end subroutine pf_update_qm

subroutine pf_kddm_update(xa, xo, w, ens_size, bound_flag, bw_factor, incr)

! --- Inputs/Outputs (1D for a single state element) ---
integer,  intent(in)    :: ens_size
integer,  intent(in)    :: bound_flag
real(r8), intent(in)    :: xa(ens_size)
real(r8), intent(in)    :: xo(ens_size)
real(r8), intent(in)    :: w(ens_size)
real(r8), intent(in)    :: bw_factor
real(r8), intent(out)   :: incr(ens_size)

! --- Local Variables ---
integer :: j, k
integer :: sort_idx(ens_size)

real(r8) :: mean_xo, variance, std_xo, bw_scale
real(r8) :: Z, min_cdf, max_cdf, q_target, interp_w
real(r8) :: t, qsum(ens_size), csum(ens_size)

! Working Arrays
real(r8) :: xd(ens_size), w_sort(ens_size)
real(r8) :: qf(ens_size), cdfxa(ens_size), qf_bounded(ens_size)
real(r8) :: xa_new(ens_size), r_nanals, r_nanalsm1

r_nanals=1.0_r8/float(ens_size)
r_nanalsm1=1.0_r8/float(ens_size-1)

! Calculate Standard Deviation for Bandwidth
variance = 0.0_r8
mean_xo = sum(xa) * r_nanals
do j = 1, ens_size
  variance = variance + (xa(j) - mean_xo)**2
end do
variance = variance * r_nanalsm1 ! Unbiased estimator
std_xo = sqrt(max(variance, 1.0E-16_r8)) 

bw_scale = bw_factor * sqrt(2.0_r8) * std_xo * (ens_size**(-0.2_r8))
bw_scale = max(bw_scale, 1.0E-12_r8) ! Safety floor
bw_scale = 1.0_r8 / bw_scale

! Sort particles and weights
call index_sort(xo, sort_idx, ens_size)
xd     = xo(sort_idx)
w_sort = w(sort_idx)

! Kernel sums. The kernel Z/sqrt(1+Z^2) is odd in Z, so each pair is
! evaluated once and used for both of its members.

! Prior quantiles: qf(j) = 0.5 + 0.5*mean_k K((xa_j - xa_k)/bw)
qsum = 0.0_r8
do j = 1, ens_size - 1
  do k = j + 1, ens_size
    Z = (xa(j) - xa(k)) * bw_scale
    t = Z / sqrt(1.0_r8 + Z*Z)
    qsum(j) = qsum(j) + t
    qsum(k) = qsum(k) - t
  end do
end do
qf = 0.5_r8 + 0.5_r8 * (qsum * r_nanals)

! Weighted posterior CDF at the sorted particles:
! cdfxa(k) = 0.5 + 0.5*sum_j w_j K((xd_k - xd_j)/bw)
csum = 0.0_r8
do k = 1, ens_size - 1
  do j = k + 1, ens_size
    Z = (xd(k) - xd(j)) * bw_scale
    t = Z / sqrt(1.0_r8 + Z*Z)
    csum(k) = csum(k) + w_sort(j) * t
    csum(j) = csum(j) - w_sort(k) * t
  end do
end do
cdfxa = 0.5_r8 + 0.5_r8 * csum

! Bound Quantiles
if (bound_flag == 2) then
  min_cdf = cdfxa(1)
  max_cdf = cdfxa(ens_size)
  do j = 1, ens_size
    qf_bounded(j) = MAX(min_cdf, MIN(max_cdf, qf(j)))
  end do

  ! Continuous Mapping (1D Linear Interpolation)
  do j = 1, ens_size
    q_target = qf_bounded(j)
    
    ! Catch bounds explicitly
    if (q_target <= cdfxa(1)) then
      xa_new(j) = xd(1)
    else if (q_target >= cdfxa(ens_size)) then
      xa_new(j) = xd(ens_size)
    else
      ! Search interval
      do k = 1, ens_size - 1
        if (q_target >= cdfxa(k) .and. q_target <= cdfxa(k+1)) then
          ! Protect against divide-by-zero if CDF is totally flat
          if (cdfxa(k+1) > cdfxa(k)) then
            interp_w = (q_target - cdfxa(k)) / (cdfxa(k+1) - cdfxa(k))
          else
            interp_w = 0.0_r8
          end if
          xa_new(j) = xd(k) + interp_w * (xd(k+1) - xd(k))
          exit
        end if
      end do
    end if
  end do
else
  ! Continuous Mapping with Deterministic Extrapolation
  do j = 1, ens_size
    q_target = qf(j) ! Notice: Use raw qf(j), NOT the hard-bounded version

    if (q_target <= cdfxa(1)) then
      ! Extrapolate using the slope between the first two sorted particles
      if (cdfxa(2) > cdfxa(1)) then
        interp_w = (q_target - cdfxa(1)) / (cdfxa(2) - cdfxa(1))
        xa_new(j) = xd(1) + interp_w * (xd(2) - xd(1))
      else
        xa_new(j) = xd(1)
      end if
    else if (q_target >= cdfxa(ens_size)) then
      ! Extrapolate using the slope between the last two sorted particles
      if (cdfxa(ens_size) > cdfxa(ens_size-1)) then
        interp_w = (q_target - cdfxa(ens_size-1)) / (cdfxa(ens_size) - cdfxa(ens_size-1))
        xa_new(j) = xd(ens_size-1) + interp_w * (xd(ens_size) - xd(ens_size-1))
      else
          xa_new(j) = xd(ens_size)
      end if
    else
      ! Standard Interpolation (Inside the bounds)
      do k = 1, ens_size - 1
        if (q_target >= cdfxa(k) .and. q_target <= cdfxa(k+1)) then
          if (cdfxa(k+1) > cdfxa(k)) then
            interp_w = (q_target - cdfxa(k)) / (cdfxa(k+1) - cdfxa(k))
          else
            interp_w = 0.0_r8
          end if
          xa_new(j) = xd(k) + interp_w * (xd(k+1) - xd(k))
          exit
        end if
      end do
    end if
  end do
end if
    
  ! Return increments of remapped samples in x
  incr = xa_new - xa

end subroutine pf_kddm_update

end module pf_tools

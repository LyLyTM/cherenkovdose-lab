"""Exact toy models around the headline numbers of arXiv:2612.40047.

Only the abstract was read.  Every quantity that needs an assumption the
abstract does not supply is labelled a toy scenario in the README.
Standard library only; rates are exact Fractions.
"""

from fractions import Fraction
import math

F = Fraction

# Gamma passing rates (global 3%/3 mm, 10% threshold), abstract values.
PROSTATE_TPS_MC = F(9739, 10000)      # 97.39%
PROSTATE_DOSE_CHER = F(9987, 10000)   # 99.87%
LUNG_TPS_MC = F(8702, 10000)          # 87.02%
LUNG_DOSE_CHER = F(6347, 10000)       # 63.47%
LUNG_BODY_EXCL = F(9636, 10000)       # 96.36% body excluding lungs
LUNG_REGION = F(3214, 10000)          # 32.14% in the lungs
LUNG_PTV = F(4040, 10000)             # 40.40% in the PTV

# Fraction of voxels above the 10% dose threshold recording no photons.
NO_PHOTON_LUNG = F(1, 2)              # 50%
NO_PHOTON_PTV = F(24, 100)            # 24%

# Median voxelwise relative standard errors in the lung PTV, mean of
# five simulations with the same phase-space records, different seeds.
RSE_DOSE = F(160, 10000)              # 1.60%
RSE_PHOTON = F(179, 10000)            # 1.79%
N_SIMS = 5

GAMMA_DOSE_PCT = F(3, 100)            # 3% dose criterion
GAMMA_DIST_MM = F(3, 1)               # 3 mm distance criterion
THRESHOLD = F(10, 100)                # 10% dose threshold


def fail_rate(passing):
    return 1 - passing


def odds(p):
    return p / (1 - p)


def odds_ratio(p, q):
    return odds(p) / odds(q)


def rounding_interval(pct_times_100):
    """Interval of true rates that round to the printed 2-decimal %."""
    return (F(2 * pct_times_100 - 1, 20000),
            F(2 * pct_times_100 + 1, 20000))


def mixture_weight(full, part_a, part_b):
    """Weight w with full = w*part_a + (1-w)*part_b (toy partition)."""
    return (full - part_b) / (part_a - part_b)


def pass_ceiling_with_photons(passing, no_photon):
    """Max pass rate among photon-bearing voxels if no-photon voxels
    never pass: passing = (1-no_photon)*a  ->  a = passing/(1-no_photon).
    Toy: assumes gamma is scored on the same above-threshold voxel set.
    """
    return passing / (1 - no_photon)


def pass_sum_lung():
    """Lung region: 0.5*a + 0.5*b = 0.3214  ->  a + b = 0.6428 exactly,
    so neither subgroup passes more than 64.28% (toy, same voxel set)."""
    return LUNG_REGION / NO_PHOTON_LUNG


def census_ab(passing, no_photon, step=5, tol=F(1, 200)):
    """Grid census of (a, b) subgroup pass rates in percent, step grid,
    whose mixture matches `passing` within tol (default 0.5 pp)."""
    hits = []
    for a in range(0, 101, step):
        for b in range(0, 101, step):
            mix = (1 - no_photon) * F(a, 100) + no_photon * F(b, 100)
            if abs(mix - passing) <= tol:
                hits.append((a, b))
    return hits


def effective_counts(rse):
    """Poisson toy: relative SE 1/sqrt(N)  ->  N = 1/rse^2 (float)."""
    return 1.0 / float(rse) ** 2


def single_sim_rse(rse_mean, n_sims=N_SIMS):
    """Undo the mean-of-n: one simulation's RSE is sqrt(n) larger."""
    return float(rse_mean) * math.sqrt(n_sims)


def noise_exceedance(sigma, criterion=float(GAMMA_DOSE_PCT)):
    """Toy independent-normal P(|noise| > criterion).  Ignores the 3 mm
    spatial rescue and any correlation between dose and photon noise."""
    z = criterion / sigma
    return z, math.erfc(z / math.sqrt(2.0))


def smallest_denominator(pct_times_100, limit=200000):
    """Smallest voxel count n for which some k/n rounds to the printed
    percentage.  A lower bound on the evaluated voxel count, if the
    printed rate is a plain voxel fraction."""
    lo, hi = rounding_interval(pct_times_100)
    for n in range(1, limit + 1):
        k = math.ceil(lo * n)
        if k < n and F(k, n) < hi:
            return n, k
    return None


def wilson(p, n, z=1.959964):
    """Wilson interval toy; voxels are spatially correlated, so this
    understates real uncertainty -- it only scales the headline."""
    p = float(p)
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def sample_size_two_proportions(p1, p2, z_a=1.959964, z_b=0.841621):
    """Per-group n for 80% power at 5% two-sided (normal toy)."""
    p1, p2 = float(p1), float(p2)
    pb = (p1 + p2) / 2
    num = (z_a * math.sqrt(2 * pb * (1 - pb))
           + z_b * math.sqrt(p1 * (1 - p1) + p2 * (1 - p2))) ** 2
    return num / (p1 - p2) ** 2


def spatial_rescue_pct(gradient_pct_per_mm):
    """Dose difference a 3 mm shift can absorb at a given gradient."""
    return GAMMA_DIST_MM * gradient_pct_per_mm


def two_region_deficit(air_fraction):
    """Toy: fraction f of dose deposited in air makes no light.  After
    independent normalisation a *uniform* f cancels; only spatial
    contrast matters.  Returns the un-normalised light deficit f and
    whether it alone exceeds the 3% gamma dose criterion."""
    return air_fraction, air_fraction > GAMMA_DOSE_PCT


# --- v0.2 additions -----------------------------------------------------
# All still toy scenarios around the same abstract numbers; each states
# the extra assumption it needs.

from statistics import NormalDist as _NormalDist

_NORM = _NormalDist()
ELECTRON_REST_KEV = 510.999  # general physics constant, not from abstract


def implied_sigma_pct(passing, criterion_pct=3.0):
    """Binormal toy: if the signed dose difference were normal with SD
    sigma (percent) and gamma passed exactly when |diff| <= criterion
    (no 3 mm spatial rescue), the observed pass rate implies
    sigma = criterion / z_{(1+pass)/2}."""
    z = _NORM.inv_cdf((1.0 + float(passing)) / 2.0)
    return criterion_pct / z


def pass_at_criterion(sigma_pct, criterion_pct):
    """Binormal toy pass rate at another dose criterion (same sigma)."""
    return 2.0 * _NORM.cdf(criterion_pct / sigma_pct) - 1.0


def criterion_for_pass(sigma_pct, target):
    """Binormal toy dose criterion (percent) needed for `target` pass."""
    return sigma_pct * _NORM.inv_cdf((1.0 + target) / 2.0)


def mixture_weight_bounds(full_x100, a_x100, b_x100):
    """Exact range of the toy mixture weight when all three printed
    percentages are rounded to two decimals (corner evaluation)."""
    corners = []
    for f in rounding_interval(full_x100):
        for a in rounding_interval(a_x100):
            for b in rounding_interval(b_x100):
                corners.append((f - b) / (a - b))
    return min(corners), max(corners)


def ptv_body_like_weight():
    """Toy: PTV pass as a mixture of body-like (96.36%) and lung-like
    (32.14%) voxels -> body-like weight 413/3211 ~ 12.86%."""
    return mixture_weight(LUNG_PTV, LUNG_BODY_EXCL, LUNG_REGION)


def required_noise_correlation(exceedance, criterion_pct=3.0):
    """Dose and photon noise come from the same particle histories, so
    they need not be independent.  With median RSEs s1, s2 (percent)
    and correlation rho, sigma_diff^2 = s1^2 + s2^2 - 2*rho*s1*s2.
    Returns the rho needed for the normal-toy P(|diff| > criterion)
    to be at most `exceedance` (negative means independence suffices)."""
    s1 = float(RSE_DOSE) * 100.0
    s2 = float(RSE_PHOTON) * 100.0
    z = _NORM.inv_cdf(1.0 - exceedance / 2.0)
    sigma_max = criterion_pct / z
    return (s1 * s1 + s2 * s2 - sigma_max ** 2) / (2.0 * s1 * s2)


def poisson_lambda_from_zero(p_zero):
    """If photon counts were unweighted Poisson, a zero fraction p0
    implies mean count lambda = -ln(p0)."""
    return -math.log(float(p_zero))


def structural_zero_bounds(p_zero, lambda_min):
    """Two-component toy: fraction f of voxels is structural (air,
    never any photon), the rest Poisson with mean >= lambda_min.
    p0 = f + (1-f)*exp(-lambda)  ->  f in [p0 - exp(-lambda_min)
    adjusted, p0]; returns (f_lo, f_hi) with f_hi = p0 exactly."""
    p0 = float(p_zero)
    e = math.exp(-lambda_min)
    f_lo = (p0 - e) / (1.0 - e) if e < p0 else 0.0
    return max(f_lo, 0.0), p0


def sims_needed(rse, target, n_sims=N_SIMS):
    """Simulations needed for the mean-of-n RSE to reach `target`
    (RSE scales as 1/sqrt(n)); returns the exact real number."""
    return n_sims * (float(rse) / float(target)) ** 2


def cherenkov_threshold_kev(refractive_index):
    """Electron kinetic-energy threshold for Cherenkov emission:
    beta > 1/n.  General physics, not from the abstract: water
    (n=1.33) ~264 keV; air (n=1.000293) ~20.6 MeV, above the electron
    energies a 6/10 MV beam produces, so air voxels are truly dark."""
    beta = 1.0 / refractive_index
    gamma = 1.0 / math.sqrt(1.0 - beta * beta)
    return (gamma - 1.0) * ELECTRON_REST_KEV


def frank_tamm_factor(beta, refractive_index):
    """Frank-Tamm yield factor (1 - 1/(beta^2 n^2)); <= 0 means no
    emission.  At beta=1: water 0.4347, tissue n=1.40 -> 0.4898,
    air 0.0006 (and unreachable beta anyway)."""
    return 1.0 - 1.0 / (beta * beta * refractive_index ** 2)


def threshold_shell_pass(passing, alpha, shell_pass):
    """Toy threshold sensitivity: lowering the 10% dose threshold adds
    a shell of voxels alpha times the current count, passing at rate
    shell_pass; returns the new overall pass rate (exact Fraction)."""
    return (passing + alpha * shell_pass) / (1 + alpha)

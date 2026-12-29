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

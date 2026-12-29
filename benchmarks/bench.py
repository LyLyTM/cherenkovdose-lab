"""Print the headline tables. Run: python3 -m benchmarks.bench"""
import math
import os
import sys
from fractions import Fraction as F

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from cherenkovdose_lab.core import (
    PROSTATE_TPS_MC, PROSTATE_DOSE_CHER, LUNG_TPS_MC, LUNG_DOSE_CHER,
    LUNG_BODY_EXCL, LUNG_REGION, LUNG_PTV, NO_PHOTON_LUNG, NO_PHOTON_PTV,
    RSE_DOSE, RSE_PHOTON, fail_rate, odds_ratio, mixture_weight,
    pass_ceiling_with_photons, pass_sum_lung, census_ab,
    effective_counts, single_sim_rse, noise_exceedance,
    smallest_denominator, wilson, sample_size_two_proportions,
    spatial_rescue_pct,
)


def pct(x):
    return f"{float(x) * 100:.2f}%"


print("== 1. Passing / failing (3%/3 mm, 10% threshold) ==")
for name, p in [("prostate TPS-MC", PROSTATE_TPS_MC),
                ("prostate dose-Cherenkov", PROSTATE_DOSE_CHER),
                ("lung TPS-MC", LUNG_TPS_MC),
                ("lung dose-Cherenkov", LUNG_DOSE_CHER),
                ("lung body excl. lungs", LUNG_BODY_EXCL),
                ("lung region", LUNG_REGION),
                ("lung PTV", LUNG_PTV)]:
    print(f"{name:26s} pass {pct(p):>7s}  fail {pct(fail_rate(p)):>7s}")
print("prostate fail ratio TPS/Cher  ",
      fail_rate(PROSTATE_TPS_MC) / fail_rate(PROSTATE_DOSE_CHER))
print("lung fail ratio Cher/TPS      ",
      fail_rate(LUNG_DOSE_CHER) / fail_rate(LUNG_TPS_MC),
      float(fail_rate(LUNG_DOSE_CHER) / fail_rate(LUNG_TPS_MC)))
print("lung/prostate Cher fail ratio ",
      fail_rate(LUNG_DOSE_CHER) / fail_rate(PROSTATE_DOSE_CHER))
print("OR body-excl vs lung region   ",
      float(odds_ratio(LUNG_BODY_EXCL, LUNG_REGION)))

print("\n== 2. Mixture decomposition (toy partition) ==")
w = mixture_weight(LUNG_DOSE_CHER, LUNG_BODY_EXCL, LUNG_REGION)
print(f"full lung = w*body-excl + (1-w)*lungs  ->  w = {w} = {float(w):.4f}")

print("\n== 3. No-photon ceilings (toy, same voxel set) ==")
print(f"lung: a+b = {pass_sum_lung()} = {float(pass_sum_lung()):.4f} "
      f"(a=photon voxels, b=no-photon voxels)")
print(f"PTV : a <= {pass_ceiling_with_photons(LUNG_PTV, NO_PHOTON_PTV)} "
      f"= {float(pass_ceiling_with_photons(LUNG_PTV, NO_PHOTON_PTV)):.4f}")
print(f"census grid step5 tol0.5pp: lung "
      f"{len(census_ab(LUNG_REGION, NO_PHOTON_LUNG))}/441, PTV "
      f"{len(census_ab(LUNG_PTV, NO_PHOTON_PTV))}/441")

print("\n== 4. Noise budget (PTV median RSE, mean of 5 sims) ==")
for name, rse in [("dose", RSE_DOSE), ("photon", RSE_PHOTON)]:
    z, p = noise_exceedance(float(rse))
    print(f"{name:7s} RSE {pct(rse)}  N_eff~{effective_counts(rse):.0f}  "
          f"single-sim {single_sim_rse(rse) * 100:.2f}%  "
          f"P(|noise|>3%)~{p:.4f} (z={z:.3f})")
z, p = noise_exceedance(math.hypot(float(RSE_DOSE), float(RSE_PHOTON)))
print(f"combined independent toy: sigma="
      f"{math.hypot(float(RSE_DOSE), float(RSE_PHOTON)) * 100:.2f}%  "
      f"P(|diff|>3%)~{p:.4f}")

print("\n== 5. Smallest compatible voxel denominators ==")
for name, x in [("prostate TPS-MC", 9739), ("prostate dose-Cher", 9987),
                ("lung TPS-MC", 8702), ("lung dose-Cher", 6347),
                ("body excl.", 9636), ("lung region", 3214),
                ("PTV", 4040)]:
    print(f"{name:20s} {smallest_denominator(x)}")

print("\n== 6. Wilson / sample-size toys (voxels correlated: scale only) ==")
for name, p in [("lung dose-Cher", LUNG_DOSE_CHER),
                ("body excl.", LUNG_BODY_EXCL),
                ("prostate dose-Cher", PROSTATE_DOSE_CHER)]:
    lo, hi = wilson(p, 1000)
    print(f"{name:20s} n=1000 Wilson [{lo:.4f}, {hi:.4f}]")
print("n/group lung Cher vs TPS  ",
      round(sample_size_two_proportions(LUNG_DOSE_CHER, LUNG_TPS_MC), 1))
print("n/group prostate Cher/TPS ",
      round(sample_size_two_proportions(PROSTATE_DOSE_CHER,
                                        PROSTATE_TPS_MC), 1))

print("\n== 7. Spatial rescue: 3 mm at gradient g ==")
for g in [F(1, 200), F(1, 100), F(2, 100), F(5, 100), F(10, 100)]:
    print(f"g={float(g) * 100:.1f}%/mm  rescue {pct(spatial_rescue_pct(g))}")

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
    spatial_rescue_pct, implied_sigma_pct, pass_at_criterion,
    criterion_for_pass, mixture_weight_bounds, ptv_body_like_weight,
    required_noise_correlation, poisson_lambda_from_zero,
    structural_zero_bounds, sims_needed, cherenkov_threshold_kev,
    frank_tamm_factor, threshold_shell_pass,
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


print("\n== 8. Binormal toy: implied sigma and criterion scaling (v0.2) ==")
for name, p in [("prostate TPS-MC", PROSTATE_TPS_MC),
                ("prostate dose-Cherenkov", PROSTATE_DOSE_CHER),
                ("lung TPS-MC", LUNG_TPS_MC),
                ("lung dose-Cherenkov", LUNG_DOSE_CHER),
                ("body excl. lungs", LUNG_BODY_EXCL),
                ("lung region", LUNG_REGION),
                ("lung PTV", LUNG_PTV)]:
    sig = implied_sigma_pct(p)
    print(f"{name:26s} sigma~{sig:5.2f}%  pass@1% {pass_at_criterion(sig,1):.3f}"
          f"  @2% {pass_at_criterion(sig,2):.3f}  @5% {pass_at_criterion(sig,5):.3f}"
          f"  crit-for-95% {criterion_for_pass(sig,0.95):5.2f}%")

print("\n== 9. Mixture weights with rounding bounds (v0.2) ==")
lo, hi = mixture_weight_bounds(6347, 9636, 3214)
print(f"lung full: w in [{float(lo):.5f}, {float(hi):.5f}]")
print(f"PTV body-like weight {ptv_body_like_weight()} "
      f"= {float(ptv_body_like_weight()):.4f}")
lo, hi = mixture_weight_bounds(4040, 9636, 3214)
print(f"PTV: w in [{float(lo):.5f}, {float(hi):.5f}]")

print("\n== 10. Same-history noise correlation needed (v0.2) ==")
for exc in (0.10, 0.05, 0.01, 0.001):
    print(f"P(|diff|>3%) <= {exc:6.3f}  needs rho >= "
          f"{required_noise_correlation(exc):.4f}")

print("\n== 11. Zero-photon voxels: structural, not statistical (v0.2) ==")
for name, p0 in [("lung", NO_PHOTON_LUNG), ("PTV", NO_PHOTON_PTV)]:
    lam = poisson_lambda_from_zero(p0)
    lo, hi = structural_zero_bounds(p0, 20)
    print(f"{name}: p0={float(p0):.2f} Poisson lambda={lam:.4f}  "
          f"structural f in [{lo:.6f}, {hi:.2f}] if lambda>=20 elsewhere")
print(f"photon N_eff from RSE ~{effective_counts(RSE_PHOTON):.0f} vs "
      f"lambda_PTV {poisson_lambda_from_zero(NO_PHOTON_PTV):.3f}")

print("\n== 12. Simulations to halve RSE / reach 1% (v0.2) ==")
for name, rse in [("dose", RSE_DOSE), ("photon", RSE_PHOTON)]:
    print(f"{name}: to 1% needs {sims_needed(rse, F(1,100)):.1f} sims, "
          f"to 0.5% needs {sims_needed(rse, F(1,200)):.1f}")

print("\n== 13. Cherenkov threshold physics (general, v0.2) ==")
for name, n in [("water", 1.33), ("tissue", 1.40), ("air", 1.000293)]:
    print(f"{name:7s} n={n:<9} KE threshold "
          f"{cherenkov_threshold_kev(n):9.1f} keV  Frank-Tamm(beta=1) "
          f"{frank_tamm_factor(1.0, n):.4f}")

print("\n== 14. Threshold-shell sensitivity toy (v0.2) ==")
for alpha in (F(1, 4), F(1, 2), F(1)):
    row = "  ".join(
        f"q={float(q):.2f}:{float(threshold_shell_pass(LUNG_DOSE_CHER, alpha, q)):.4f}"
        for q in (F(0), LUNG_REGION, LUNG_DOSE_CHER))
    print(f"alpha={float(alpha):.2f}  {row}")

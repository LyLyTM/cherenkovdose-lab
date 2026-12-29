import math
import unittest
from fractions import Fraction as F

from cherenkovdose_lab.core import (
    PROSTATE_TPS_MC, PROSTATE_DOSE_CHER, LUNG_TPS_MC, LUNG_DOSE_CHER,
    LUNG_BODY_EXCL, LUNG_REGION, LUNG_PTV, NO_PHOTON_LUNG, NO_PHOTON_PTV,
    RSE_DOSE, RSE_PHOTON, fail_rate, odds_ratio, rounding_interval,
    mixture_weight, pass_ceiling_with_photons, pass_sum_lung, census_ab,
    effective_counts, single_sim_rse, noise_exceedance,
    smallest_denominator, wilson, sample_size_two_proportions,
    spatial_rescue_pct, two_region_deficit,
    implied_sigma_pct, pass_at_criterion, criterion_for_pass,
    mixture_weight_bounds, ptv_body_like_weight,
    required_noise_correlation, poisson_lambda_from_zero,
    structural_zero_bounds, sims_needed, cherenkov_threshold_kev,
    frank_tamm_factor, threshold_shell_pass,
)


class TestFailRates(unittest.TestCase):
    def test_prostate(self):
        self.assertEqual(fail_rate(PROSTATE_TPS_MC), F(261, 10000))
        self.assertEqual(fail_rate(PROSTATE_DOSE_CHER), F(13, 10000))
        # TPS-vs-MC fails ~20x more often than dose-vs-Cherenkov.
        self.assertEqual(fail_rate(PROSTATE_TPS_MC)
                         / fail_rate(PROSTATE_DOSE_CHER), F(261, 13))

    def test_lung(self):
        self.assertEqual(fail_rate(LUNG_TPS_MC), F(649, 5000))
        self.assertEqual(fail_rate(LUNG_DOSE_CHER), F(3653, 10000))
        self.assertEqual(fail_rate(LUNG_DOSE_CHER)
                         / fail_rate(LUNG_TPS_MC), F(3653, 1298))

    def test_cross_case(self):
        # Lung dose-Cherenkov fails exactly 281x the prostate rate.
        self.assertEqual(fail_rate(LUNG_DOSE_CHER)
                         / fail_rate(PROSTATE_DOSE_CHER), 281)
        self.assertEqual(fail_rate(LUNG_TPS_MC)
                         / fail_rate(PROSTATE_TPS_MC), F(1298, 261))

    def test_regions(self):
        self.assertEqual(fail_rate(LUNG_BODY_EXCL), F(91, 2500))
        self.assertEqual(fail_rate(LUNG_REGION), F(3393, 5000))
        self.assertEqual(fail_rate(LUNG_PTV), F(149, 250))
        self.assertEqual(odds_ratio(LUNG_BODY_EXCL, LUNG_REGION),
                         F(628749, 11249))

    def test_odds_ratios(self):
        self.assertEqual(odds_ratio(PROSTATE_DOSE_CHER, PROSTATE_TPS_MC),
                         F(2606607, 126607))
        self.assertEqual(odds_ratio(LUNG_DOSE_CHER, LUNG_TPS_MC),
                         F(4119203, 15894203))

    def test_rounding_order_robust(self):
        # Prostate dose-Cherenkov > TPS-MC and lung the reverse, even
        # after 2-decimal rounding intervals are accounted for.
        self.assertGreater(rounding_interval(9987)[0],
                           rounding_interval(9739)[1])
        self.assertLess(rounding_interval(6347)[1],
                        rounding_interval(8702)[0])
        self.assertLess(rounding_interval(3214)[1],
                        rounding_interval(9636)[0])


class TestMixtureAndCeilings(unittest.TestCase):
    def test_mixture_weight(self):
        w = mixture_weight(LUNG_DOSE_CHER, LUNG_BODY_EXCL, LUNG_REGION)
        self.assertEqual(w, F(241, 494))
        self.assertAlmostEqual(float(w), 0.4879, places=3)

    def test_lung_pass_sum(self):
        self.assertEqual(pass_sum_lung(), F(1607, 2500))

    def test_ptv_ceiling(self):
        a = pass_ceiling_with_photons(LUNG_PTV, NO_PHOTON_PTV)
        self.assertEqual(a, F(101, 190))
        self.assertLess(a, F(54, 100))

    def test_lung_ceiling(self):
        a = pass_ceiling_with_photons(LUNG_REGION, NO_PHOTON_LUNG)
        self.assertEqual(a, F(1607, 2500))

    def test_census(self):
        self.assertEqual(len(census_ab(LUNG_REGION, NO_PHOTON_LUNG)), 14)
        self.assertEqual(len(census_ab(LUNG_PTV, NO_PHOTON_PTV)), 5)


class TestNoise(unittest.TestCase):
    def test_rse_ratio(self):
        self.assertEqual(RSE_PHOTON / RSE_DOSE, F(179, 160))
        self.assertAlmostEqual(float((RSE_PHOTON / RSE_DOSE) ** 2),
                               1.2516, places=4)

    def test_effective_counts(self):
        self.assertAlmostEqual(effective_counts(RSE_DOSE), 3906.25)
        self.assertAlmostEqual(effective_counts(RSE_PHOTON), 3121.0,
                               delta=0.01)

    def test_single_sim(self):
        self.assertAlmostEqual(single_sim_rse(RSE_DOSE), 0.03578,
                               places=4)
        self.assertAlmostEqual(single_sim_rse(RSE_PHOTON), 0.04003,
                               places=4)
        # One simulation alone: photon RSE exceeds the 3% criterion.
        self.assertGreater(single_sim_rse(RSE_PHOTON), 0.03)

    def test_exceedance(self):
        z, p = noise_exceedance(0.016)
        self.assertAlmostEqual(z, 1.875)
        self.assertAlmostEqual(p, 0.0608, places=3)
        z, p = noise_exceedance(0.0179)
        self.assertAlmostEqual(p, 0.0937, places=3)
        z, p = noise_exceedance(math.hypot(0.016, 0.0179))
        self.assertAlmostEqual(p, 0.2115, places=3)

    def test_rse_fraction_of_criterion(self):
        self.assertEqual(RSE_DOSE / F(3, 100), F(8, 15))
        self.assertEqual(RSE_PHOTON / F(3, 100), F(179, 300))


class TestDenominatorsAndScale(unittest.TestCase):
    def test_smallest_denominators(self):
        self.assertEqual(smallest_denominator(9987), (741, 740))
        self.assertEqual(smallest_denominator(9739), (115, 112))
        self.assertEqual(smallest_denominator(8702), (131, 114))
        self.assertEqual(smallest_denominator(6347), (167, 106))
        self.assertEqual(smallest_denominator(9636), (55, 53))
        self.assertEqual(smallest_denominator(3214), (28, 9))
        self.assertEqual(smallest_denominator(4040), (99, 40))

    def test_wilson_toy(self):
        lo, hi = wilson(LUNG_DOSE_CHER, 1000)
        self.assertAlmostEqual(lo, 0.6044, places=3)
        self.assertAlmostEqual(hi, 0.6640, places=3)
        lo2, _ = wilson(LUNG_BODY_EXCL, 1000)
        self.assertGreater(lo2, hi)  # disjoint at n=1000 toy

    def test_sample_sizes(self):
        self.assertAlmostEqual(
            sample_size_two_proportions(LUNG_DOSE_CHER, LUNG_TPS_MC),
            51.5, delta=0.5)
        self.assertAlmostEqual(
            sample_size_two_proportions(PROSTATE_DOSE_CHER,
                                        PROSTATE_TPS_MC),
            343.7, delta=1.0)


class TestGammaGeometry(unittest.TestCase):
    def test_spatial_rescue(self):
        self.assertEqual(spatial_rescue_pct(F(1, 100)), F(3, 100))
        self.assertEqual(spatial_rescue_pct(F(5, 100)), F(15, 100))

    def test_two_region(self):
        self.assertEqual(two_region_deficit(F(1, 50)), (F(1, 50), False))
        self.assertEqual(two_region_deficit(F(1, 2)), (F(1, 2), True))



class TestV02(unittest.TestCase):
    def test_implied_sigma(self):
        self.assertAlmostEqual(implied_sigma_pct(PROSTATE_DOSE_CHER),
                               0.933, delta=0.005)
        self.assertAlmostEqual(implied_sigma_pct(LUNG_DOSE_CHER),
                               3.314, delta=0.005)
        self.assertAlmostEqual(implied_sigma_pct(LUNG_REGION),
                               7.240, delta=0.01)
        self.assertAlmostEqual(implied_sigma_pct(LUNG_PTV),
                               5.659, delta=0.01)
        # Round trip: sigma back to the printed pass rate at 3%.
        for p in (PROSTATE_DOSE_CHER, LUNG_DOSE_CHER, LUNG_REGION):
            self.assertAlmostEqual(
                pass_at_criterion(implied_sigma_pct(p), 3.0),
                float(p), places=9)

    def test_criterion_for_95(self):
        # Lung region would need a ~14.2% dose criterion for 95% pass
        # in the binormal toy; prostate dose-Cherenkov only ~1.83%.
        self.assertAlmostEqual(
            criterion_for_pass(implied_sigma_pct(LUNG_REGION), 0.95),
            14.19, delta=0.05)
        self.assertAlmostEqual(
            criterion_for_pass(implied_sigma_pct(PROSTATE_DOSE_CHER), 0.95),
            1.83, delta=0.02)
        self.assertAlmostEqual(
            pass_at_criterion(implied_sigma_pct(LUNG_DOSE_CHER), 2.0),
            0.4539, delta=0.001)

    def test_mixture_bounds_and_ptv(self):
        lo, hi = mixture_weight_bounds(6347, 9636, 3214)
        self.assertAlmostEqual(float(lo), 0.48770, delta=0.0001)
        self.assertAlmostEqual(float(hi), 0.48801, delta=0.0001)
        self.assertEqual(ptv_body_like_weight(), F(413, 3211))
        lo, hi = mixture_weight_bounds(4040, 9636, 3214)
        self.assertLess(float(lo), 413 / 3211)
        self.assertGreater(float(hi), 413 / 3211)

    def test_required_correlation(self):
        self.assertAlmostEqual(required_noise_correlation(0.10),
                               0.4256, delta=0.002)
        self.assertAlmostEqual(required_noise_correlation(0.05),
                               0.5973, delta=0.002)
        self.assertAlmostEqual(required_noise_correlation(0.01),
                               0.7695, delta=0.002)
        # Independence (rho=0) gives exceedance ~21.15% > 10%.
        self.assertGreater(required_noise_correlation(0.10), 0.0)

    def test_poisson_zero_vs_rse(self):
        self.assertAlmostEqual(poisson_lambda_from_zero(NO_PHOTON_LUNG),
                               math.log(2), places=12)
        self.assertAlmostEqual(poisson_lambda_from_zero(NO_PHOTON_PTV),
                               1.4271, delta=0.001)
        # RSE-implied effective counts dwarf the Poisson-zero lambda:
        # zero voxels must be structural, not statistical.
        self.assertGreater(effective_counts(RSE_PHOTON)
                           / poisson_lambda_from_zero(NO_PHOTON_PTV), 2000)
        lo, hi = structural_zero_bounds(NO_PHOTON_PTV, 20)
        self.assertAlmostEqual(lo, 0.24, delta=1e-8)
        self.assertEqual(hi, 0.24)
        lo, _ = structural_zero_bounds(NO_PHOTON_LUNG, 7)
        self.assertGreater(lo, 0.499)

    def test_sims_needed(self):
        self.assertAlmostEqual(sims_needed(RSE_PHOTON, F(1, 100)),
                               16.02, delta=0.01)
        self.assertAlmostEqual(sims_needed(RSE_DOSE, F(1, 100)),
                               12.8, delta=0.01)
        self.assertAlmostEqual(sims_needed(RSE_PHOTON, F(1, 200)),
                               64.08, delta=0.02)

    def test_cherenkov_threshold_physics(self):
        self.assertAlmostEqual(cherenkov_threshold_kev(1.33),
                               264.1, delta=0.5)
        self.assertAlmostEqual(cherenkov_threshold_kev(1.40),
                               219.2, delta=0.5)
        # Air threshold ~20.6 MeV: above 6/10 MV electron energies.
        self.assertGreater(cherenkov_threshold_kev(1.000293), 20000)
        self.assertAlmostEqual(frank_tamm_factor(1.0, 1.33),
                               0.4347, delta=0.0005)
        self.assertAlmostEqual(frank_tamm_factor(1.0, 1.40),
                               0.4898, delta=0.0005)
        self.assertLess(frank_tamm_factor(0.75, 1.33), 0.0)

    def test_threshold_shell(self):
        # Adding an equal-size shell passing at the lung-region rate
        # drags 63.47% down to ~47.81% (exact Fraction toy).
        got = threshold_shell_pass(LUNG_DOSE_CHER, F(1), LUNG_REGION)
        self.assertEqual(got, (LUNG_DOSE_CHER + LUNG_REGION) / 2)
        self.assertAlmostEqual(float(got), 0.4781, delta=0.0005)
        # A shell passing at the current rate changes nothing.
        self.assertEqual(
            threshold_shell_pass(LUNG_DOSE_CHER, F(1, 2), LUNG_DOSE_CHER),
            LUNG_DOSE_CHER)


if __name__ == "__main__":
    unittest.main()

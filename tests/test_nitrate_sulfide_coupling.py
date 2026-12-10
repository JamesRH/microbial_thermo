"""The claims in notebook 14: sulfide oxidation with stored nitrate.

The notebook compares DNRA (nitrate to ammonium) with denitrification (to N2)
for the large sulfur bacteria, at a stated cold shelf sediment: 10 C, pH 7.5,
total sulfide 100 uM, sulfate 28 mM, total ammonia 100 uM, N2 at 0.78 bar,
nitrate 100 mM (vacuole) or 25 uM (seawater). Each test pins one sentence of
its prose, with the tolerance set by the wording.

Nitrate goes in ``concentrations``, not ``total_concentrations``: it has no
acid-base family, and an unrecognised family key is ignored, leaving nitrate
at unit activity. ``test_nitrate_concentration_is_applied`` guards that.
"""

import math
import unittest
import warnings

import microbial_thermo as mt

warnings.filterwarnings("ignore", category=UserWarning)

DNRA = ("NH4+", "NO3-")
DENITRIFICATION = ("N2(g)", "NO3-")
STAGE_1 = ("HS-", "Sulfur(s)")
STAGE_2 = ("Sulfur(s)", "SO4-2")
OVERALL = ("HS-", "SO4-2")


def habitat(pH=7.5, nitrate=0.1):
    return mt.Conditions(
        temperature_c=10.0,
        pH=pH,
        total_concentrations={"sulfide": 1e-4, "sulfate": 28e-3, "ammonia": 1e-4},
        concentrations={"NO3-": nitrate},
        partial_pressures={"N2(g)": 0.78},
    )


def coupled(donor, acceptor, conditions):
    return mt.Reaction.from_couples(
        donor=donor, acceptor=acceptor, conditions=conditions, normalize_to="whole"
    )


def per_mole_of(reaction, backend_name):
    coefficients = {species.backend: v for species, v in reaction.coefficients.items()}
    return reaction.delta_G.magnitude / abs(float(coefficients[backend_name]))


def per_electron(reaction):
    return reaction.delta_G.magnitude / float(reaction.n_electrons)


class TestNitrateSulfideCoupling(unittest.TestCase):
    def test_overall_dnra_is_one_sulfide_per_nitrate(self):
        reaction = coupled(OVERALL, DNRA, habitat())
        coefficients = {s.backend: v for s, v in reaction.coefficients.items()}
        self.assertEqual(reaction.n_electrons, 8)
        self.assertEqual(coefficients["HS-"], -1)
        self.assertEqual(coefficients["NO3-"], -1)
        self.assertEqual(coefficients["SO4--"], 1)
        self.assertEqual(coefficients["NH4+"], 1)

    def test_denitrification_wins_per_electron_by_about_34(self):
        for donor in (STAGE_1, STAGE_2, OVERALL):
            with self.subTest(donor=donor):
                gap = per_electron(coupled(donor, DNRA, habitat())) - per_electron(
                    coupled(donor, DENITRIFICATION, habitat())
                )
                self.assertAlmostEqual(gap, 34.0, delta=1.0)

    def test_overall_routes_tie_per_nitrate_within_1_kJ(self):
        dnra = per_mole_of(coupled(OVERALL, DNRA, habitat()), "NO3-")
        denitrification = per_mole_of(coupled(OVERALL, DENITRIFICATION, habitat()), "NO3-")
        self.assertLess(abs(dnra - denitrification), 1.0)
        self.assertAlmostEqual(dnra, -451.0, delta=5.0)

    def test_overall_tie_within_3_percent_across_pH(self):
        for pH in range(0, 15):
            with self.subTest(pH=pH):
                conditions = habitat(pH=float(pH))
                dnra = per_mole_of(coupled(OVERALL, DNRA, conditions), "NO3-")
                other = per_mole_of(coupled(OVERALL, DENITRIFICATION, conditions), "NO3-")
                self.assertLess(abs(dnra - other) / abs(dnra), 0.035)

    def test_per_sulfide_ratio_is_eight_to_five(self):
        dnra = per_mole_of(coupled(OVERALL, DNRA, habitat()), "HS-")
        denitrification = per_mole_of(coupled(OVERALL, DENITRIFICATION, habitat()), "HS-")
        self.assertAlmostEqual(denitrification / dnra, 1.6, delta=0.02)

    def test_stage_1_favours_denitrification_per_nitrate_at_pH_7_to_8(self):
        for pH, low, high in ((7.0, 10.5, 12.5), (8.0, 21.0, 23.0)):
            with self.subTest(pH=pH):
                gap = per_mole_of(coupled(STAGE_1, DNRA, habitat(pH=pH)), "NO3-") - per_mole_of(
                    coupled(STAGE_1, DENITRIFICATION, habitat(pH=pH)), "NO3-"
                )
                self.assertGreater(gap, low)
                self.assertLess(gap, high)

    def test_stage_2_favours_dnra_per_nitrate(self):
        gap = per_mole_of(coupled(STAGE_2, DNRA, habitat()), "NO3-") - per_mole_of(
            coupled(STAGE_2, DENITRIFICATION, habitat()), "NO3-"
        )
        self.assertLess(gap, 0.0)

    def test_nitrate_concentration_is_applied(self):
        """The vacuole's extra drive equals RT ln of the concentration ratio."""
        inside = coupled(OVERALL, DNRA, habitat(nitrate=0.1)).delta_G.magnitude
        outside = coupled(OVERALL, DNRA, habitat(nitrate=25e-6)).delta_G.magnitude
        rt = 8.314462618e-3 * (10.0 + 273.15)
        self.assertAlmostEqual(outside - inside, rt * math.log(0.1 / 25e-6), places=2)


class TestSulfurGlobule(unittest.TestCase):
    """Notebook 14's globule section: what S0 stores, and what keeping it costs."""

    def test_globule_keeps_77_percent_and_stages_sum(self):
        stage_1 = per_mole_of(coupled(STAGE_1, DNRA, habitat()), "HS-")
        stage_2 = per_mole_of(coupled(STAGE_2, DNRA, habitat()), "Sulfur(s)")
        whole = per_mole_of(coupled(OVERALL, DNRA, habitat()), "HS-")
        self.assertAlmostEqual(stage_1 + stage_2, whole, places=6)
        self.assertAlmostEqual(stage_2 / whole, 0.77, delta=0.005)

    def test_stopping_at_S0_costs_about_9_percent_per_nitrate(self):
        stage_1 = per_mole_of(coupled(STAGE_1, DNRA, habitat()), "NO3-")
        stage_2 = per_mole_of(coupled(STAGE_2, DNRA, habitat()), "NO3-")
        whole = per_mole_of(coupled(OVERALL, DNRA, habitat()), "NO3-")
        self.assertAlmostEqual(1 - stage_1 / whole, 0.09, delta=0.01)
        self.assertAlmostEqual(stage_2 / whole - 1, 0.03, delta=0.01)
        # One nitrate on stage 1 and three on stage 2 make four on the whole.
        self.assertAlmostEqual(stage_1 + 3 * stage_2, 4 * whole, places=6)

    def test_globule_is_metastable_in_the_habitat(self):
        def per_sulfur(conditions, standard_prime=False):
            reaction = coupled(STAGE_2, ("HS-", "Sulfur(s)"), conditions)
            value = (
                reaction.delta_G_standard_prime.magnitude
                if standard_prime
                else reaction.delta_G.magnitude
            )
            coefficients = {s.backend: v for s, v in reaction.coefficients.items()}
            return value / abs(float(coefficients["Sulfur(s)"]))

        self.assertAlmostEqual(per_sulfur(mt.Conditions(pH=7.0), True), 10.1, delta=0.2)
        values = []
        for pH in (7.0, 7.5, 8.0):
            for sulfide in (1e-3, 1e-4, 1e-5):
                conditions = mt.Conditions(
                    temperature_c=10.0,
                    pH=pH,
                    total_concentrations={"sulfide": sulfide, "sulfate": 28e-3},
                )
                values.append(per_sulfur(conditions))
        self.assertGreater(min(values), -18.0)
        self.assertLess(max(values), -4.0 + 0.1)
        self.assertLess(min(values), -17.0)


if __name__ == "__main__":
    unittest.main()

"""Acid-base speciation.

p*K*a values are computed from the backend, not tabulated, so these tests
double as a check that the backend's formation energies are internally
consistent: getting acetate's p*K*a right to two decimals requires both
acetate and acetic acid to be right.
"""

import unittest
import warnings

import microbial_thermo as mt
from microbial_thermo.exceptions import MicrobialThermoError
from microbial_thermo.speciation import (
    default_families,
    dominant,
    family_by_name,
    family_for,
    fraction_of,
    fractions,
    near_pKa,
    pKa,
    pKa_ladder,
    speciation_table,
)


class TestPkaValues(unittest.TestCase):
    """Computed p*K*a against published values at 25 C."""

    PUBLISHED = {
        "sulfide": [7.00],
        "carbonate": [6.35, 10.33],
        "ammonia": [9.25],
        # CRC Handbook (via pKb = 14 - pKa): 10.66, 10.73, 9.80.
        "methylamine": [10.66],
        "dimethylamine": [10.73],
        "trimethylamine": [9.80],
        "phosphate": [2.15, 7.20, 12.35],
        "acetate": [4.76],
        "lactate": [3.86],
        "formate": [3.75],
        "propanoate": [4.87],
        "butanoate": [4.82],
        # CRC Handbook: sulfurous acid 1.86, 7.20; thiosulfuric acid 0.6, 1.74.
        "sulfite": [1.86, 7.20],
        "thiosulfate": [0.6, 1.74],
        "nitrite": [3.25],
        "sulfate": [1.99],
        "arsenate": [2.24, 6.96, 11.50],
        "arsenite": [9.23],
        # Circular, and listed only so every family is covered: one member of
        # each was derived from exactly this pKa (supplemental_gibbs.yaml), so
        # agreement checks the arithmetic of the derivation, not the data.
        "hydroxylamine": [5.96],
        "hydrazine": [7.99],
        # CRC Handbook, 84th ed.: selenic acid pKa2 1.7, chromic acid 6.49.
        "selenate": [1.7],
        "chromate": [6.49],
    }

    #: Families whose data disagree with the published value by more than any
    #: tolerance could honestly cover, as (published, what these data give).
    #: They are pinned to the data's value so that a change is noticed, and
    #: recorded rather than corrected. Selenite: the CRC Handbook (84th ed.)
    #: tabulates 8.32 for HSeO3-/SeO3--; these data give 7.29, a full unit
    #: lower, which is also where the selenium Eh-pH diagram draws the
    #: boundary (notebook 11). Some compilations quote 7.3.
    KNOWN_DISAGREEMENTS = {"selenite": (8.32, 7.29)}

    #: Families needing a wider tolerance than the default, with the reason.
    #: Arsenic acid's second pKa is genuinely unsettled in the literature --
    #: compilations put it anywhere from about 6.76 to 7.08 -- so holding the
    #: database to 0.1 of any one of them would be asserting a precision the
    #: published values do not have. speq21.dat gives 6.76, at the low end of
    #: that range. The other two arsenate steps agree to better than 0.1.
    #: Both dimethylamine members come from one source (Robinson et al. 2024,
    #: README #31), whose pair gives 10.85 at 25 C, 0.12 above the CRC value.
    #: The tolerance takes the source as published rather than adjusting it.
    #: Selenate: these data give 1.91, 0.21 above the CRC value; as for
    #: arsenate, the tolerance takes the data as they are.
    TOLERANCE = {"arsenate": 0.25, "dimethylamine": 0.15, "selenate": 0.25}
    DEFAULT_TOLERANCE = 0.1

    def test_every_family_matches_published_values(self):
        for name, expected in self.PUBLISHED.items():
            with self.subTest(family=name):
                computed = pKa_ladder(name, temperature_c=25.0)
                self.assertEqual(len(computed), len(expected))
                delta = self.TOLERANCE.get(name, self.DEFAULT_TOLERANCE)
                for got, want in zip(computed, expected, strict=True):
                    self.assertAlmostEqual(got, want, delta=delta)

    def test_known_disagreements_are_pinned(self):
        for name, (published, data) in self.KNOWN_DISAGREEMENTS.items():
            with self.subTest(family=name):
                (computed,) = pKa_ladder(name, temperature_c=25.0)
                self.assertAlmostEqual(computed, data, delta=0.02)
                self.assertGreater(abs(computed - published), 0.5)

    def test_all_families_load(self):
        self.assertEqual(
            len(default_families()), len(self.PUBLISHED) + len(self.KNOWN_DISAGREEMENTS)
        )

    def test_carbonate_first_step_is_balanced_with_water(self):
        """CO2(aq) + H2O = HCO3- + H+, not a bare proton loss.

        Ignoring the water puts pKa1 tens of units out, so this is the case
        that would silently break a naive implementation.
        """
        value = pKa("CO2(aq)", "HCO3-", temperature_c=25.0)
        self.assertAlmostEqual(value, 6.35, delta=0.1)

    def test_pka_shifts_with_temperature(self):
        cold = pKa("H2S(aq)", "HS-", temperature_c=5.0)
        hot = pKa("H2S(aq)", "HS-", temperature_c=95.0)
        self.assertNotAlmostEqual(cold, hot, places=1)

    def test_mismatched_pair_raises(self):
        with self.assertRaises(MicrobialThermoError):
            pKa("H2S(aq)", "SO4-2")


class TestFractions(unittest.TestCase):
    def test_fractions_sum_to_one(self):
        for name in ("sulfide", "carbonate", "phosphate", "ammonia"):
            for ph in (1.0, 4.0, 7.0, 10.0, 13.0):
                with self.subTest(family=name, pH=ph):
                    total = sum(fractions(name, ph).values())
                    self.assertAlmostEqual(total, 1.0, places=9)

    def test_sulfide_is_evenly_split_at_its_pka(self):
        """The motivating case: at pH 7 sulfide is close to 50/50, so naming
        a single form is very nearly a coin flip."""
        distribution = fractions("sulfide", 6.99)
        for value in distribution.values():
            self.assertAlmostEqual(value, 0.5, delta=0.01)

    def test_extreme_ph_does_not_overflow(self):
        """Relative abundances are built in log space; a triprotic acid at
        pH 0 would overflow otherwise."""
        distribution = fractions("phosphate", 0.0)
        self.assertAlmostEqual(sum(distribution.values()), 1.0, places=9)
        self.assertTrue(all(0.0 <= v <= 1.0 for v in distribution.values()))

    def test_dominant_form_tracks_ph(self):
        expected = {
            5.0: "H2S(aq)",
            6.0: "H2S(aq)",
            8.0: "HS-",
            9.0: "HS-",
        }
        for ph, backend_name in expected.items():
            with self.subTest(pH=ph):
                member, _ = dominant("sulfide", ph)
                self.assertEqual(member.backend, backend_name)

    def test_bicarbonate_dominates_at_circumneutral_ph(self):
        member, value = dominant("carbonate", 7.5)
        self.assertEqual(member.backend, "HCO3-")
        self.assertGreater(value, 0.9)

    def test_fraction_of_species_outside_any_family_is_one(self):
        self.assertEqual(fraction_of("O2(aq)", 7.0), 1.0)
        self.assertEqual(fraction_of("Fe+2", 7.0), 1.0)

    def test_speciation_table_columns(self):
        frame = speciation_table("carbonate", 7.5)
        self.assertEqual(len(frame), 3)
        self.assertAlmostEqual(frame["fraction"].sum(), 1.0, places=9)


class TestFamilyLookup(unittest.TestCase):
    def test_lookup_by_member_alias_and_name(self):
        self.assertEqual(family_by_name("sulfide").name, "sulfide")
        self.assertEqual(family_by_name("DIC").name, "carbonate")
        self.assertEqual(family_by_name("H2S").name, "sulfide")
        self.assertEqual(family_for("HCO3-").name, "carbonate")

    def test_unknown_family_returns_none(self):
        self.assertIsNone(family_by_name("unobtainium"))

    def test_near_pka_detection(self):
        self.assertTrue(near_pKa("sulfide", 7.0))
        self.assertFalse(near_pKa("sulfide", 10.0))


class TestReactionIntegration(unittest.TestCase):
    """A measured total becomes the activity of the written species."""

    @staticmethod
    def _activity_of(backend_name, conditions):
        from microbial_thermo.reaction import _activity

        reaction = mt.Reaction.from_couples(
            donor=("H2(g)", "H+"), acceptor=("HS-", "SO4-2"), conditions=conditions
        )
        species = next(s for s in reaction.coefficients if s.backend == backend_name)
        return _activity(species, conditions, reaction.backend)

    def _conditions(self, ph):
        return mt.Conditions(
            temperature_c=25.0,
            pH=ph,
            activity_model="ideal",
            total_concentrations={"sulfide": 1e-6},
            partial_pressures={"H2(g)": 1e-5},
            concentrations={"SO4-2": 2.8e-2},
        )

    def test_total_is_split_by_ph(self):
        low = self._activity_of("HS-", self._conditions(6.0))
        high = self._activity_of("HS-", self._conditions(8.0))
        self.assertLess(low, high)
        self.assertAlmostEqual(low, 1e-6 * fraction_of("HS-", 6.0), places=12)
        self.assertAlmostEqual(high, 1e-6 * fraction_of("HS-", 8.0), places=12)

    def test_total_never_exceeds_the_measured_amount(self):
        for ph in (4.0, 7.0, 10.0):
            with self.subTest(pH=ph):
                self.assertLessEqual(self._activity_of("HS-", self._conditions(ph)), 1e-6)

    def test_explicit_concentration_takes_precedence(self):
        conditions = mt.Conditions(
            temperature_c=25.0,
            pH=8.0,
            activity_model="ideal",
            total_concentrations={"sulfide": 1e-6},
            concentrations={"HS-": 5e-9},
        )
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            self.assertAlmostEqual(self._activity_of("HS-", conditions), 5e-9, places=12)

    def test_warns_when_naming_one_form_near_a_pka(self):
        conditions = mt.Conditions(
            temperature_c=25.0,
            pH=7.0,
            activity_model="ideal",
            concentrations={"HS-": 1e-6},
        )
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            self._activity_of("HS-", conditions)
        messages = [str(w.message) for w in caught if issubclass(w.category, UserWarning)]
        self.assertTrue(any("pKa" in m for m in messages), messages)

    def test_no_warning_far_from_any_pka(self):
        conditions = mt.Conditions(
            temperature_c=25.0,
            pH=11.0,
            activity_model="ideal",
            concentrations={"HS-": 1e-6},
        )
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            self._activity_of("HS-", conditions)
        messages = [str(w.message) for w in caught if "pKa" in str(w.message)]
        self.assertEqual(messages, [])

    def test_free_energy_responds_to_speciation(self):
        def energy(ph):
            return mt.Reaction.from_couples(
                donor=("H2(g)", "H+"),
                acceptor=("HS-", "SO4-2"),
                conditions=self._conditions(ph),
            ).delta_G.magnitude

        self.assertNotAlmostEqual(energy(6.0), energy(8.0), places=1)

    def test_cross_check_still_holds_with_speciation(self):
        mt.Reaction.from_couples(
            donor=("H2(g)", "H+"),
            acceptor=("HS-", "SO4-2"),
            conditions=self._conditions(7.0),
        ).verify_consistency()


if __name__ == "__main__":
    unittest.main()

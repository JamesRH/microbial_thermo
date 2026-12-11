"""Ammonium oxidised by sulfur acceptors: sulfate, elemental sulfur, DMSO.

The class project in notebook 14. The checks here are of three kinds:

* names: every alias a student might type lands on the intended species;
* DMSO: its value is *derived* from Wood's (1981) DMSO/DMS potential, so the
  potential test is circular by construction and only guards the derivation
  (as the NH3OH+ and N2H4 pKa tests in test_speciation.py do);
* energies at the project's default conditions, pinned to what the library
  computes, and compared with James's quick estimates where those were made
  on the same basis. Where they were not, the test says which term differs.
"""

import math
import unittest
import warnings

import microbial_thermo as mt
from microbial_thermo.backends.pygcc_backend import PygccBackend

#: The project's default conditions (notebook 14, "The reverse coupling").
DEFAULTS = dict(
    temperature_c=10.0,
    pH=7.5,
    total_concentrations={"sulfate": 10e-3, "ammonia": 1e-3, "sulfide": 1e-4, "nitrite": 1e-6},
    concentrations={
        "NO3-": 1e-6,
        "N2O(aq)": 1e-8,
        "dimethyl sulfide": 1e-9,
        "DMSO(aq)": 1e-9,
        "S8(aq)": 1.1e-8,
    },
    partial_pressures={"N2(g)": 0.78, "CO2(g)": 1e-3, "COS(g)": 0.5e-9},
)

STANDARD_PRIME = mt.Conditions(temperature_c=25.0, pH=7.0)


def per_two_electrons(name, conditions):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        reaction = mt.metabolism(name).build(conditions)
    return reaction, 2.0 * float(reaction.n_electrons) ** -1


def in_situ(name, **changes):
    kwargs = {**DEFAULTS, **changes}
    reaction, scale = per_two_electrons(name, mt.Conditions(**kwargs))
    return scale * reaction.delta_G.magnitude


def standard_prime(name):
    reaction, scale = per_two_electrons(name, STANDARD_PRIME)
    return scale * reaction.delta_G_standard_prime.magnitude


class TestNames(unittest.TestCase):
    def test_dmso_aliases(self):
        for name in (
            "DMSO",
            "dimethyl sulfoxide",
            "dimethyl sulphoxide",
            "(CH3)2SO",
            "C2H6OS",
            "DMSO(aq)",
        ):
            self.assertEqual(mt.resolve(name).backend, "DMSO(aq)", name)

    def test_dms_aliases(self):
        for name in ("DMS", "dimethyl sulfide", "(CH3)2S", "C2H6S"):
            self.assertEqual(mt.resolve(name).backend, "dimethyl sulfide", name)

    def test_elemental_sulfur_aliases(self):
        for name in ("S8", "S8(s)", "elemental sulfur", "alpha-S8", "rhombic sulfur", "S0", "S"):
            self.assertEqual(mt.resolve(name).backend, "Sulfur(s)", name)

    def test_sulfur_declares_its_contested_names(self):
        self.assertTrue(mt.resolve("S8").canonical)

    def test_per_atom_sulfur_states(self):
        from microbial_thermo.oxidation import per_atom_states

        self.assertEqual(per_atom_states(mt.resolve("DMSO").smiles, "S"), [0])
        self.assertEqual(per_atom_states(mt.resolve("DMS").smiles, "S"), [-2])
        self.assertEqual(per_atom_states(mt.resolve("DMSO").smiles, "C"), [-2, -2])


class TestDmso(unittest.TestCase):
    def test_couple_balances_without_a_hint(self):
        """The SMILES fix sulfur's state; no key_element is needed."""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            half = mt.half_reaction("DMS", "DMSO", STANDARD_PRIME)
        self.assertEqual(half.n_electrons, 2)
        self.assertEqual(half.format(), "DMSO(aq) + 2 H+ + 2 e- -> dimethyl sulfide + H2O")

    def test_wood_potential_is_reproduced(self):
        """Circular by construction: guards the derivation, not the data."""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            half = mt.half_reaction("DMS", "DMSO", STANDARD_PRIME)
        self.assertAlmostEqual(half.E_standard_prime.to("V").magnitude, 0.160, places=4)

    def test_derivation_arithmetic(self):
        backend = mt.get_backend()
        faraday, gas, kelvin = 96485.33212, 8.314462618, 298.15
        e_standard = 0.160 + 7 * gas * kelvin * math.log(10) / faraday
        expected = (
            backend.delta_Gf("dimethyl sulfide", 25.0).to("kJ/mol").magnitude
            + backend.delta_Gf("H2O", 25.0).to("kJ/mol").magnitude
            + 2 * faraday * e_standard / 1000.0
        )
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            stored = backend.delta_Gf("DMSO(aq)", 25.0).to("kJ/mol").magnitude
        self.assertAlmostEqual(stored, expected, delta=0.002)

    def test_unverified_and_warns(self):
        # A fresh backend: the shared one caches values, and warns only on
        # the first evaluation of each.
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            PygccBackend().delta_Gf("DMSO(aq)", 25.0)
        self.assertTrue(any("not been traced" in str(w.message) for w in caught))
        self.assertIn("DMSO(aq)", mt.supplemental.unverified_names())

    def test_off_temperature_follows_its_anchor_and_says_so(self):
        """At 10 C DMSO moves with DMS + H2O: the couple's E0 is held."""
        backend = mt.get_backend()

        def g(name, t):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                return backend.delta_Gf(name, t).to("kJ/mol").magnitude

        shift = g("DMSO(aq)", 10.0) - g("DMSO(aq)", 25.0)
        anchor = (g("dimethyl sulfide", 10.0) - g("dimethyl sulfide", 25.0)) + (
            g("H2O", 10.0) - g("H2O", 25.0)
        )
        self.assertAlmostEqual(shift, anchor, places=6)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            PygccBackend().delta_Gf("DMSO(aq)", 10.0)
        self.assertTrue(any("tabulated at 25 C only" in str(w.message) for w in caught))
        self.assertEqual(mt.supplemental.off_temperature(["DMSO(aq)", "NH4+"], 10.0), ["DMSO(aq)"])
        self.assertEqual(mt.supplemental.off_temperature(["DMSO(aq)"], 25.0), [])

    def test_unanchored_entries_are_still_refused(self):
        """Hydroxylamine keeps the old rule: no anchor, no extrapolation."""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            with self.assertRaises(mt.OutOfRangeError):
                mt.get_backend().delta_Gf("NH2OH(aq)", 10.0)

    def test_free_text_equation(self):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            reaction = mt.Reaction.from_equation(
                "NH4+ + DMSO -> N2(g) + DMS", conditions=STANDARD_PRIME
            )
        per_2 = 2 * reaction.delta_G_standard_prime.magnitude / float(reaction.n_electrons)
        self.assertAlmostEqual(per_2, standard_prime("ammonium_oxidation_dmso"), places=6)


class TestExpectedValues(unittest.TestCase):
    """Per 2 e-, kJ/mol, at the defaults unless named standard prime."""

    #: Pinned library values at the project defaults (10 C, pH 7.5, ...).
    PINNED_IN_SITU = {
        "sulfammox": -3.3,
        "sulfammox_to_sulfur": +0.4,
        "ammonium_oxidation_sulfur": -14.4,
        "ammonium_oxidation_dmso": -74.4,
        "ammonium_to_nitrous_oxide_sulfate": +64.0,
        "ammonium_to_nitrous_oxide_sulfur": +52.9,
        "ammonium_to_nitrite_sulfate": +101.1,
        "ammonium_to_nitrite_sulfur": +90.0,
        "ammonium_to_nitrate_sulfate": +105.3,
        "ammonium_to_nitrate_sulfur": +94.2,
        "ammonium_oxidation_sulfur_to_cos": -5.6,
        "sulfammox_to_cos": -1.1,
        "ammonium_oxidation_dissolved_sulfur": -14.4,
    }

    def test_cos_variant_is_near_the_estimate(self):
        # Estimated at -7 to -8 per 2 e-; within the 3 kJ allowed.
        self.assertAlmostEqual(in_situ("ammonium_oxidation_sulfur_to_cos"), -7.5, delta=3.0)

    def test_pinned_in_situ(self):
        for name, value in self.PINNED_IN_SITU.items():
            self.assertAlmostEqual(in_situ(name), value, delta=0.15, msg=name)

    def test_estimates_that_were_made_at_standard_prime(self):
        """James's sulfammox (-10) and DMSO (-85) match DG0' within 3 kJ."""
        self.assertAlmostEqual(standard_prime("sulfammox"), -10.0, delta=3.0)
        self.assertAlmostEqual(standard_prime("ammonium_oxidation_dmso"), -85.0, delta=3.0)

    def test_past_n2_lies_in_the_estimated_range(self):
        for name in self.PINNED_IN_SITU:
            if name.startswith("ammonium_to_"):
                self.assertTrue(50.0 <= in_situ(name) <= 110.0, name)

    def test_millimolar_ammonium_is_the_main_difference(self):
        """1 mM NH4+ costs (2/3) RT ln 1000 per 2 e- in every N2-forming case.

        That is the 10.8 kJ separating the in-situ values from the estimates.
        """
        rt = 8.314462618e-3 * 283.15
        for name in ("sulfammox", "ammonium_oxidation_sulfur", "ammonium_oxidation_dmso"):
            unit = in_situ(
                name, total_concentrations={**DEFAULTS["total_concentrations"], "ammonia": 1.0}
            )
            self.assertAlmostEqual(in_situ(name) - unit, (2 / 3) * rt * math.log(1000), delta=0.1)

    def test_solid_sulfur_clears_one_ion_per_ammonium_only_just(self):
        """One ion (-20 kJ) per NH4+ is -13.3 kJ per 2 e-, since NH4+ -> N2 is 3 e-."""
        one_ion_per_2e = -20.0 * 2.0 / 3.0
        self.assertLess(in_situ("ammonium_oxidation_sulfur"), one_ion_per_2e)
        self.assertGreater(in_situ("sulfammox"), one_ion_per_2e)


R_KJ = 8.314462618e-3


class TestDissolvedSulfurAndCos(unittest.TestCase):
    """S8(aq) from Kamyshny (2009); COS from NIST-JANAF and Henry's law."""

    def setUp(self):
        self.backend = PygccBackend()  # fresh: warnings fire once per backend

    def gibbs(self, name, t):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return self.backend.delta_Gf(name, t).magnitude

    def test_sulfur_solubility_follows_van_t_hoff(self):
        for t, expected_nm in ((25.0, 30.1), (10.0, 10.9), (4.0, 7.1)):
            dissolution = self.gibbs("S8(aq)", t) - 8 * self.gibbs("Sulfur(s)", t)
            saturation = math.exp(-dissolution / (R_KJ * (t + 273.15)))
            self.assertAlmostEqual(saturation * 1e9, expected_nm, delta=0.1, msg=t)

    def test_dissolved_sulfur_at_saturation_equals_the_solid(self):
        dissolution = self.gibbs("S8(aq)", 10.0) - 8 * self.gibbs("Sulfur(s)", 10.0)
        saturation = math.exp(-dissolution / (R_KJ * 283.15))
        at_saturation = mt.Conditions(**DEFAULTS).replace(
            concentrations={**DEFAULTS["concentrations"], "S8(aq)": saturation}
        )
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            dissolved = mt.metabolism("ammonium_oxidation_dissolved_sulfur").build(at_saturation)
            solid = mt.metabolism("ammonium_oxidation_sulfur").build(at_saturation)
        self.assertAlmostEqual(
            dissolved.delta_G.magnitude / float(dissolved.n_electrons),
            solid.delta_G.magnitude / float(solid.n_electrons),
            places=6,
        )

    def test_cos_henry_constant_and_its_temperature_dependence(self):
        for t in (25.0, 10.0):
            kelvin = t + 273.15
            ratio = math.exp(
                -(self.gibbs("COS(aq)", t) - self.gibbs("COS(g)", t)) / (R_KJ * kelvin)
            )
            expected = 0.020 * math.exp(3500.0 * (1.0 / kelvin - 1.0 / 298.15))
            self.assertAlmostEqual(ratio / expected, 1.0, delta=1e-3, msg=t)

    def test_cos_hydrolysis_at_25_c(self):
        hydrolysis = (
            self.gibbs("CO2(aq)", 25.0)
            + self.gibbs("H2S(aq)", 25.0)
            - self.gibbs("COS(aq)", 25.0)
            - self.gibbs("H2O", 25.0)
        )
        self.assertAlmostEqual(hydrolysis, -20.81, delta=0.01)

    def test_cos_route_differs_from_sulfide_route_by_hydrolysis(self):
        from microbial_thermo.reaction import gibbs

        conditions = mt.Conditions(**DEFAULTS)
        registry = mt.default_registry()
        hydrolysis = {
            registry.resolve("COS(g)"): -1,
            registry.resolve("H2O"): -1,
            registry.resolve("CO2(g)"): 1,
            registry.resolve("HS-"): 1,
            registry.resolve("H+"): 1,
        }
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            hydrolysis_g = gibbs(hydrolysis, conditions, mt.get_backend()).magnitude
        self.assertAlmostEqual(
            in_situ("ammonium_oxidation_sulfur"),
            in_situ("ammonium_oxidation_sulfur_to_cos") + hydrolysis_g,
            places=6,
        )

    def test_off_temperature_warning_names_van_t_hoff(self):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            self.backend.delta_Gf("COS(g)", 10.0)
        text = " ".join(str(w.message) for w in caught)
        self.assertIn("van 't Hoff", text)
        self.assertIn("COS(aq)", text)

    def test_names_and_states(self):
        self.assertEqual(mt.resolve("carbonyl sulfide").backend, "COS(aq)")
        self.assertEqual(mt.resolve("CO").backend, "CO(aq)")
        self.assertEqual(mt.resolve("dissolved sulfur").backend, "S8(aq)")
        self.assertEqual(mt.resolve("S8").backend, "Sulfur(s)")
        states = mt.species_table()["oxidation states"]
        self.assertEqual(states["COS(aq)"], "C +4; S -2")
        self.assertEqual(states["S4--"], "S -1(x2), 0(x2)")


if __name__ == "__main__":
    unittest.main()

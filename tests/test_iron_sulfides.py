"""Iron sulfides from Thermoddem, marcasite, and the sink and pyrite reactions."""

import math
import unittest
import warnings

import microbial_thermo as mt
from microbial_thermo.backends.gwb import mineral_gibbs_cal
from microbial_thermo.backends.thermoddem import (
    analytic_log_k,
    basis_name,
    default_thermoddem_path,
    load_thermoddem_minerals,
    read_phase,
)
from microbial_thermo.reaction import gibbs

R_KJ = 8.314462618e-3

#: The notebook 14 defaults with Fe2+ at 10 uM and H2 at 1e-6 bar.
IRON = mt.Conditions(
    temperature_c=10.0,
    pH=7.5,
    total_concentrations={"sulfate": 10e-3, "ammonia": 1e-3, "sulfide": 1e-4, "nitrite": 1e-6},
    concentrations={"NO3-": 1e-6, "Fe++": 1e-5},
    partial_pressures={"N2(g)": 0.78, "CO2(g)": 1e-3, "H2(g)": 1e-6},
)


def quiet(function, *args, **kwargs):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return function(*args, **kwargs)


def per_2e(name, conditions=IRON, standard=False):
    reaction = quiet(mt.metabolism(name).build, conditions)
    value = reaction.delta_G_standard_prime if standard else reaction.delta_G
    return 2.0 * value.magnitude / float(reaction.n_electrons)


class TestThermoddemReader(unittest.TestCase):
    def setUp(self):
        with open(default_thermoddem_path(), errors="ignore") as handle:
            self.lines = handle.read().splitlines()

    def test_analytic_function_reproduces_the_tabulated_log_k(self):
        for name, log_k in (("Mackinawite", -3.540), ("FeS(am)", -2.990), ("Greigite", -21.889)):
            phase = read_phase(self.lines, name)
            self.assertEqual(phase["log_k"], log_k)
            self.assertAlmostEqual(float(analytic_log_k(phase["analytic"], 25.0)), log_k, places=3)

    def test_basis_names(self):
        self.assertEqual(basis_name("Fe+2"), "Fe++")
        self.assertEqual(basis_name("S2O3-2"), "S2O3--")
        self.assertEqual(basis_name("HS-"), "HS-")
        self.assertEqual(basis_name("H2O"), "H2O")

    def test_pyrite_by_this_route_matches_the_hkf_pyrite(self):
        """The size of the error the route carries: basis-species mismatch."""
        backend = mt.get_backend()
        entry = load_thermoddem_minerals(phases={"Pyrite": "check"})["check"]
        pressure = backend._pressure_for(25.0, None)
        via_log_k = quiet(
            mineral_gibbs_cal,
            entry,
            25.0,
            lambda s: backend._compute_gibbs_cal(s, 25.0, pressure),
        )
        hkf = quiet(backend.delta_Gf, "Pyrite", 25.0).magnitude
        self.assertAlmostEqual(via_log_k * 4.184 / 1000.0, hkf, delta=1.0)

    def test_registered_and_sourced(self):
        backend = mt.get_backend()
        for name in ("Mackinawite", "FeS(am)", "Greigite"):
            self.assertEqual(backend.resolve(name).source, "Thermoddem V1.10 (log K route)")
        self.assertEqual(mt.resolve("mackinawite").backend, "Mackinawite")
        self.assertEqual(mt.resolve("FeS").backend, "Troilite")
        self.assertEqual(mt.resolve("Fe3S4").backend, "Greigite")


class TestMarcasite(unittest.TestCase):
    def test_janaf_difference_from_pyrite(self):
        backend = mt.get_backend()
        for t, expected in ((25.0, 3.901), (10.0, 3.901 * 283.15 / 298.15 + 4.184 * 15 / 298.15)):
            difference = (
                quiet(backend.delta_Gf, "Marcasite", t).magnitude
                - quiet(backend.delta_Gf, "Pyrite", t).magnitude
            )
            self.assertAlmostEqual(difference, expected, places=3)

    def test_oxidation_states_shown(self):
        states = mt.species_table()["oxidation states"]
        self.assertEqual(states["Marcasite"], "S -1(x2); Fe +2")
        self.assertEqual(states["Greigite"], "S -2(x4); Fe +2, +3(x2)")


class TestSinks(unittest.TestCase):
    def test_fes_sink_gains_exactly_the_precipitation_energy(self):
        registry = mt.default_registry()
        dissolution = {
            registry.resolve("Mackinawite"): -1,
            registry.resolve("H+"): -1,
            registry.resolve("Fe++"): 1,
            registry.resolve("HS-"): 1,
        }
        fes_dissolution = quiet(gibbs, dissolution, IRON, mt.get_backend()).magnitude
        gain = per_2e("ammonium_oxidation_sulfur_fes_sink") - per_2e("ammonium_oxidation_sulfur")
        self.assertAlmostEqual(gain, -fes_dissolution, places=6)
        # The defaults are supersaturated with mackinawite.
        self.assertAlmostEqual(fes_dissolution / (R_KJ * 283.15 * math.log(10)), 1.76, delta=0.01)

    def test_pinned_in_situ(self):
        pinned = {
            "ammonium_oxidation_sulfur_fes_sink": -24.0,
            "ammonium_oxidation_sulfur_pyrite_sink": -85.1,
            "sulfammox_fes_sink": -5.7,
            "sulfammox_pyrite_sink": -11.8,
            "ammonium_oxidation_pyrite": +46.8,
            "pyrite_formation_h2s": -41.0,
            "pyrite_reductive_dissolution_h2": +50.5,
            "pyrite_oxidation_nitrate_to_n2": -158.2,
            "pyrite_oxidation_nitrate_to_ammonium": -93.0,
        }
        for name, value in pinned.items():
            self.assertAlmostEqual(per_2e(name), value, delta=0.15, msg=name)

    def test_pyrite_oxidation_takes_fifteen_electrons(self):
        entry = mt.metabolism("pyrite_oxidation_nitrate_to_n2")
        reaction = quiet(entry.build, IRON)
        self.assertAlmostEqual(float(reaction.n_electrons) / entry.turnovers(reaction), 15.0)


class TestThielChecks(unittest.TestCase):
    """Thiel et al. (2019): -41 kJ; the library is short of it, as documented."""

    def test_fes_plus_h2s(self):
        standard = mt.Conditions()
        self.assertAlmostEqual(
            per_2e("pyrite_formation_h2s", standard, standard=True), -32.6, delta=0.15
        )


if __name__ == "__main__":
    unittest.main()

"""The species-and-terms table, and the per-atom states declared for minerals."""

import unittest
import warnings

import microbial_thermo as mt
from microbial_thermo.species import default_registry

_CONVENTIONAL = {"H": 1, "O": -2}


class TestDeclaredStates(unittest.TestCase):
    def test_declared_states_conserve_charge(self):
        """Declared states plus conventional H and O must sum to the charge."""
        for species in default_registry().all_species():
            if not species.oxidation_states:
                continue
            with self.subTest(species=species.backend):
                declared = dict(species.oxidation_states)
                total = sum(sum(states) for states in declared.values())
                for element, count in species.parsed.elements.items():
                    if element in declared:
                        self.assertEqual(len(declared[element]), count, element)
                    else:
                        total += _CONVENTIONAL[element] * count
                self.assertEqual(total, species.charge)


class TestSpeciesTable(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            cls.table = mt.species_table()

    def test_one_row_per_registered_species(self):
        self.assertEqual(len(self.table), len(default_registry()))
        self.assertTrue((self.table["source"] != "").all())

    def test_mixed_valence_is_shown_per_atom(self):
        states = self.table["oxidation states"]
        self.assertEqual(states["Pyrite"], "S -1(x2); Fe +2")
        self.assertEqual(states["S2O3--"], "S -1, +5")
        self.assertEqual(states["Magnetite"], "Fe +2, +3(x2)")
        self.assertEqual(states["DMSO(aq)"], "C -2(x2); S 0")
        self.assertEqual(states["Acetate"], "C -3, +3")
        self.assertEqual(states["Calcite"], "C +4; Ca +2")

    def test_flags(self):
        self.assertFalse(self.table.loc["DMSO(aq)", "verified"])
        self.assertIn("held to dimethyl sulfide", self.table.loc["DMSO(aq)", "temperatures"])
        self.assertEqual(self.table.loc["Manganite", "temperatures"], "25 °C only")
        # In both speq23 and GWB; the HKF entry wins, so it is not isothermal.
        self.assertEqual(self.table.loc["HS2O3-", "temperatures"], "0.01–100 °C")
        self.assertTrue(self.table.loc["Pyrite", "verified"])


if __name__ == "__main__":
    unittest.main()

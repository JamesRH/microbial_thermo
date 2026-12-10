"""Static files and standalone pages for the cycle elements (README #35).

Only the file plumbing is tested here: every figure is an existing call with
its own tests. Sulfur is used because its grid is the cheapest of the five.
"""

import tempfile
import unittest
import warnings
from pathlib import Path

from microbial_thermo.figures.element_pages import (
    CYCLE_ELEMENTS,
    write_element_figures,
)


class TestSettings(unittest.TestCase):
    def test_the_five_cycle_elements(self):
        self.assertEqual(list(CYCLE_ELEMENTS), ["C", "N", "S", "Fe", "Mn"])

    def test_the_nitrogen_page_leaves_out_the_25_c_only_forms(self):
        """Hydroxylamine (and NH3OH+, N2H4, N2H5+) have no temperature data,
        so a page with a temperature slider cannot carry them."""
        species = CYCLE_ELEMENTS["N"].page_species
        for name in species:
            self.assertNotIn("OH", name.replace("HNO2", ""))
            self.assertNotIn("N2H", name)


class TestFiles(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.directory = tempfile.TemporaryDirectory()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            cls.written = write_element_figures("S", cls.directory.name, formats=("svg", "png"))

    @classmethod
    def tearDownClass(cls):
        cls.directory.cleanup()

    def test_every_promised_file_exists_and_is_not_empty(self):
        names = sorted(path.name for path in self.written)
        expected = sorted(
            [
                f"sulfur_{kind}.{suffix}"
                for kind in ("latimer", "frost", "pourbaix", "bjerrum", "cycle")
                for suffix in ("svg", "png")
            ]
            + ["sulfur_interactive.html"]
        )
        self.assertEqual(names, expected)
        for path in self.written:
            self.assertGreater(Path(path).stat().st_size, 1000, path)

    def test_the_page_is_standalone_and_has_its_sliders(self):
        page = Path(self.directory.name, "sulfur_interactive.html").read_text()
        self.assertIn("plotly", page.lower())
        self.assertIn("input.type = 'range'", page)
        self.assertIn("Sulfur: Latimer, Frost and Eh–pH diagrams", page)


if __name__ == "__main__":
    unittest.main()

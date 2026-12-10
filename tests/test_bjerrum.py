"""Bjerrum plots (README #36).

The figure is read back from what it drew: the pKa values in the panel
titles, the dotted lines, and the crossings of the curves, against the
speciation layer and against the Eh–pH diagram's vertical boundaries.
"""

import re
import unittest

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from microbial_thermo.exceptions import MicrobialThermoError
from microbial_thermo.figures import bjerrum_curves, bjerrum_families, plot_bjerrum, pourbaix_field
from microbial_thermo.speciation import family_by_name, pKa_ladder


class TestFamilies(unittest.TestCase):
    def test_the_families_are_those_on_the_eh_ph_diagram(self):
        names = {
            element: [family.name for family in bjerrum_families(element)]
            for element in ("C", "N", "S", "As", "Se", "Cr")
        }
        self.assertEqual(names["C"], ["carbonate", "acetate", "formate"])
        self.assertEqual(names["N"], ["ammonia", "nitrite"])
        self.assertEqual(names["S"], ["sulfide", "sulfite", "thiosulfate", "sulfate"])
        self.assertEqual(names["As"], ["arsenate", "arsenite"])
        self.assertEqual(names["Se"], ["selenate", "selenite"])
        self.assertEqual(names["Cr"], ["chromate"])

    def test_iron_manganese_and_uranium_have_none_and_say_so(self):
        for element in ("Fe", "Mn", "U"):
            self.assertEqual(bjerrum_families(element), [])
            with self.assertRaisesRegex(MicrobialThermoError, "no acid–base family"):
                plot_bjerrum(element)


class TestCurves(unittest.TestCase):
    def test_fractions_sum_to_one_and_neighbours_cross_at_each_pKa(self):
        family = family_by_name("sulfite")
        ph, columns, ladder = bjerrum_curves(family)
        total = sum(columns.values())
        np.testing.assert_allclose(total, 1.0, atol=1e-12)
        names = list(columns)
        for (acid, base), value in zip(zip(names, names[1:], strict=False), ladder, strict=True):
            # The difference changes sign exactly once, at the pKa.
            difference = columns[acid] - columns[base]
            crossing = np.interp(0.0, -difference, ph)
            self.assertAlmostEqual(crossing, value, delta=0.03)

    def test_temperature_moves_the_ammonium_pKa_down(self):
        family = family_by_name("ammonia")
        cold = bjerrum_curves(family, temperature_c=5.0)[2][0]
        warm = bjerrum_curves(family, temperature_c=60.0)[2][0]
        self.assertGreater(cold, warm + 1.0)


class TestFigure(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.figure, cls.axes = plot_bjerrum("S")

    @classmethod
    def tearDownClass(cls):
        plt.close(cls.figure)

    def test_titles_carry_the_pKa_ladder(self):
        for ax, name in zip(
            self.axes, ["sulfide", "sulfite", "thiosulfate", "sulfate"], strict=True
        ):
            title = ax.get_title(loc="left")
            self.assertTrue(title.startswith(name), title)
            shown = [float(v) for v in re.findall(r"\d+\.\d\d", title)]
            expected = [round(v, 2) for v in pKa_ladder(family_by_name(name))]
            self.assertEqual(shown, expected)

    def test_one_dotted_line_per_pKa_at_that_pH(self):
        for ax in self.axes:
            shown = [float(v) for v in re.findall(r"\d+\.\d\d", ax.get_title(loc="left"))]
            lines = [line.get_xdata()[0] for line in ax.get_lines() if line.get_linestyle() == ":"]
            np.testing.assert_allclose(lines, shown, atol=0.005)


class TestUnverified(unittest.TestCase):
    def test_hydroxylamine_and_hydrazine_carry_the_warning(self):
        figure, _ = plot_bjerrum("N", families=["ammonia", "hydroxylamine", "hydrazine"])
        notes = [t.get_text() for t in figure.texts if "unverified" in t.get_text()]
        plt.close(figure)
        self.assertEqual(len(notes), 1)
        for name in ("NH2OH(aq)", "NH3OH+", "N2H4(aq)"):
            self.assertIn(name, notes[0])

    def test_sulfur_has_no_warning(self):
        figure, _ = plot_bjerrum("S")
        notes = [t.get_text() for t in figure.texts if "unverified" in t.get_text()]
        plt.close(figure)
        self.assertEqual(notes, [])


class TestAgainstEhPh(unittest.TestCase):
    def test_the_ammonium_ammonia_crossing_is_the_eh_ph_boundary(self):
        """The NH4+/NH3 line on nitrogen's Eh–pH diagram is vertical at the
        pKa; read it off the bottom row of the field."""
        field = pourbaix_field("N", activity=1e-5, points=281)
        bottom = [field.species[i] for i in field.winner[0]]
        switch = next(i for i, name in enumerate(bottom) if name == "NH3(aq)")
        boundary = 0.5 * (field.ph[switch - 1] + field.ph[switch])
        step = field.ph[1] - field.ph[0]
        pKa = bjerrum_curves(family_by_name("ammonia"))[2][0]
        self.assertAlmostEqual(boundary, pKa, delta=step)


if __name__ == "__main__":
    unittest.main()

"""Per-ion energy floors (README Future work #29).

The -20 kJ/mol energy quantum is the cost of pumping one ion (Schink 1997),
so an organism's floor is one ion per turnover of its own substrate, not
-20 per electron pair. These tests pin the turnover bookkeeping, the floors
it produces, and the figures that draw them.

The propionate-window numbers were computed independently, by root-finding
on freshly built reactions (scipy ``brentq`` on log pH2), not by the
interpolation under test:

* at the per-2 e- crossing, 2.216e-5 bar, dG = -5.568 kJ/mol per 2 e-: the
  methanogen gets 1.114 ions per CH4, the propionate oxidiser 0.835 per
  propionate;
* both get 0.954 ions at 1.608e-5 bar;
* the methanogen clears one ion above 1.762e-5 bar, the propionate oxidiser
  below 1.422e-5, so no pressure pays both.
"""

import re
import unittest
import warnings

import matplotlib
import numpy as np

matplotlib.use("Agg")

import microbial_thermo as mt
from microbial_thermo.exceptions import MicrobialThermoError
from microbial_thermo.figures.floors import (
    Floor,
    draw_floors,
    draw_floors_plotly,
    floor_for,
    floor_for_metabolism,
    ions_per_turnover,
)
from microbial_thermo.figures.syntrophy import syntrophy_window
from microbial_thermo.library import (
    default_library,
    energy_table,
    ion_floor,
    metabolism,
    reaction,
    turnovers,
)


def quiet(function, *args, **kwargs):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return function(*args, **kwargs)


def sediment(p_h2: float = 1e-5) -> mt.Conditions:
    """Notebook 02's propionate sediment."""
    return mt.Conditions(
        temperature_c=25.0,
        pH=7.0,
        activity_model="ideal",
        partial_pressures={"H2(g)": p_h2},
        concentrations={
            "Propanoate(aq)": 1e-4,
            "Acetate": 1e-4,
            "HCO3-": 2e-3,
            "CO2(aq)": 1e-3,
            "Methane(aq)": 1e-4,
        },
    )


class TestTurnoverSpecies(unittest.TestCase):
    """Every curated entry names a turnover species its reaction moves."""

    def test_every_metabolism_names_one_it_moves(self):
        for entry in default_library():
            with self.subTest(entry.name):
                self.assertTrue(entry.turnover, "no turnover species")
                built = quiet(entry.build)
                self.assertGreater(entry.turnovers(built), 0.0)

    def test_every_methanogen_turns_over_methane(self):
        for entry in default_library().in_group("methanogenesis"):
            with self.subTest(entry.name):
                self.assertEqual(entry.turnover, "methane")

    def test_a_species_not_in_the_reaction_is_refused(self):
        """A floor of zero would pass every reaction, so this must raise."""
        built = quiet(reaction, "hydrogenotrophic_methanogenesis")
        with self.assertRaises(MicrobialThermoError):
            turnovers(built, "NO3-")


class TestFloors(unittest.TestCase):
    """The worked numbers from notebook 13 and the README."""

    def test_methanogen_floor_is_minus_five_per_electron_pair(self):
        built = quiet(reaction, "hydrogenotrophic_methanogenesis")
        self.assertAlmostEqual(turnovers(built, "methane"), 0.25)
        self.assertAlmostEqual(ion_floor(built, "methane"), -5.0)

    def test_ethanol_oxidiser_floor_is_minus_ten_per_electron_pair(self):
        built = quiet(reaction, "syntrophic_ethanol_oxidation")
        self.assertAlmostEqual(metabolism("syntrophic_ethanol_oxidation").ion_floor(built), -10.0)

    def test_per_eight_electrons_the_methanogen_floor_is_one_whole_ion(self):
        built = quiet(reaction, "hydrogenotrophic_methanogenesis", n_electrons=8)
        self.assertAlmostEqual(ion_floor(built, "methane"), -20.0)

    def test_the_floor_scales_with_the_energy_per_ion(self):
        built = quiet(reaction, "hydrogenotrophic_methanogenesis")
        self.assertAlmostEqual(ion_floor(built, "methane", energy_per_ion=-10.0), -2.5)

    def test_energy_per_turnover_does_not_depend_on_normalisation(self):
        two = quiet(reaction, "syntrophic_propionate_oxidation", sediment())
        six = quiet(reaction, "syntrophic_propionate_oxidation", sediment(), n_electrons=6)
        self.assertAlmostEqual(
            ions_per_turnover(two, "Propanoate(aq)"),
            ions_per_turnover(six, "Propanoate(aq)"),
        )


class TestEnergyTable(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.table = quiet(energy_table).set_index("name")

    def test_ions_are_the_turnover_energy_over_one_ion(self):
        usable = self.table[self.table["problem"] == ""]
        np.testing.assert_allclose(
            usable["ions per turnover"], usable["dG per turnover (kJ/mol)"] / -20.0
        )

    def test_turnover_energy_is_the_reaction_energy_over_moles_moved(self):
        row = self.table.loc["hydrogenotrophic_methanogenesis"]
        self.assertAlmostEqual(row["dG per turnover (kJ/mol)"], 4.0 * row["dG (kJ/mol)"])

    def test_floor_per_electron(self):
        """Methanogen: -20 per 8 e-. Iron oxidiser: -20 per e-."""
        self.assertAlmostEqual(
            self.table.loc["hydrogenotrophic_methanogenesis", "floor per e- (kJ/mol)"], -2.5
        )
        self.assertAlmostEqual(
            self.table.loc["iron_oxidation_oxygen", "floor per e- (kJ/mol)"], -20.0
        )


class TestPropionateWindowPerIon(unittest.TestCase):
    """Notebook 02's claim, recomputed per ion."""

    @classmethod
    def setUpClass(cls):
        conditions = sediment()
        cls.producer = quiet(reaction, "syntrophic_propionate_oxidation", conditions)
        cls.consumer = quiet(reaction, "hydrogenotrophic_methanogenesis", conditions)
        cls.producer_moved = turnovers(cls.producer, "Propanoate(aq)")
        cls.consumer_moved = turnovers(cls.consumer, "methane")
        cls.window = quiet(syntrophy_window, cls.producer, cls.consumer, points=61)

    def test_turnovers_per_electron_pair(self):
        self.assertAlmostEqual(self.producer_moved, 1.0 / 3.0)
        self.assertAlmostEqual(self.consumer_moved, 0.25)

    def test_at_the_crossing_the_methanogen_clears_one_ion_and_the_oxidiser_does_not(self):
        """1.11 ions per CH4, 0.84 per propionate, at the exact crossing."""
        crossing = 2.216e-5
        producer = quiet(reaction, "syntrophic_propionate_oxidation", sediment(crossing))
        consumer = quiet(reaction, "hydrogenotrophic_methanogenesis", sediment(crossing))
        self.assertAlmostEqual(producer.delta_G.magnitude, consumer.delta_G.magnitude, delta=0.005)
        self.assertAlmostEqual(ions_per_turnover(consumer, "methane"), 1.114, delta=0.002)
        self.assertAlmostEqual(ions_per_turnover(producer, "Propanoate(aq)"), 0.835, delta=0.002)

    def test_the_even_split_is_under_one_ion_each(self):
        pressure, ions = self.window.even_ions(self.producer_moved, self.consumer_moved)
        self.assertAlmostEqual(np.log10(pressure), np.log10(1.608e-5), delta=0.003)
        self.assertAlmostEqual(ions, 0.954, delta=0.002)

    def test_no_pressure_pays_both_one_ion(self):
        consumer_above, producer_below = self.window.ion_thresholds(
            self.producer_moved, self.consumer_moved
        )
        self.assertAlmostEqual(consumer_above / 1e-5, 1.762, delta=0.003)
        self.assertAlmostEqual(producer_below / 1e-5, 1.422, delta=0.003)
        self.assertGreater(consumer_above, producer_below)

    def test_a_coarse_grid_gives_the_same_answer(self):
        """The curves are straight in log p, so interpolation is exact."""
        coarse = quiet(syntrophy_window, self.producer, self.consumer, points=13)
        fine = self.window.even_ions(self.producer_moved, self.consumer_moved)
        rough = coarse.even_ions(self.producer_moved, self.consumer_moved)
        self.assertAlmostEqual(rough[1], fine[1], places=6)

    def test_thresholds_at_the_edges_of_the_range(self):
        """A partner that clears everywhere, or nowhere, gets 0 or inf.

        Above 1e-3 bar the methanogen clears one ion at every pressure and
        the propionate oxidiser (endergonic above 2.1e-4) at none.
        """
        high = quiet(syntrophy_window, self.producer, self.consumer, low=1e-3, high=1.0, points=7)
        consumer_above, producer_below = high.ion_thresholds(
            self.producer_moved, self.consumer_moved
        )
        self.assertEqual(consumer_above, 0.0)
        self.assertEqual(producer_below, 0.0)
        pressure, ions = high.even_ions(self.producer_moved, self.consumer_moved)
        self.assertTrue(np.isnan(pressure) and np.isnan(ions))


def parse_floor_note(note):
    """(per-turnover, per-reaction) numbers out of a drawn floor label."""
    match = re.search(r"= (-?[\d.]+) kJ/mol .*\((-?[\d.]+) per", note)
    return float(match.group(1)), float(match.group(2))


class TestFloorDrawing(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.consumer = quiet(reaction, "hydrogenotrophic_methanogenesis", sediment())
        cls.producer = quiet(reaction, "syntrophic_propionate_oxidation", sediment())

    def test_the_label_states_what_the_line_is_drawn_at(self):
        floor = floor_for(self.consumer, "methane", "methanogen", name="CH4")
        per_turnover, per_reaction = parse_floor_note(floor.note)
        self.assertEqual(per_turnover, -20.0)
        self.assertEqual(per_reaction, floor.value)
        self.assertAlmostEqual(floor.value, -5.0)

    def test_the_curated_turnover_is_used(self):
        floor = floor_for_metabolism("syntrophic_propionate_oxidation", self.producer)
        self.assertAlmostEqual(floor.value, -20.0 / 3.0)

    def test_matplotlib_lines_sit_at_the_floors(self):
        import matplotlib.pyplot as plt

        floors = [Floor(-5.0, "red", "a"), Floor(-10.0, "blue", "b")]
        figure, ax = plt.subplots()
        try:
            draw_floors(ax, floors)
            heights = sorted(line.get_ydata()[0] for line in ax.get_lines())
            self.assertEqual(heights, [-10.0, -5.0])
            self.assertEqual([text.get_text() for text in ax.texts], ["a", "b"])
        finally:
            plt.close(figure)

    def test_plotly_lines_sit_at_the_floors(self):
        import plotly.graph_objects as go

        figure = go.Figure()
        draw_floors_plotly(figure, [Floor(-5.0, "red", "a")])
        self.assertEqual([shape.y0 for shape in figure.layout.shapes], [-5.0])

    def test_the_syntrophy_window_draws_floors_and_no_band_by_default(self):
        from microbial_thermo.figures import plot_syntrophy_window

        floors = [floor_for(self.consumer, "methane", "methanogen", name="CH4")]
        figure, _ = quiet(
            plot_syntrophy_window, self.producer, self.consumer, points=7, floors=floors
        )
        try:
            ax = figure.axes[0]
            notes = [text.get_text() for text in ax.texts]
            self.assertIn(floors[0].note, notes)
            # No horizontal band: the one patch is the window's vertical span.
            self.assertEqual(len(ax.patches), 1)
            self.assertNotIn("below the biological energy quantum", " ".join(notes))
        finally:
            matplotlib.pyplot.close("all")

    def test_the_explorer_draws_the_floor_only_when_asked(self):
        from microbial_thermo.figures import plot_energy_explorer
        from microbial_thermo.sweep import ph_axis

        axes = [ph_axis(6.0, 8.0, 3)]
        bare = quiet(plot_energy_explorer, self.consumer, axes=axes)
        self.assertEqual([shape.type for shape in bare.layout.shapes], ["line"])
        self.assertEqual(bare.layout.shapes[0].y0, 0.0)

        floored = quiet(
            plot_energy_explorer, self.consumer, axes=axes, turnover="methane", organism="m"
        )
        heights = sorted(shape.y0 for shape in floored.layout.shapes)
        self.assertEqual(heights, [-5.0, 0.0])
        per_e = quiet(
            plot_energy_explorer,
            self.consumer,
            axes=axes,
            turnover="methane",
            per_electron=True,
        )
        self.assertIn(-2.5, [shape.y0 for shape in per_e.layout.shapes])


class TestLadderTicks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.table = quiet(energy_table)
        from microbial_thermo.figures import plot_affinity_ladder

        cls.figure = quiet(plot_affinity_ladder, table=cls.table)
        cls.per_electron = quiet(plot_affinity_ladder, table=cls.table, n_electrons=1)

    @classmethod
    def tearDownClass(cls):
        matplotlib.pyplot.close("all")

    def _ticks_and_bars(self, figure):
        from matplotlib.collections import LineCollection

        ax = figure.axes[0]
        ticks = [c for c in ax.collections if isinstance(c, LineCollection)]
        positions = sorted(
            (float(np.mean(seg[:, 1])), float(seg[0, 0]))
            for collection in ticks
            for seg in collection.get_segments()
        )
        bars = [patch.get_width() for patch in ax.containers[0]]
        return positions, bars

    def test_one_tick_per_bar_at_its_own_floor(self):
        """Per 2 e- by default: bars and ticks are the table's per-pair columns."""
        usable = self.table[self.table["problem"] == ""].sort_values(
            "dG per e- (kJ/mol)", ascending=False
        )
        positions, bars = self._ticks_and_bars(self.figure)
        self.assertEqual(len(positions), len(usable))
        expected = usable["floor per 2 e- (kJ/mol)"].tolist()
        for (_bar, x), floor in zip(positions, expected, strict=True):
            self.assertAlmostEqual(x, floor)
        np.testing.assert_allclose(bars, usable["dG per 2 e- (kJ/mol)"])
        self.assertIn("per 2 e⁻", self.figure.axes[0].get_xlabel())

    def test_per_electron_on_request(self):
        """n_electrons=1 halves every bar and tick; the order is unchanged."""
        usable = self.table[self.table["problem"] == ""].sort_values(
            "dG per e- (kJ/mol)", ascending=False
        )
        positions, bars = self._ticks_and_bars(self.per_electron)
        expected = usable["floor per e- (kJ/mol)"].tolist()
        for (_bar, x), floor in zip(positions, expected, strict=True):
            self.assertAlmostEqual(x, floor)
        np.testing.assert_allclose(bars, usable["dG per e- (kJ/mol)"])
        self.assertIn("per electron", self.per_electron.axes[0].get_xlabel())

    def test_per_pair_columns_double_the_per_electron_ones(self):
        """A methanogen's one-ion floor is -5 per 2 e-, an iron oxidiser's -40."""
        table = self.table.set_index("name")
        self.assertAlmostEqual(
            table.loc["hydrogenotrophic_methanogenesis", "floor per 2 e- (kJ/mol)"], -5.0
        )
        self.assertAlmostEqual(table.loc["iron_oxidation_oxygen", "floor per 2 e- (kJ/mol)"], -40.0)
        usable = table[table["problem"] == ""]
        np.testing.assert_allclose(
            usable["dG per 2 e- (kJ/mol)"], 2.0 * usable["dG per e- (kJ/mol)"]
        )

    def test_the_old_band_is_gone_and_the_key_is_printed(self):
        from microbial_thermo.figures.ladder import FLOOR_KEY

        footnotes = " ".join(text.get_text() for text in self.figure.texts)
        self.assertIn(FLOOR_KEY.format(quantum=-20.0, basis="2 e⁻"), footnotes)
        bars = self.figure.axes[0].containers[0]
        self.assertEqual(len(self.figure.axes[0].patches), len(bars))


if __name__ == "__main__":
    unittest.main()

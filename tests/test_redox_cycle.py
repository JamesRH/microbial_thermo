"""Redox-cycle diagrams (README #37).

The figure is read back: every arrow's label is parsed and checked against
the couple's potential, which must equal the redox tower's for every step
that is a tower couple. Arrow geometry is checked for direction and side.
"""

import re
import unittest

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch

import microbial_thermo as mt
from microbial_thermo.figures.cycle import (
    CYCLES,
    assign_lanes,
    cycle_steps,
    lane_x,
    node_positions,
    plot_redox_cycle,
)
from microbial_thermo.tower import reference_couples

LABEL = re.compile(r"^([+-]\d+\.\d\d) V · (\d+) e⁻$")


class TestSteps(unittest.TestCase):
    def test_the_five_cycles(self):
        self.assertEqual(
            CYCLES,
            {"carbon": "C", "nitrogen": "N", "sulfur": "S", "iron": "Fe", "manganese": "Mn"},
        )

    def test_potentials_are_the_towers(self):
        """'As on the tower': each step that is a tower couple carries the
        tower's E0' at the same conditions, to the microvolt."""
        conditions = mt.Conditions(pH=6.0, temperature_c=25.0)
        tower = {
            (str(e.couple.reduced.backend), str(e.couple.oxidized.backend)): e.potential_v
            for e in reference_couples(conditions)
            if len(e.couple.reduced_side) == 1
        }
        matched = 0
        for cycle in CYCLES:
            for step in cycle_steps(cycle, conditions):
                key = (
                    mt.default_registry().resolve(step.reduced).backend,
                    mt.default_registry().resolve(step.oxidized).backend,
                )
                if key in tower:
                    matched += 1
                    self.assertAlmostEqual(step.potential_v, tower[key], places=6, msg=key)
        self.assertGreater(matched, 20)

    def test_hydroxylamine_steps_are_skipped_away_from_25_c_and_named(self):
        steps = cycle_steps("nitrogen", mt.Conditions(temperature_c=37.0))
        self.assertEqual(len(steps), 9)
        self.assertEqual(
            sorted(label for label, _ in steps.skipped),
            ["NH2OH(aq)/NH4+ (oxidative)", "NO(aq)/NH2OH(aq) (oxidative)"],
        )
        figure, _ = plot_redox_cycle("nitrogen", mt.Conditions(temperature_c=37.0))
        notes = [t.get_text() for t in figure.axes[0].texts if t.get_text().startswith("not drawn")]
        plt.close(figure)
        self.assertEqual(notes, ["not drawn, no data at 37 °C: NH2OH(aq)/NH4+, NO(aq)/NH2OH(aq)"])

    def test_a_couple_used_both_ways_has_one_potential(self):
        steps = cycle_steps("nitrogen")
        both = {}
        for step in steps:
            both.setdefault((step.reduced, step.oxidized), set()).add(round(step.potential_v, 12))
        for key, values in both.items():
            self.assertEqual(len(values), 1, key)

    def test_activities_shift_E_by_the_nernst_term(self):
        """Fe(III)/Fe2+ as goethite: one Fe2+ on the reduced side, so a
        thousandfold drop in its activity raises E by RT ln(10^3)/F."""
        names = ("Fe+2",)
        unit = cycle_steps("iron", mt.Conditions(pH=7.0), primed=True)
        dilute = cycle_steps(
            "iron", mt.Conditions(pH=7.0, concentrations={n: 1e-3 for n in names}), primed=False
        )
        goethite = [i for i, s in enumerate(unit) if s.oxidized == "Goethite"][0]
        shift = dilute[goethite].potential_v - unit[goethite].potential_v
        self.assertAlmostEqual(shift, 0.0591597 * 3, delta=2e-4)

    def test_oxidation_states_of_the_nitrogen_forms(self):
        states = {}
        for step in cycle_steps("nitrogen"):
            states[step.reduced] = step.reduced_state
            states[step.oxidized] = step.oxidized_state
        self.assertEqual(
            states,
            {
                "NH4+": -3,
                "NH2OH(aq)": -1,
                "NO(aq)": 2,
                "NO2-": 3,
                "NO3-": 5,
                "N2(aq)": 0,
                "N2O(aq)": 1,
            },
        )


class TestLayout(unittest.TestCase):
    def test_forms_at_one_state_are_stacked_about_it(self):
        positions = node_positions(cycle_steps("iron"))
        self.assertAlmostEqual(positions["Fe+3"] + positions["Goethite"], 6.0)
        self.assertNotAlmostEqual(positions["Fe+3"], positions["Goethite"])

    def test_no_two_runs_in_one_lane_overlap(self):
        for cycle in CYCLES:
            steps = cycle_steps(cycle)
            positions = node_positions(steps)
            lanes = assign_lanes(steps, positions)
            for i, a in enumerate(steps):
                for j, b in enumerate(steps[:i]):
                    if a.branch != b.branch or lanes[i] != lanes[j]:
                        continue
                    ya = sorted((positions[a.start[0]], positions[a.end[0]]))
                    yb = sorted((positions[b.start[0]], positions[b.end[0]]))
                    self.assertLessEqual(min(ya[1], yb[1]) - max(ya[0], yb[0]), 0.0)


class TestFigure(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.figure, cls.steps = plot_redox_cycle("nitrogen")
        cls.ax = cls.figure.axes[0]

    @classmethod
    def tearDownClass(cls):
        plt.close(cls.figure)

    def test_every_arrow_label_reads_back_as_its_step(self):
        shown = sorted(
            (float(m.group(1)), int(m.group(2)))
            for text in self.ax.texts
            if (m := LABEL.match(text.get_text()))
        )
        expected = sorted((round(s.potential_v, 2), int(s.n_electrons)) for s in self.steps)
        self.assertEqual(shown, expected)

    def test_oxidative_arrows_run_up_on_the_right_and_reductive_down_on_the_left(self):
        arrows = [p for p in self.ax.patches if isinstance(p, FancyArrowPatch)]
        self.assertEqual(len(arrows), len(self.steps))
        positions = node_positions(self.steps)
        lanes = assign_lanes(self.steps, positions)
        for step, lane in zip(self.steps, lanes, strict=True):
            rising = positions[step.end[0]] > positions[step.start[0]]
            right = lane_x(step.branch, lane) > 0
            self.assertEqual(rising, step.branch == "oxidative", step)
            self.assertEqual(right, step.branch == "oxidative", step)

    def test_no_free_energy_and_no_enzyme_names(self):
        text = " ".join(t.get_text() for t in self.ax.texts) + self.ax.get_title()
        for forbidden in ("ΔG", "kJ", "Amo", "Hao", "Nar", "Nir", "Nor", "Nos", "nif"):
            self.assertNotIn(forbidden, text)


class TestInteractive(unittest.TestCase):
    def test_moving_a_slider_redraws_at_the_new_conditions(self):
        """Outside a kernel the Output only holds a text repr, so watch the
        calls instead: each slider move redraws once, with the new values."""
        from unittest import mock

        from microbial_thermo.figures import cycle

        with (
            mock.patch.object(cycle, "plot_redox_cycle", wraps=cycle.plot_redox_cycle) as draw,
            mock.patch("IPython.display.display"),
        ):
            box = cycle.interactive_cycle("iron")
            ph, _temperature, activity = box.children[0].children
            self.assertEqual(draw.call_count, 1)
            self.assertTrue(draw.call_args.kwargs["primed"])
            activity.value = -6.0
            ph.value = 3.0
        self.assertEqual(draw.call_count, 3)
        _, conditions = draw.call_args.args
        self.assertEqual(conditions.pH, 3.0)
        self.assertFalse(draw.call_args.kwargs["primed"])
        self.assertEqual(set(conditions.concentrations.values()), {1e-6})
        self.assertEqual(len(box.children[1].outputs), 1)

    def test_unverified_hydroxylamine_is_footnoted(self):
        figure, _ = plot_redox_cycle("nitrogen")
        notes = [t.get_text() for t in figure.axes[0].texts if "unverified" in t.get_text()]
        plt.close(figure)
        self.assertEqual(len(notes), 1)
        self.assertIn("NH2OH(aq)", notes[0])


if __name__ == "__main__":
    unittest.main()

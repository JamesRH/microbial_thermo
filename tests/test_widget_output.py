"""Slider widgets put their figures into the Output widget from the kernel.

The ``with output: plt.show()`` pattern hands the figure to the front end and
relies on the front end to write it back into the widget. Under nbclient that
write-back is a large message sent to a busy kernel, and it occasionally
stalls the next cell for good (``NOTES.md``, "nbclient kernels hang").

Run headless, the two patterns are easy to tell apart. With no front end to
redirect into, the capture pattern leaves the widget empty and prints the
figure to stdout instead. The kernel-side pattern leaves the figure in the
widget's ``outputs`` trait. So "the widget holds exactly one figure" is the
regression check, and it needs no kernel.
"""

import unittest
import warnings
from unittest import mock

import matplotlib

matplotlib.use("Agg")

import ipywidgets as widgets
import matplotlib.pyplot as plt

from microbial_thermo.figures import interactive_element, interactive_tower, show_in_output
from microbial_thermo.figures.basis import element_grid
from microbial_thermo.figures.interactive_tower import _draw_static
from microbial_thermo.tower import tower_grid


def output_widgets(box):
    """Every Output widget inside a widget tree."""
    found = []
    stack = [box]
    while stack:
        widget = stack.pop()
        if isinstance(widget, widgets.Output):
            found.append(widget)
        stack.extend(getattr(widget, "children", ()))
    return found


class TestShowInOutput(unittest.TestCase):
    def test_it_replaces_rather_than_appends(self):
        output = widgets.Output()
        show_in_output(output, "first")
        show_in_output(output, "second", "third")
        shown = [record["data"]["text/plain"] for record in output.outputs]
        self.assertEqual(shown, ["'second'", "'third'"])

    def test_records_are_display_data(self):
        output = widgets.Output()
        figure = plt.figure()
        try:
            show_in_output(output, figure)
        finally:
            plt.close(figure)
        (record,) = output.outputs
        self.assertEqual(record["output_type"], "display_data")
        self.assertIn("Figure", record["data"]["text/plain"])

    def test_nothing_clears_it(self):
        output = widgets.Output()
        show_in_output(output)
        self.assertEqual(output.outputs, ())


class TestInteractiveTower(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            cls.grid = tower_grid(ph_values=(7.0, 8.0), temperature_values=(25.0,))

    def test_the_figure_is_in_the_widget(self):
        box = interactive_tower(self.grid)
        (output,) = output_widgets(box)
        self.assertEqual(len(output.outputs), 1)
        self.assertEqual(plt.get_fignums(), [], "the drawn figure was left open")

    def test_a_slider_move_replaces_the_figure(self):
        box = interactive_tower(self.grid)
        (output,) = output_widgets(box)
        ph_slider = box.children[0].children[0]
        with mock.patch(
            "microbial_thermo.figures.interactive_tower._draw_static", wraps=_draw_static
        ) as draw:
            ph_slider.value = 8.0
        self.assertEqual(draw.call_args.args[1], 8.0)
        self.assertEqual(len(output.outputs), 1)

    def test_it_is_returned_not_displayed(self):
        """Displaying it as well as returning it drew the tower twice."""
        with mock.patch("IPython.display.display") as display:
            interactive_tower(self.grid)
        display.assert_not_called()


class TestInteractiveElement(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            cls.grid = element_grid("As", temperatures=(25.0,))

    def test_the_figure_is_in_the_widget(self):
        box = interactive_element("As", grid=self.grid, panels=("latimer", "frost"))
        (output,) = output_widgets(box)
        self.assertEqual(len(output.outputs), 1)
        self.assertEqual(plt.get_fignums(), [], "the drawn figure was left open")


if __name__ == "__main__":
    unittest.main()

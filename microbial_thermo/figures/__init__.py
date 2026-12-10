"""Figures.

These modules may import from the numerical core; the core must never import
from here. That keeps ``microbial_thermo`` usable headless and keeps plotting
dependencies out of the calculation path.
"""

from .bjerrum import bjerrum_curves, bjerrum_families, plot_bjerrum
from .cycle import cycle_steps, interactive_cycle, plot_redox_cycle
from .explorer import plot_energy_explorer
from .frost import frost_diagram, plot_frost
from .halfreaction import plot_half_reactions
from .interactive_element import interactive_element, plot_interactive_element
from .interactive_tower import interactive_tower, plot_interactive_tower
from .ladder import plot_affinity_ladder
from .latimer import latimer_diagram, plot_latimer
from .light import light_budget, light_budget_table, plot_light_budget
from .pourbaix import plot_pourbaix, pourbaix_field, water_stability
from .syntrophy import (
    SyntrophyWindow,
    plot_syntrophy_interactive,
    plot_syntrophy_window,
    syntrophy_window,
)
from .tower import plot_redox_tower
from .widget_output import show_in_output

__all__ = [
    "SyntrophyWindow",
    "bjerrum_curves",
    "bjerrum_families",
    "cycle_steps",
    "frost_diagram",
    "interactive_cycle",
    "interactive_element",
    "interactive_tower",
    "latimer_diagram",
    "light_budget",
    "light_budget_table",
    "plot_affinity_ladder",
    "plot_bjerrum",
    "plot_energy_explorer",
    "plot_frost",
    "plot_half_reactions",
    "plot_interactive_element",
    "plot_interactive_tower",
    "plot_latimer",
    "plot_pourbaix",
    "pourbaix_field",
    "plot_light_budget",
    "plot_redox_cycle",
    "plot_redox_tower",
    "plot_syntrophy_interactive",
    "plot_syntrophy_window",
    "show_in_output",
    "syntrophy_window",
    "water_stability",
]

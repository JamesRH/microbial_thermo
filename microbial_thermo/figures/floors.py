"""Per-organism energy floors: one ion per turnover of the organism's substrate.

The biological energy quantum, about -20 kJ/mol, is the cost of pumping one
H+ or Na+ (Schink 1997). A cell cannot pump a fraction of an ion, so the
least an organism can live on is one ion per turnover of *its own*
substrate. On a figure drawn per electron pair that floor sits at a
different height for each organism:

$$\\Delta G_\\text{floor} = -20\\ \\text{kJ/mol} \\times \\nu_\\text{turnover}$$

with $\\nu_\\text{turnover}$ the moles of the turnover species the plotted
reaction moves. Per 2 e-, a methanogen's floor (one CH4 per 8 e-) is -5 and
an ethanol oxidiser's (one ethanol per 4 e-) is -10. A single band at -20
per 2 e- matches neither, which is why these are drawn one per organism.
"""

from __future__ import annotations

from dataclasses import dataclass

from ..library import ion_floor, metabolism, turnovers
from ..species import resolve
from ..units import DEFAULT_BIOLOGICAL_ENERGY_QUANTUM, KJ_PER_MOL_STR, as_magnitude
from .style import PALETTE

#: Text size of a floor's label, in points.
FLOOR_FONT_SIZE = 8.5


@dataclass(frozen=True)
class Floor:
    """One organism's floor, in kJ/mol of the plotted reaction as written."""

    value: float
    colour: str
    note: str


def floor_for(
    reaction,
    species,
    organism: str,
    colour: str | None = None,
    name: str | None = None,
    energy_per_ion=None,
) -> Floor:
    """One ion per turnover of ``species``, on ``reaction``'s own axis.

    ``name`` is how the turnover species is written in the label; it defaults
    to the registry's display form. The label states both the per-turnover
    and the per-reaction values, so the line cannot be misread as -20 per
    electron pair.
    """
    per_ion = as_magnitude(energy_per_ion or DEFAULT_BIOLOGICAL_ENERGY_QUANTUM, KJ_PER_MOL_STR)
    value = ion_floor(reaction, species, per_ion)
    name = name or resolve(species).label
    n = float(reaction.n_electrons)
    note = f"{organism}: 1 ion per {name} = {per_ion:g} kJ/mol {name} ({value:.3g} per {n:g} e⁻)"
    return Floor(value=value, colour=colour or PALETTE["annotation"], note=note)


def floor_for_metabolism(
    name: str,
    reaction,
    organism: str | None = None,
    colour: str | None = None,
    species_name: str | None = None,
    energy_per_ion=None,
) -> Floor:
    """:func:`floor_for`, with the turnover species read from the curated entry."""
    entry = metabolism(name)
    return floor_for(
        reaction,
        entry.turnover,
        organism or entry.label,
        colour=colour,
        name=species_name,
        energy_per_ion=energy_per_ion,
    )


def ions_per_turnover(reaction, species, energy_per_ion=None) -> float:
    """How many ions the reaction's free energy pays for, per turnover.

    Positive when exergonic; 1.0 is exactly the floor.
    """
    per_ion = as_magnitude(energy_per_ion or DEFAULT_BIOLOGICAL_ENERGY_QUANTUM, KJ_PER_MOL_STR)
    return reaction.delta_G.magnitude / turnovers(reaction, species) / per_ion


def draw_floors(ax, floors, fontsize: float = FLOOR_FONT_SIZE):
    """Dashed per-organism floors on a matplotlib axis, labelled along the line.

    The first label sits at the left, below its line; the rest at the right,
    above theirs, so two close floors do not print on each other.
    """
    for index, floor in enumerate(floors):
        first = index == 0
        ax.axhline(
            floor.value,
            color=floor.colour,
            linestyle=(0, (5, 3)) if first else (0, (2, 2)),
            linewidth=1.4,
            zorder=3,
        )
        ax.text(
            0.01 if first else 0.99,
            floor.value,
            floor.note,
            transform=ax.get_yaxis_transform(),
            ha="left" if first else "right",
            va="top" if first else "bottom",
            fontsize=fontsize,
            color=floor.colour,
            zorder=7,
            # A white backing so the note stays readable where it crosses a curve.
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.85, "pad": 1.5},
        )


def draw_floors_plotly(figure, floors):
    """The same floors on a Plotly figure."""
    for index, floor in enumerate(floors):
        first = index == 0
        figure.add_hline(
            y=floor.value,
            line={"color": floor.colour, "width": 1.4, "dash": "dash" if first else "dot"},
            annotation_text=floor.note,
            annotation_position="bottom left" if first else "top right",
            annotation={
                "font": {"size": 10, "color": floor.colour},
                "bgcolor": "rgba(255,255,255,0.85)",
            },
        )

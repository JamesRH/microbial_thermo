"""The affinity ladder.

Free energy per electron pair for many metabolisms at one set of conditions,
sorted. ``n_electrons=1`` draws it per electron instead, which is the clearer
reading for one-electron (cytochrome) chemistry and near-equilibrium
metabolisms; the order of the bars is the same either way.
Where the redox tower shows what is *possible* from standard potentials, this
shows what actually pays under a particular measured water chemistry -- which is
how redox zonation arises in a sediment rather than being asserted.

The x axis is kJ/mol, so ATP equivalents are a genuine second axis here.

Each bar carries a tick at **its own** energy floor: one ion pumped (the
-20 kJ/mol energy quantum) per turnover of the organism's substrate, put on
the bar's axis. Per 2 e-, a methanogen (one CH4 per 8 e-) has its tick at
-5 kJ/mol and an iron oxidiser (one Fe2+ per e-) at -40. A bar that stops
short of its tick is exergonic but does not pay for one ion per turnover.
Until 10 December 2026 the ladder shaded a single band from 0 to -20 instead,
which on a per-electron axis is one ion per *electron* and matched no
organism.
"""

from __future__ import annotations

from pathlib import Path

from ..conditions import Conditions
from ..units import (
    DEFAULT_BIOLOGICAL_ENERGY_QUANTUM,
    DEFAULT_DELTA_G_ATP,
    KJ_PER_MOL_STR,
    as_magnitude,
)
from .style import PALETTE, SIZES

#: One colour per metabolic group, so related metabolisms read together.
_GROUP_COLOURS = {
    "aerobic respiration": "#3C7BA8",
    "nitrification": "#7B5EA7",
    "denitrification": "#6A5ACD",
    "nitrogen": "#9370DB",
    "sulfur oxidation": "#C9A227",
    "sulfate reduction": "#B8860B",
    "sulfur reduction": "#DAA520",
    "metal oxidation": "#A8613C",
    "metal reduction": "#8B4513",
    "methanogenesis": "#5B8C5A",
    "methane oxidation": "#2E8B57",
    "acetogenesis": "#6B8E23",
}


def plot_affinity_ladder(
    conditions: Conditions | None = None,
    backend=None,
    n_electrons: int = 2,
    group: str | None = None,
    table=None,
    figsize=(10.0, 9.0),
    save: str | Path | None = None,
    formats=("svg", "png"),
    dpi: int = 200,
    delta_g_atp=None,
    energy_quantum=None,
    title: str | None = None,
):
    """Sorted bar chart of free energy across the curated library.

    The axis is ΔG per ``n_electrons`` electrons: per electron pair by
    default, per electron with ``n_electrons=1``. Pass ``table`` to supply a
    precomputed
    :func:`~microbial_thermo.library.energy_table`; otherwise one is built.
    Returns the matplotlib figure.
    """
    import matplotlib.pyplot as plt

    from ..library import energy_table

    conditions = conditions or Conditions()
    if table is None:
        table = energy_table(conditions, backend, n_electrons=n_electrons, group=group)

    usable = table[table["problem"] == ""].copy()
    skipped = table[table["problem"] != ""]
    if usable.empty:
        raise ValueError("no metabolism could be evaluated under these conditions")

    # Most negative at the top.
    usable = usable.sort_values("dG per e- (kJ/mol)", ascending=False)
    # The table stores everything per electron; the axis is per n_electrons.
    values = (usable["dG per e- (kJ/mol)"] * n_electrons).tolist()
    basis = _basis_text(n_electrons)
    labels, footnotes = _mark_ladder_notes(usable)
    groups = usable["group"].tolist()
    colours = [_GROUP_COLOURS.get(g, PALETTE["muted"]) for g in groups]

    quantum = as_magnitude(energy_quantum or DEFAULT_BIOLOGICAL_ENERGY_QUANTUM, KJ_PER_MOL_STR)
    per_atp = as_magnitude(delta_g_atp or DEFAULT_DELTA_G_ATP, KJ_PER_MOL_STR)

    fig, ax = plt.subplots(figsize=figsize)
    positions = range(len(values))
    ax.barh(list(positions), values, color=colours, height=0.72, zorder=3)

    ax.set_yticks(list(positions))
    ax.set_yticklabels(labels, fontsize=SIZES["annotation"])
    ax.set_xlabel(f"ΔG per {basis} (kJ/mol)", fontsize=SIZES["potential"])
    ax.axvline(0.0, color=PALETTE["annotation"], linewidth=1.0, zorder=4)

    floors = _floor_ticks(ax, usable, quantum, n_electrons)
    if floors:
        # The key goes first in the footnote block, so it cannot collide.
        footnotes.insert(0, FLOOR_KEY.format(quantum=quantum, basis=basis))
    ax.set_ylim(-0.8, len(values) - 0.3)

    ax.grid(axis="x", color=PALETTE["grid"], linewidth=0.6, zorder=0)
    ax.set_axisbelow(True)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)

    _add_atp_axis(ax, per_atp, basis)
    _add_group_legend(ax, groups)

    if title is None:
        title = f"What pays, at pH {conditions.pH:g} and {conditions.temperature_c:g} °C"
        if group:
            title = f"{group}: {title}"
    ax.set_title(title, fontsize=SIZES["title"], pad=14)

    if len(skipped):
        footnotes.append("not evaluable here: " + ", ".join(skipped["label"].tolist()))
    bottom = 0.0
    if footnotes:
        # One block of text, so two notes can never land on each other, and
        # tight_layout is told to leave room for it.
        fontsize = SIZES["annotation"] - 2
        fig.text(
            0.01,
            0.005,
            "\n".join(footnotes),
            fontsize=fontsize,
            color=PALETTE["muted"],
            va="bottom",
        )
        line = 1.5 * fontsize / 72.0 / fig.get_figheight()
        bottom = 0.005 + line * len(footnotes)

    fig.tight_layout(rect=(0.0, bottom, 1.0, 1.0))
    if save is not None:
        _save(fig, save, formats, dpi)
    return fig


#: The key to the floor ticks, printed under every ladder that has them.
FLOOR_KEY = (
    "| tick: one ion ({quantum:g} kJ/mol) per turnover of the organism's own substrate, "
    "put per {basis}. A bar short of its tick does not pay for one ion."
)


def _basis_text(n_electrons) -> str:
    """'electron' for 1, otherwise '2 e⁻' and so on, for labels."""
    return "electron" if n_electrons == 1 else f"{n_electrons:g} e⁻"


#: Floor column of :func:`~microbial_thermo.library.energy_table`, at -20 kJ/mol.
_FLOOR_COLUMN = "floor per e- (kJ/mol)"
_TABLE_ION_KJ = -20.0


def _floor_ticks(ax, usable, quantum, n_electrons=1):
    """A tick across each bar at that metabolism's one-ion floor.

    The table's floors are per electron at -20 kJ/mol per ion; the axis is
    per ``n_electrons`` and a different ``energy_quantum`` rescales them.
    Returns the tick positions, empty when the table has no floor column (one
    built by hand).
    """
    if _FLOOR_COLUMN not in usable:
        return []
    floors = (usable[_FLOOR_COLUMN] * n_electrons * (quantum / _TABLE_ION_KJ)).tolist()
    for position, floor in enumerate(floors):
        if floor != floor:  # NaN: no turnover species
            continue
        ax.vlines(
            floor,
            position - 0.46,
            position + 0.46,
            color=PALETTE["annotation"],
            linewidth=1.6,
            zorder=5,
        )
    return floors


def _mark_ladder_notes(usable):
    """Bar labels with a dagger where the entry carries a ``ladder_note``,
    and the matching footnote lines.

    A table built before the column existed, or by hand, has no notes.
    """
    labels = usable["label"].tolist()
    if "ladder note" not in usable:
        return labels, []
    markers = "†‡§¶"
    footnotes = []
    notes = usable["ladder note"].fillna("").tolist()
    for index, note in enumerate(notes):
        if not note:
            continue
        marker = markers[len(footnotes) % len(markers)]
        footnotes.append(f"{marker} {labels[index]}: {note}")
        labels[index] = f"{labels[index]} {marker}"
    return labels, footnotes


def _add_atp_axis(ax, per_atp, basis="electron"):
    """A true second axis: the primary axis is already kJ/mol."""
    twin = ax.twiny()
    low, high = ax.get_xlim()
    twin.set_xlim(low / per_atp, high / per_atp)
    twin.set_xlabel(
        f"ATP equivalents per {basis} (at {per_atp:g} kJ/mol per ATP)",
        fontsize=SIZES["annotation"],
        color=PALETTE["muted"],
    )
    twin.tick_params(axis="x", labelsize=SIZES["annotation"], colors=PALETTE["muted"])
    for side in ("top", "right", "left"):
        twin.spines[side].set_visible(False)
    return twin


def _add_group_legend(ax, groups):
    from matplotlib.patches import Patch

    seen: list[str] = []
    for group in groups:
        if group not in seen:
            seen.append(group)
    handles = [Patch(facecolor=_GROUP_COLOURS.get(g, PALETTE["muted"]), label=g) for g in seen]
    # Outside the axes: with a dozen groups a legend inside would sit on top
    # of the smallest bars, which are the interesting ones.
    ax.legend(
        handles=handles,
        fontsize=SIZES["annotation"] - 1,
        frameon=False,
        loc="upper left",
        bbox_to_anchor=(1.02, 1.0),
        borderaxespad=0.0,
    )


def _save(fig, save, formats, dpi):
    base = Path(save)
    base.parent.mkdir(parents=True, exist_ok=True)
    for suffix in formats:
        fig.savefig(base.with_suffix(f".{suffix}"), format=suffix, dpi=dpi, bbox_inches="tight")

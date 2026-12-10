r"""Bjerrum plots: the fraction of each acid–base form against pH.

For a family :math:`H_nA, H_{n-1}A^-, \dots` with successive
:math:`\mathrm{p}K_{a,j}`, the abundance of each form relative to the most
protonated one is

$$r_j = r_{j-1}\,10^{\,\mathrm{pH} - \mathrm{p}K_{a,j}}, \qquad r_0 = 1,$$

and the fraction of form :math:`j` is :math:`r_j / \sum_k r_k`
(:func:`microbial_thermo.speciation.fractions`). Two neighbouring forms are
equal exactly at their :math:`\mathrm{p}K_a`, so each crossing on this plot
is a vertical boundary between the same two dissolved forms on the element's
Eh–pH diagram. The Bjerrum plot carries no redox: it is the horizontal axis
of the Eh–pH diagram, read for one oxidation state at a time.

Static only, by choice (README #36): the curves move with temperature, but
slowly, and a temperature is a keyword argument.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from ..exceptions import MicrobialThermoError
from ..speciation import default_families, fractions, pKa_ladder
from .basis import DEFAULT_SPECIES, pretty
from .style import PALETTE, SIZES, unverified_notice

__all__ = ["bjerrum_families", "bjerrum_curves", "plot_bjerrum"]


def bjerrum_families(element: str, species=None) -> list:
    """The acid–base families drawn for ``element``.

    A family is included when one of its members is on the element's Eh–pH
    diagram (``species``, or the default list). Iron and manganese have
    none: their dissolved forms on those diagrams are bare cations, and
    their hydrolysis is not modelled as a family here.
    """
    names = set(species if species is not None else DEFAULT_SPECIES.get(element, ()))
    return [
        family
        for family in default_families()
        if any(member.backend in names for member in family.members)
    ]


def bjerrum_curves(family, temperature_c: float = 25.0, ph=None):
    """Return ``(ph, {backend name: fractions}, pKa list)`` for one family."""
    ph = np.linspace(0.0, 14.0, 561) if ph is None else np.asarray(ph, dtype=float)
    columns = {member.backend: np.empty_like(ph) for member in family.members}
    for i, value in enumerate(ph):
        for member, fraction in fractions(family, float(value), temperature_c).items():
            columns[member.backend][i] = fraction
    return ph, columns, pKa_ladder(family, temperature_c)


def plot_bjerrum(
    element: str,
    species=None,
    families=None,
    temperature_c: float = 25.0,
    figsize=None,
    save: str | Path | None = None,
    formats=("svg", "png"),
    dpi: int = 200,
    title: str | None = None,
):
    """One panel per acid–base family of ``element``, sharing a pH axis.

    Each curve is labelled where it is most abundant, each
    :math:`\\mathrm{p}K_a` is a dotted vertical line, and the values are
    in each panel's title. Pass
    ``families`` (names or :class:`AcidBaseFamily`) to choose the panels.
    Returns ``(figure, axes)``.
    """
    import matplotlib.pyplot as plt

    if families is None:
        chosen = bjerrum_families(element, species)
    else:
        by_name = {family.name: family for family in default_families()}
        chosen = [by_name[f] if isinstance(f, str) else f for f in families]
    if not chosen:
        raise MicrobialThermoError(
            f"{element} has no acid–base family on its Eh–pH diagram, so there is "
            "no Bjerrum plot to draw. Pass families= to choose some."
        )

    figsize = figsize or (7.5, 1.0 + 1.9 * len(chosen))
    figure, axes = plt.subplots(len(chosen), 1, figsize=figsize, sharex=True, squeeze=False)
    axes = axes[:, 0]
    palette = [PALETTE["oxidation"], PALETTE["reduction"], "#2a7f62", "#8a5a9e"]

    for ax, family in zip(axes, chosen, strict=True):
        ph, columns, ladder = bjerrum_curves(family, temperature_c)
        for colour, (name, values) in zip(palette, columns.items(), strict=False):
            ax.plot(ph, values, color=colour, linewidth=2.0)
            # Label each form above its peak. A form that peaks at an end of
            # the pH range is labelled inside that end along the top, which
            # keeps it clear of an amphoteric form peaking just beside it.
            peak = int(np.argmax(values))
            align = "left" if peak == 0 else "right" if peak == len(ph) - 1 else "center"
            x = {"left": 0.15, "right": 13.85}.get(align, float(ph[peak]))
            ax.text(
                x,
                (1.0 if align != "center" else float(values[peak])) + 0.04,
                pretty(name),
                ha=align,
                va="bottom",
                color=colour,
                fontsize=SIZES["annotation"] + 1,
                bbox={"facecolor": "white", "alpha": 0.8, "edgecolor": "none", "pad": 1.0},
                zorder=3,
            )
        for value in ladder:
            if 0.0 <= value <= 14.0:
                ax.axvline(value, color=PALETTE["annotation"], linestyle=":", linewidth=1.0)
        # The pKa values go in the panel title, where they cannot collide.
        label = f"{family.name} · pKa " + ", ".join(
            f"{v:.2f}" + ("" if 0.0 <= v <= 14.0 else " (off scale)") for v in ladder
        )
        ax.set_ylabel("fraction", fontsize=SIZES["annotation"] + 1)
        ax.set_ylim(0.0, 1.25)
        ax.set_yticks([0.0, 0.5, 1.0])
        ax.set_title(label, fontsize=SIZES["annotation"] + 2, loc="left")
        ax.spines[["top", "right"]].set_visible(False)

    axes[-1].set_xlim(0.0, 14.0)
    axes[-1].set_xlabel("pH", fontsize=SIZES["potential"])
    figure.suptitle(
        title or f"{element} — acid–base forms against pH · {temperature_c:g} °C",
        fontsize=SIZES["title"],
    )
    figure.tight_layout()
    # A pKa built on a hand-entered formation energy is as doubtful as that
    # energy, and the figure has to say so (SPEC 2.1).
    notice = unverified_notice(m.backend for family in chosen for m in family.members)
    if notice:
        figure.subplots_adjust(bottom=figure.subplotpars.bottom + 0.035)
        figure.text(
            0.01,
            0.005,
            notice,
            fontsize=SIZES["annotation"] - 1,
            color=PALETTE["endergonic"],
            ha="left",
            va="bottom",
            wrap=True,
        )

    if save is not None:
        base = Path(save)
        if base.parent != Path(""):
            base.parent.mkdir(parents=True, exist_ok=True)
        for suffix in formats:
            figure.savefig(
                base.with_suffix(f".{suffix}"), format=suffix, dpi=dpi, bbox_inches="tight"
            )
    return figure, axes

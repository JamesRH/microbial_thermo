"""The syntrophic window.

Two partners' free energies against hydrogen partial pressure, on one axis,
with the overlap shaded where both are exergonic.

The figure exists because syntrophy is otherwise hard to believe. A fermenter
oxidising propionate is *endergonic* under standard conditions and only pays
once hydrogen has been drawn down; its methanogenic partner only pays once
there is enough hydrogen to work with. Neither can run alone, and the range
where both can is narrow -- often a couple of decades of hydrogen pressure.
Drawing both curves on one axis makes that a picture rather than an assertion.

Both curves are normalised to the same electron count, which is what makes
putting them on one axis legitimate; the plot refuses if they are not.

Being exergonic is not enough to live on. Each partner must pay for at least
one ion pumped (about -20 kJ/mol) per turnover of its own substrate, which on
this per-electron-pair axis is a different height for each: pass ``floors``
(from :mod:`~microbial_thermo.figures.floors`) to draw them, and use
:meth:`SyntrophyWindow.even_ions` and :meth:`SyntrophyWindow.ion_thresholds`
for the numbers.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..exceptions import MicrobialThermoError
from ..sweep import partial_pressure_axis, sweep
from ..units import (
    DEFAULT_BIOLOGICAL_ENERGY_QUANTUM,
    KJ_PER_MOL_STR,
    as_magnitude,
)
from .floors import draw_floors, draw_floors_plotly
from .style import (
    PALETTE,
    SIZES,
    add_energy_quantum_band,
    unverified_footnote,
)

#: Hydrogen is the usual currency, but formate works the same way.
DEFAULT_CARRIER = "H2(g)"


@dataclass
class SyntrophyWindow:
    """Both partners' free energies across a carrier pressure, and the
    overlap where both are exergonic."""

    carrier: str
    pressures: np.ndarray
    producer_delta_g: np.ndarray
    consumer_delta_g: np.ndarray
    n_electrons: float
    low: float | None = None
    high: float | None = None

    @property
    def exists(self) -> bool:
        return self.low is not None and self.high is not None

    @property
    def best_shared(self) -> tuple[float, float]:
        """The carrier pressure at which the *worse-off* partner does best,
        and that partner's free energy there.

        This is the honest ceiling on the partnership *per electron pair*: at
        any pressure one of the two is doing at least this badly. It is
        usually a few kJ/mol. Whether that is enough to live on depends on
        how many electron pairs each partner's turnover moves; see
        :meth:`even_ions`.
        """
        worse = np.maximum(self.producer_delta_g, self.consumer_delta_g)
        index = int(np.nanargmin(worse))
        return float(self.pressures[index]), float(worse[index])

    def ions(self, producer_turnovers, consumer_turnovers, energy_per_ion=None):
        """Ions per turnover each partner's free energy pays for, at every
        grid pressure, as ``(producer, consumer)`` arrays.

        ``*_turnovers`` are the moles of each partner's turnover species its
        reaction moves as written (:func:`~microbial_thermo.library.turnovers`).
        Positive when exergonic; 1.0 is exactly one ion.
        """
        per_ion = as_magnitude(energy_per_ion or DEFAULT_BIOLOGICAL_ENERGY_QUANTUM, KJ_PER_MOL_STR)
        producer = self.producer_delta_g / (per_ion * producer_turnovers)
        consumer = self.consumer_delta_g / (per_ion * consumer_turnovers)
        return producer, consumer

    def even_ions(self, producer_turnovers, consumer_turnovers, energy_per_ion=None):
        """The carrier pressure at which both partners are paid the same
        number of ions per turnover, and that number: ``(pressure, ions)``.

        This is :attr:`best_shared` counted per ion rather than per electron
        pair. The two differ whenever the partners turn over different
        numbers of electrons -- a propionate oxidiser moves 6 e- per
        propionate, a methanogen 8 per CH4. Interpolated in log pressure, in
        which every curve here is a straight line. ``(nan, nan)`` if the two
        never cross in the swept range.
        """
        producer, consumer = self.ions(producer_turnovers, consumer_turnovers, energy_per_ion)
        difference = producer - consumer
        index = _first_sign_change(difference)
        if index is None:
            return float("nan"), float("nan")
        pressure = _crossing(self.pressures, difference, index)
        ions = float(np.interp(np.log10(pressure), np.log10(self.pressures), producer))
        return pressure, ions

    def ion_thresholds(self, producer_turnovers, consumer_turnovers, energy_per_ion=None):
        """``(consumer_above, producer_below)``: the consumer clears one ion
        per turnover above the first pressure, the producer below the second.

        Both are paid one ion each only between them, so there is no such
        pressure at all when ``consumer_above >= producer_below``. A partner
        that clears everywhere in the swept range gets 0 (consumer) or inf
        (producer); one that clears nowhere gets the opposite.
        """
        producer, consumer = self.ions(producer_turnovers, consumer_turnovers, energy_per_ion)
        return (
            _threshold(self.pressures, consumer - 1.0, clears_above=True),
            _threshold(self.pressures, producer - 1.0, clears_above=False),
        )

    @property
    def decades(self) -> float:
        """Width of the window in orders of magnitude, or 0 if there is none."""
        if not self.exists:
            return 0.0
        return float(np.log10(self.high / self.low))

    def to_frame(self):
        import pandas as pd

        return pd.DataFrame(
            {
                f"p{self.carrier} (bar)": self.pressures,
                "producer dG (kJ/mol)": self.producer_delta_g,
                "consumer dG (kJ/mol)": self.consumer_delta_g,
                "both exergonic": (self.producer_delta_g < 0) & (self.consumer_delta_g < 0),
            }
        )


def _carrier_label(carrier: str) -> str:
    """A pressure label that cannot be misread as pH.

    ``partial_pressure_axis`` labels its axis ``pH2(g) (bar)``, which in a
    library full of pH is a genuinely bad thing to write on an axis.
    """
    return f"{carrier} partial pressure (bar)"


def _first_sign_change(values):
    """Index ``i`` where ``values`` changes sign between ``i`` and ``i + 1``."""
    signs = np.sign(values)
    for index in range(len(values) - 1):
        finite = np.isfinite(values[index]) and np.isfinite(values[index + 1])
        if finite and (signs[index] != signs[index + 1] or values[index] == 0.0):
            return index
    return None


def _crossing(pressures, values, index):
    """Where ``values`` crosses zero between ``index`` and ``index + 1``, in log p."""
    return _zero_crossing(pressures, values, index)


def _threshold(pressures, margin, clears_above: bool):
    """The pressure at which ``margin`` (ions minus one) changes sign.

    ``clears_above`` says on which side the partner is paid. With no
    crossing, the answer is the edge of the possible range: 0 or inf.
    """
    index = _first_sign_change(margin)
    if index is not None:
        return _crossing(pressures, margin, index)
    clears_everywhere = bool(np.all(margin[np.isfinite(margin)] >= 0))
    if clears_above:
        return 0.0 if clears_everywhere else float("inf")
    return float("inf") if clears_everywhere else 0.0


def _zero_crossing(pressures, values, index):
    """Interpolate, in log pressure, where ``values`` crosses zero between
    ``index`` and ``index + 1``. Log because that is how the curve behaves:
    every term in RT ln Q is linear in log p."""
    before, after = values[index], values[index + 1]
    if before == after or not (np.isfinite(before) and np.isfinite(after)):
        return float(pressures[index])
    low, high = np.log10(pressures[index]), np.log10(pressures[index + 1])
    fraction = (0.0 - before) / (after - before)
    return float(10 ** (low + (high - low) * fraction))


def _longest_run(mask):
    """Start and end indices of the longest contiguous True run, or None."""
    best = current = None
    for i, flag in enumerate(mask):
        if flag:
            current = (i, i) if current is None else (current[0], i)
            if best is None or (current[1] - current[0]) > (best[1] - best[0]):
                best = current
        else:
            current = None
    return best


def _bounds(pressures, producer, consumer, mask):
    """Window edges, refined off the grid.

    At each edge one curve is the binding constraint -- whichever has just
    crossed zero -- so the edge is that curve's crossing rather than the grid
    point next to it. Without this the reported width depends on how finely
    the axis was sampled.
    """
    run = _longest_run(mask)
    if run is None:
        return None, None
    start, end = run

    low = float(pressures[start])
    if start > 0:
        # Whichever partner was failing just below the window sets this edge.
        blocking = consumer if consumer[start - 1] >= 0 else producer
        low = _zero_crossing(pressures, blocking, start - 1)

    high = float(pressures[end])
    if end < len(pressures) - 1:
        blocking = producer if producer[end + 1] >= 0 else consumer
        high = _zero_crossing(pressures, blocking, end)

    return low, high


def syntrophy_window(
    producer,
    consumer,
    carrier: str = DEFAULT_CARRIER,
    low: float = 1e-10,
    high: float = 1.0,
    points: int = 61,
) -> SyntrophyWindow:
    """Evaluate both partners across ``carrier`` partial pressure.

    ``producer`` releases the carrier and is inhibited by it; ``consumer``
    takes it up and needs enough of it. Both reactions are used at whatever
    conditions they already carry, with only the carrier pressure varied.
    """
    if producer.n_electrons != consumer.n_electrons:
        raise MicrobialThermoError(
            f"the partners are normalised differently -- producer is per "
            f"{producer.n_electrons} e- and consumer per {consumer.n_electrons} e-, "
            "so their free energies are not comparable on one axis. Rebuild both "
            "with the same n_electrons."
        )

    axis = partial_pressure_axis(carrier, low=low, high=high, n=points)
    produced = sweep(producer, axis)
    consumed = sweep(consumer, axis)

    mask = (produced.delta_g < 0) & (consumed.delta_g < 0)
    window_low, window_high = _bounds(axis.values, produced.delta_g, consumed.delta_g, mask)
    return SyntrophyWindow(
        carrier=carrier,
        pressures=axis.values,
        producer_delta_g=produced.delta_g,
        consumer_delta_g=consumed.delta_g,
        n_electrons=float(producer.n_electrons),
        low=window_low,
        high=window_high,
    )


def _footnotes(*reactions):
    """One combined unverified-data notice for both partners."""
    seen, lines = set(), []
    for built in reactions:
        text = unverified_footnote(built)
        if text is not None and text not in seen:
            seen.add(text)
            lines.append(text)
    return "\n".join(lines) if lines else None


def plot_syntrophy_window(
    producer,
    consumer,
    carrier: str = DEFAULT_CARRIER,
    producer_label: str = "producer — needs the carrier low",
    consumer_label: str = "consumer — needs the carrier high",
    low: float = 1e-10,
    high: float = 1.0,
    points: int = 61,
    figsize=(9.0, 5.5),
    energy_quantum=None,
    save: str | Path | None = None,
    formats=("svg", "png"),
    dpi: int = 200,
    title: str | None = None,
    annotate_best: bool = True,
    window: SyntrophyWindow | None = None,
    show_quantum_band: bool = False,
    floors=(),
):
    """Draw both partners against carrier pressure, shading where both pay.

    Returns ``(figure, window)`` so the numbers behind the picture are
    available without recomputing the sweep.

    ``floors`` is a sequence of :class:`~microbial_thermo.figures.floors.Floor`,
    one per partner: one ion per turnover of its own substrate, drawn as a
    dashed line on this axis. ``show_quantum_band=True`` restores the old
    shaded band from 0 to -20 kJ/mol. It is off by default since
    10 December 2026 because it sits at one quantum per reaction *as
    written*, per electron pair here, which is what neither organism turns
    over.
    """
    import matplotlib.pyplot as plt

    if window is None:
        window = syntrophy_window(producer, consumer, carrier, low, high, points)
    quantum = as_magnitude(energy_quantum or DEFAULT_BIOLOGICAL_ENERGY_QUANTUM, KJ_PER_MOL_STR)

    figure, ax = plt.subplots(figsize=figsize)

    if window.exists:
        ax.axvspan(
            window.low,
            window.high,
            color=PALETTE["exergonic"],
            alpha=0.13,
            zorder=0,
            label=f"both exergonic ({window.decades:.1f} decades)",
        )

    ax.semilogx(
        window.pressures,
        window.producer_delta_g,
        color=PALETTE["oxidation"],
        linewidth=2.2,
        label=producer_label,
        zorder=4,
    )
    ax.semilogx(
        window.pressures,
        window.consumer_delta_g,
        color=PALETTE["reduction"],
        linewidth=2.2,
        label=consumer_label,
        zorder=4,
    )

    # Zero line plus the band where a reaction is exergonic but too weakly so
    # to be worth anything to a cell. The band is per reaction as written, so
    # a caller drawing per-organism floors instead can leave it off.
    if show_quantum_band:
        add_energy_quantum_band(ax, energy_quantum or DEFAULT_BIOLOGICAL_ENERGY_QUANTUM)
    else:
        ax.axhline(0.0, color=PALETTE["annotation"], linewidth=1.0, zorder=2)
    draw_floors(ax, floors)

    if window.exists:
        for edge in (window.low, window.high):
            ax.axvline(
                edge,
                color=PALETTE["exergonic"],
                linewidth=1.0,
                linestyle=":",
                zorder=3,
            )

    if annotate_best and window.exists:
        pressure, shared = window.best_shared
        ax.plot(
            [pressure],
            [shared],
            marker="o",
            markersize=6,
            color=PALETTE["annotation"],
            zorder=6,
        )
        inside_quantum = " — inside the quantum" if show_quantum_band and shared > quantum else ""
        ax.annotate(
            f"best either partner can be guaranteed:\n"
            f"{shared:.1f} kJ/mol at {pressure:.1e} bar{inside_quantum}",
            xy=(pressure, shared),
            # Above the crossing: on an X-shaped plot that wedge is the one
            # reliably empty, whatever the partners are.
            xytext=(0, 58),
            textcoords="offset points",
            fontsize=SIZES["annotation"],
            color=PALETTE["annotation"],
            ha="center",
            va="bottom",
            arrowprops={
                "arrowstyle": "-",
                "color": PALETTE["muted"],
                "linewidth": 0.8,
            },
            zorder=6,
        )

    ax.set_xlabel(_carrier_label(window.carrier), fontsize=SIZES["potential"])
    ax.set_ylabel(
        f"ΔG (kJ/mol per {window.n_electrons:g} e$^-$)",
        fontsize=SIZES["potential"],
    )
    ax.grid(axis="y", color=PALETTE["grid"], linewidth=0.6, zorder=0)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(
        fontsize=SIZES["annotation"],
        frameon=False,
        loc="upper left",
        bbox_to_anchor=(0.0, -0.13),
        ncol=2,
    )

    if title is None:
        title = "The syntrophic window"
        if window.exists:
            title += (
                f"\n{window.low:.1e} to {window.high:.1e} bar — {window.decades:.1f} decades wide"
            )
        else:
            title += " — none at these conditions"
    ax.set_title(title, fontsize=SIZES["title"], pad=12)

    notice = _footnotes(producer, consumer)
    if notice is not None:
        figure.text(
            0.5,
            0.005,
            notice,
            fontsize=SIZES["annotation"] - 1,
            color=PALETTE["endergonic"],
            ha="center",
            va="bottom",
            wrap=True,
        )

    figure.tight_layout()
    if save is not None:
        base = Path(save)
        if base.parent != Path(""):
            base.parent.mkdir(parents=True, exist_ok=True)
        for suffix in formats:
            figure.savefig(
                base.with_suffix(f".{suffix}"),
                format=suffix,
                dpi=dpi,
                bbox_inches="tight",
            )
    return figure, window


#: Pinned so a re-export is byte-identical when nothing has changed; see
#: :data:`~microbial_thermo.figures.explorer.EXPLORER_DIV_ID`.
SYNTROPHY_DIV_ID = "syntrophy-window"


def plot_syntrophy_interactive(
    producer,
    consumer,
    carrier: str = DEFAULT_CARRIER,
    producer_label: str = "producer — needs the carrier low",
    consumer_label: str = "consumer — needs the carrier high",
    low: float = 1e-10,
    high: float = 1.0,
    points: int = 61,
    energy_quantum=None,
    window: SyntrophyWindow | None = None,
    show_quantum_band: bool = False,
    save_html: str | Path | None = None,
    title: str | None = None,
    floors=(),
):
    """The syntrophic window as a Plotly figure. Returns ``(figure, window)``.

    The same curves, shading and best-shared point as
    :func:`plot_syntrophy_window`, as a self-contained page with hover. Labels
    are plain text: Plotly prints matplotlib mathtext literally.
    ``show_quantum_band`` and ``floors`` are as for :func:`plot_syntrophy_window`.
    """
    import plotly.graph_objects as go

    from .explorer import SVG_CONFIG

    if window is None:
        window = syntrophy_window(producer, consumer, carrier, low, high, points)
    quantum = as_magnitude(energy_quantum or DEFAULT_BIOLOGICAL_ENERGY_QUANTUM, KJ_PER_MOL_STR)
    carrier_text = _carrier_label(window.carrier)
    unit = f"kJ/mol per {window.n_electrons:g} e⁻"

    figure = go.Figure()
    for values, label, colour in (
        (window.producer_delta_g, producer_label, PALETTE["oxidation"]),
        (window.consumer_delta_g, consumer_label, PALETTE["reduction"]),
    ):
        figure.add_trace(
            go.Scatter(
                x=window.pressures,
                y=values,
                mode="lines",
                name=label,
                line={"color": colour, "width": 2.5},
                hovertemplate=f"%{{x:.2e}} bar<br>ΔG %{{y:.1f}} {unit}<extra>{label}</extra>",
            )
        )

    figure.add_hline(y=0.0, line={"color": PALETTE["annotation"], "width": 1})
    if show_quantum_band:
        figure.add_hrect(
            y0=min(0.0, quantum),
            y1=max(0.0, quantum),
            fillcolor=PALETTE["quantum_band"],
            opacity=0.18,
            line_width=0,
            annotation_text="below the biological energy quantum",
            annotation_position="bottom left",
            annotation={"font": {"size": 10, "color": PALETTE["muted"]}},
        )

    if window.exists:
        figure.add_vrect(
            x0=window.low,
            x1=window.high,
            fillcolor=PALETTE["exergonic"],
            opacity=0.13,
            line_width=0,
            annotation_text=f"both exergonic ({window.decades:.1f} decades)",
            annotation_position="top",
            annotation={"font": {"size": 11, "color": PALETTE["annotation"]}},
        )
        pressure, shared = window.best_shared
        figure.add_trace(
            go.Scatter(
                x=[pressure],
                y=[shared],
                mode="markers",
                name="best either partner can be guaranteed",
                marker={"size": 9, "color": PALETTE["annotation"]},
                hovertemplate=(
                    f"best shared: %{{y:.1f}} {unit}<br>at %{{x:.1e}} bar<extra></extra>"
                ),
            )
        )
    draw_floors_plotly(figure, floors)

    if title is None:
        title = "The syntrophic window"
        if window.exists:
            title += (
                f"<br><sub>{window.low:.1e} to {window.high:.1e} bar — "
                f"{window.decades:.1f} decades wide</sub>"
            )
        else:
            title += "<br><sub>none at these conditions</sub>"

    figure.update_layout(
        template="simple_white",
        title=title,
        xaxis={"title": {"text": carrier_text}, "type": "log", "exponentformat": "power"},
        yaxis={"title": {"text": f"ΔG ({unit})"}},
        legend={"orientation": "h", "yanchor": "top", "y": -0.18, "x": 0.0},
        margin={"l": 70, "r": 30, "t": 90, "b": 110},
        hovermode="closest",
    )

    if save_html is not None:
        path = Path(save_html).with_suffix(".html")
        path.parent.mkdir(parents=True, exist_ok=True)
        figure.write_html(path, include_plotlyjs=True, config=SVG_CONFIG, div_id=SYNTROPHY_DIV_ID)
    return figure, window

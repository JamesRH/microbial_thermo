r"""Redox-cycle diagrams: an element's forms by oxidation state, with arrows.

Formal oxidation state is the vertical axis. Each form of the element is a
node on the centre line at its oxidation state (two forms at one state are
stacked about it). Each step is one couple, drawn as an arrow that leaves
its node sideways, runs along a vertical lane, and comes back in:

* **oxidative** steps run up, in lanes to the right;
* **reductive** steps run down, in lanes to the left.

So the right half of the figure is the oxidative branch of the cycle and the
left half the reductive branch, after the familiar nitrogen-cycle drawings.
A couple used both ways appears once on each side.

Each arrow carries its half reaction's potential and the electrons it moves,
as on the redox tower:

$$E = -\frac{\Delta G_\mathrm{half}}{nF}$$

By default this is :math:`E^{\circ\prime}`, every species at unit activity
and protons at the pH, the tower's convention. With ``primed=False`` it is E
under the full :class:`~microbial_thermo.conditions.Conditions`,
concentrations included. There is no ΔG on a step: a half reaction has none
until it is paired with a partner couple. There are no enzyme or gene names.
The steps are in ``data/redox_cycles.yaml``.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from importlib import resources
from pathlib import Path

import numpy as np
import yaml

from ..conditions import Conditions
from ..exceptions import MicrobialThermoError
from .basis import pretty
from .style import PALETTE, SIZES, unverified_notice

__all__ = [
    "CYCLES",
    "CycleStep",
    "CycleSteps",
    "cycle_steps",
    "assign_lanes",
    "interactive_cycle",
    "node_positions",
    "plot_redox_cycle",
]


@lru_cache(maxsize=1)
def _cycle_data() -> dict:
    text = resources.files("microbial_thermo.data").joinpath("redox_cycles.yaml").read_text()
    return yaml.safe_load(text)


#: Cycle names and their elements, in the order the data file gives them.
CYCLES = {name: entry["element"] for name, entry in _cycle_data().items()}


@dataclass(frozen=True)
class CycleStep:
    """One arrow on a cycle, with its potential at some conditions."""

    reduced: str
    oxidized: str
    branch: str  # "oxidative" or "reductive"
    reduced_state: float
    oxidized_state: float
    n_electrons: float
    potential_v: float
    equation: str

    @property
    def start(self) -> tuple:
        """The (name, oxidation state) the arrow leaves."""
        if self.branch == "oxidative":
            return self.reduced, self.reduced_state
        return self.oxidized, self.oxidized_state

    @property
    def end(self) -> tuple:
        """The (name, oxidation state) the arrow arrives at."""
        if self.branch == "oxidative":
            return self.oxidized, self.oxidized_state
        return self.reduced, self.reduced_state

    @property
    def label(self) -> str:
        return f"{self.potential_v:+.2f} V · {self.n_electrons:g} e⁻"


def _cycle_entry(cycle: str) -> dict:
    data = _cycle_data()
    if cycle in data:
        return data[cycle]
    for entry in data.values():
        if entry["element"] == cycle:
            return entry
    raise MicrobialThermoError(f"no redox cycle {cycle!r}; known: {', '.join(data)}")


class CycleSteps(list):
    """The steps of a cycle, plus ``skipped``: ``(couple label, reason)`` for
    each step that has no data at the requested conditions."""

    skipped: list


def cycle_steps(
    cycle: str,
    conditions: Conditions | None = None,
    primed: bool = True,
    backend=None,
    skip_unavailable: bool = True,
) -> CycleSteps:
    """Every step of ``cycle`` (a name such as ``"nitrogen"`` or a symbol).

    Potentials are :math:`E^{\\circ\\prime}` at the conditions' pH and
    temperature when ``primed``, otherwise E with the conditions'
    concentrations and partial pressures.

    A step whose species have no data at the conditions (hydroxylamine
    exists at 25 C only) is skipped, as the tower skips it, and recorded in
    ``.skipped`` so the figure can name it; ``skip_unavailable=False``
    raises instead.
    """
    from .. import get_backend
    from ..reaction import Couple, HalfReactionResult

    backend = backend or get_backend()
    conditions = conditions or Conditions()
    entry = _cycle_entry(cycle)
    steps = CycleSteps()
    steps.skipped = []
    for step in entry["steps"]:
        couple = Couple.make(step["reduced"], step["oxidized"], step.get("key_element"))
        half = couple.half_reaction()
        result = HalfReactionResult(
            couple=couple, half=half, conditions=conditions, backend=backend
        )
        try:
            potential = result.E_standard_prime if primed else result.E
        except MicrobialThermoError as error:
            if not skip_unavailable:
                raise
            label = f"{step['oxidized']}/{step['reduced']} ({step['branch']})"
            steps.skipped.append((label, str(error).split(";")[0]))
            continue
        oxidized_state, reduced_state = half.oxidation_states()
        steps.append(
            CycleStep(
                reduced=step["reduced"],
                oxidized=step["oxidized"],
                branch=step["branch"],
                reduced_state=float(reduced_state),
                oxidized_state=float(oxidized_state),
                n_electrons=float(half.n_electrons),
                potential_v=float(potential.to("V").magnitude),
                equation=half.format("reduction"),
            )
        )
    return steps


def _node_name(name: str) -> str:
    from ..species import default_registry

    return pretty(default_registry().resolve(name).backend)


#: Layout, in data units (one unit is one oxidation state vertically).
_NODE_HALF_WIDTH = 0.55  # where a leg meets a node box
_LEG_OFFSET = 0.13  # a leg leaves above, and arrives below, the node's centre
_LANE_GAP = 1.25  # between lanes, wide enough for a label
_STACK = 0.42  # between two forms at the same oxidation state


def node_positions(steps) -> dict:
    """``{name: y}``: each form at its oxidation state.

    Forms sharing a state are stacked about it, :data:`_STACK` apart, in the
    order they first appear; the axis tick stays at the true state.
    """
    states = {}
    for step in steps:
        states.setdefault(step.reduced, step.reduced_state)
        states.setdefault(step.oxidized, step.oxidized_state)
    by_state = {}
    for name, state in states.items():
        by_state.setdefault(state, []).append(name)
    positions = {}
    for state, names in by_state.items():
        for i, name in enumerate(names):
            positions[name] = state + _STACK * (i - 0.5 * (len(names) - 1))
    return positions


def assign_lanes(steps, positions) -> list:
    """A lane number (1 = innermost) for each step, packed per branch.

    Steps are placed shortest first, each in the innermost lane where its
    vertical run overlaps no run already there. Two steps meeting at a node
    can share a lane, because one leg arrives below the node and the other
    leaves above it.
    """
    order = sorted(
        range(len(steps)),
        key=lambda i: abs(positions[steps[i].end[0]] - positions[steps[i].start[0]]),
    )
    occupied = {"oxidative": {}, "reductive": {}}
    lanes = [0] * len(steps)
    for i in order:
        low, high = sorted(_run(steps[i], positions))
        lane = 1
        while any(
            low < b - 1e-9 and a < high - 1e-9 for a, b in occupied[steps[i].branch].get(lane, ())
        ):
            lane += 1
        occupied[steps[i].branch].setdefault(lane, []).append((low, high))
        lanes[i] = lane
    return lanes


def _run(step, positions) -> tuple:
    """The y where the arrow leaves its start node and arrives at its end."""
    y0, y1 = positions[step.start[0]], positions[step.end[0]]
    direction = np.sign(y1 - y0)
    return y0 + _LEG_OFFSET * direction, y1 - _LEG_OFFSET * direction


def lane_x(branch: str, lane: int) -> float:
    side = 1.0 if branch == "oxidative" else -1.0
    return side * (_NODE_HALF_WIDTH + _LANE_GAP * (lane - 0.4))


def _label_y(run, crossings) -> float:
    """Where on a lane segment to put its label.

    The middle, unless a leg of an outer lane crosses there; then the point
    of the segment farthest from every crossing leg and from its own ends.
    """
    low, high = sorted(run)
    candidates = (
        np.linspace(low + 0.2, high - 0.2, 21) if high - low > 0.4 else [0.5 * (low + high)]
    )
    middle = 0.5 * (low + high)
    if not crossings or min(abs(middle - y) for y in crossings) > 0.3:
        return middle
    # Keep clear of the segment's own ends too, where its legs turn.
    avoid = [*crossings, low, high]
    return float(max(candidates, key=lambda y: (min(abs(y - c) for c in avoid), -abs(y - middle))))


def _arrow(ax, step, positions, lane: int, colour: str, crossings=()) -> tuple:
    """Out from the start node, along the lane, back into the end node.

    ``crossings`` are the y of outer lanes' legs that cross this lane; the
    label keeps clear of them. Returns the label position.
    """
    from matplotlib.patches import FancyArrowPatch
    from matplotlib.path import Path as MplPath

    side = 1.0 if step.branch == "oxidative" else -1.0
    edge = side * _NODE_HALF_WIDTH
    x = lane_x(step.branch, lane)
    y0, y1 = _run(step, positions)
    vertices = [(edge, y0), (x, y0), (x, y1), (edge, y1)]
    codes = [MplPath.MOVETO] + [MplPath.LINETO] * 3
    ax.add_patch(
        FancyArrowPatch(
            path=MplPath(vertices, codes),
            arrowstyle="-|>",
            mutation_scale=12,
            color=colour,
            linewidth=1.5,
            joinstyle="round",
            zorder=2,
        )
    )
    middle = (x, _label_y((y0, y1), crossings))
    ax.text(
        middle[0],
        middle[1],
        step.label,
        ha="center",
        va="center",
        fontsize=SIZES["annotation"],
        color=colour,
        bbox={"facecolor": "white", "alpha": 0.95, "edgecolor": "none", "pad": 1.2},
        zorder=3,
    )
    return middle


def plot_redox_cycle(
    cycle: str,
    conditions: Conditions | None = None,
    primed: bool = True,
    steps=None,
    figsize=None,
    save: str | Path | None = None,
    formats=("svg", "png"),
    dpi: int = 200,
    title: str | None = None,
    ax=None,
):
    """Draw one element's redox cycle. Returns ``(figure, steps)``."""
    import matplotlib.pyplot as plt

    conditions = conditions or Conditions()
    entry = _cycle_entry(cycle)
    steps = steps if steps is not None else cycle_steps(cycle, conditions, primed)
    positions = node_positions(steps)
    lanes = assign_lanes(steps, positions)
    states = sorted({s.reduced_state for s in steps} | {s.oxidized_state for s in steps})
    reach = abs(lane_x("oxidative", max(lanes))) + 0.75

    owns_figure = ax is None
    if ax is None:
        span = states[-1] - states[0]
        figure, ax = plt.subplots(figsize=figsize or (1.2 + 0.85 * 2 * reach, 2.6 + 0.62 * span))
    else:
        figure = ax.figure

    for step, lane in zip(steps, lanes, strict=True):
        colour = PALETTE["oxidation"] if step.branch == "oxidative" else PALETTE["reduction"]
        crossings = [
            y
            for other, other_lane in zip(steps, lanes, strict=True)
            if other.branch == step.branch and other_lane > lane
            for y in _run(other, positions)
        ]
        _arrow(ax, step, positions, lane, colour, crossings)

    for name, y in positions.items():
        ax.text(
            0.0,
            y,
            _node_name(name),
            ha="center",
            va="center",
            fontsize=SIZES["annotation"] + 2,
            color=PALETTE["annotation"],
            bbox={"facecolor": "white", "edgecolor": PALETTE["muted"], "boxstyle": "round,pad=0.3"},
            zorder=4,
        )

    ax.set_yticks(states)
    ax.set_yticklabels([f"{s:+g}" if s else "0" for s in states])
    ax.set_ylim(states[0] - 0.7, states[-1] + 0.9)
    ax.set_xlim(-reach, reach)
    ax.set_xticks([])
    ax.set_ylabel(f"oxidation state of {entry['element']}", fontsize=SIZES["potential"])
    for side, text, colour in (
        (-1, "reductive branch ↓", PALETTE["reduction"]),
        (1, "oxidative branch ↑", PALETTE["oxidation"]),
    ):
        ax.text(
            side * (reach - 0.1),
            states[-1] + 0.65,
            text,
            color=colour,
            fontsize=SIZES["potential"],
            ha="right" if side > 0 else "left",
            va="center",
        )
    for spine in ("top", "right", "bottom"):
        ax.spines[spine].set_visible(False)

    which = "E°′ (unit activities)" if primed else "E at the given activities"
    ax.set_title(
        title
        or f"{entry['element']} redox cycle · {which} · pH {conditions.pH:g} · "
        f"{conditions.temperature_c:g} °C\neach arrow: its couple's potential (V) · "
        "electrons in the half reaction as written",
        fontsize=SIZES["title"] - 1,
        pad=10,
    )
    skipped = getattr(steps, "skipped", [])
    if skipped:
        names = sorted({label.split(" (")[0] for label, _ in skipped})
        ax.text(
            0.0,
            -0.02,
            f"not drawn, no data at {conditions.temperature_c:g} °C: " + ", ".join(names),
            transform=ax.transAxes,
            ha="left",
            va="top",
            fontsize=SIZES["annotation"],
            color=PALETTE["muted"],
        )
    # NH2OH is hand-entered and unverified; the tower footnotes it, so this
    # figure does too (SPEC 2.1).
    from ..species import default_registry

    registry = default_registry()
    notice = unverified_notice(registry.resolve(name).backend for name in positions)
    if notice:
        ax.text(
            0.0,
            -0.06 if skipped else -0.02,
            notice,
            transform=ax.transAxes,
            ha="left",
            va="top",
            fontsize=SIZES["annotation"] - 1,
            color=PALETTE["endergonic"],
            wrap=True,
        )
    if owns_figure:
        figure.tight_layout()

    if save is not None:
        base = Path(save)
        if base.parent != Path(""):
            base.parent.mkdir(parents=True, exist_ok=True)
        for suffix in formats:
            figure.savefig(
                base.with_suffix(f".{suffix}"), format=suffix, dpi=dpi, bbox_inches="tight"
            )
    return figure, steps


def interactive_cycle(
    cycle: str,
    initial_ph: float = 7.0,
    initial_temperature: float = 25.0,
    initial_log_activity: float = 0.0,
    figsize=None,
):
    """The cycle under sliders for pH, temperature and log activity.

    At log activity 0 the potentials are :math:`E^{\\circ\\prime}`, the
    tower's. Any other value sets every dissolved form of the cycle to that
    activity and draws E. Needs ipywidgets and a live kernel. Returns the
    widget box, which Jupyter shows when it is a cell's last line, as
    ``interactive_element`` does.
    """
    import ipywidgets as widgets
    import matplotlib.pyplot as plt

    from .widget_output import show_in_output

    names = {s[key] for s in _cycle_entry(cycle)["steps"] for key in ("reduced", "oxidized")}
    ph = widgets.FloatSlider(value=initial_ph, min=0.0, max=14.0, step=0.25, description="pH")
    temperature = widgets.FloatSlider(
        value=initial_temperature, min=2.0, max=80.0, step=1.0, description="T (°C)"
    )
    activity = widgets.FloatSlider(
        value=initial_log_activity, min=-9.0, max=0.0, step=0.5, description="log a"
    )
    output = widgets.Output()

    def redraw(_change=None):
        log_a = activity.value
        conditions = Conditions(
            temperature_c=temperature.value,
            pH=ph.value,
            concentrations={name: 10.0**log_a for name in names} if log_a else {},
        )
        figure, _ = plot_redox_cycle(cycle, conditions, primed=not log_a, figsize=figsize)
        show_in_output(output, figure)
        plt.close(figure)

    for slider in (ph, temperature, activity):
        slider.observe(redraw, names="value")
    redraw()
    return widgets.VBox([widgets.HBox([ph, temperature, activity]), output])

# ---
# jupyter:
#   jupytext:
#     formats: ipynb,py:percent
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.19.5
#   kernelspec:
#     display_name: microbial-thermo
#     language: python
#     name: microbial-thermo
# ---

# %% [markdown]
# # 2. The redox tower, and how conditions change the energy
#
# Standard-state values say what is *possible*. This notebook is about the gap
# between that and what actually pays in a real environment.

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np

import microbial_thermo as mt

warnings.filterwarnings("ignore", category=UserWarning)

conditions = mt.Conditions(temperature_c=25.0, pH=7.0)

# %% [markdown]
# ## The reference couples
#
# Potentials are computed at the pH and temperature asked for, so this table is
# not a pH 7 snapshot — change the conditions and the numbers move.

# %%
from microbial_thermo.tower import tower_table

tower_table(conditions)

# %% [markdown]
# Compare against pH 5 to see the proton-coupled couples shift while
# Fe(III)/Fe(II) stays put:

# %%
tower_table(mt.Conditions(temperature_c=25.0, pH=5.0))

# %% [markdown]
# ## Drawing the tower
#
# The tower is normalised to an electron pair. That is what makes the energy
# scale bar exact: with *n* fixed, $\Delta G = -nF\Delta E$, so a *difference*
# in potential converts to kJ/mol by the constant $2F$ = 192.97 kJ mol⁻¹ V⁻¹.
#
# Read a reaction's yield straight off the figure by comparing the length of
# the donor-to-acceptor arrow against the scale bar.

# %%
from microbial_thermo.figures import plot_redox_tower

reaction = mt.Reaction.from_couples(
    donor=("H2(g)", "H+"), acceptor=("HS-", "SO4-2"), conditions=conditions
)
plot_redox_tower(reaction)
plt.show()

# %% [markdown]
# Note the scale bar is a *bar*, not an axis. An absolute kJ/mol axis would
# imply each couple has an absolute free energy; only differences between
# couples carry energy.

# %% [markdown]
# ### The tower is not a fixed table
#
# Printed towers invite the reading that these potentials are constants. They
# are not, and the couples do not move together. Three things shift them:
#
# * **pH**, through the protons in the half reaction — $-59.16 \times (\text{H}^+/n)$ mV
#   per pH unit at 25 °C. Fe(III)/Fe(II) has no protons and does not move at all.
# * **temperature**, through every formation energy.
# * **the oxidised:reduced activity ratio**, by $(RT/nF)\ln(\text{ratio})$ — so a
#   one-electron couple swings eight times as far as an eight-electron one.
#
# Build the grid once, then move the sliders. Nothing calls the backend while
# a slider moves; pH and temperature are looked up and the ratio is applied in
# closed form.

# %%
from microbial_thermo.tower import tower_grid

grid = tower_grid(
    ph_values=tuple(x / 2 for x in range(-2, 29)),  # pH -1 to 14 by 0.5
    temperature_values=(4.0, 25.0, 55.0),
)
print(
    f"{len(grid.labels)} couples over {len(grid.ph_values)} pH x "
    f"{len(grid.temperature_values)} temperatures"
)

# %% [markdown]
# The sliders below need a live kernel. If you are reading this notebook on
# GitHub the cell will look empty — open it in JupyterLab, or use the exported
# HTML at the end of this section, which needs no kernel at all.

# %%
from microbial_thermo.figures import interactive_tower

interactive_tower(grid)

# %% [markdown]
# The crossing worth hunting for: at pH 7 and 25 °C oxygen sits above iron.
# Raise the ferric:ferrous ratio past about $10^{1.5}$ and iron overtakes it,
# because a one-electron couple moves twice as fast per decade as the
# two-electron oxygen couple.

# %%
for log_ratio in (0, 1, 2):
    order = [row[0] for row in grid.entries_at(7.0, 25.0, 10.0**log_ratio)]
    iron_wins = order.index("Fe3+/Fe2+") > order.index("O2/H2O")
    print(f"ratio 10^{log_ratio}: {'iron' if iron_wins else 'oxygen'} is the stronger oxidant")

# %% [markdown]
# The same grid exports to a standalone HTML file. The sliders are rebuilt in
# JavaScript there and the Nernst shift is redone in the page, so it keeps
# working with no kernel behind it — hand it to a student as a single file.

# %%
from microbial_thermo.figures import plot_interactive_tower

plot_interactive_tower(grid, save_html="tower_interactive")
print("wrote tower_interactive.html")

# %% [markdown]
# ## Standard state is a fiction
#
# $\Delta G^{\circ\prime}$ puts hydrogen at 1 bar. Real hydrogen in a sediment
# is nanomolar. Sweeping it shows where methanogenesis stops paying.

# %%
from microbial_thermo.sweep import partial_pressure_axis, sweep

realistic = mt.Conditions(
    temperature_c=25.0,
    pH=7.0,
    activity_model="ideal",
    partial_pressures={"H2(g)": 1e-4},
)
methanogenesis = mt.Reaction.from_couples(
    donor=("H2(g)", "H+"), acceptor=("methane", "CO2(aq)"), conditions=realistic
)

result = sweep(methanogenesis, partial_pressure_axis("H2(g)"))
frame = result.to_frame()
frame.iloc[::4]

# %% [markdown]
# Exergonic is not the same as enough. A cell conserves energy by pumping
# ions (H⁺ or Na⁺) across its membrane, and one ion costs about
# **−20 kJ/mol** (Schink 1997). A cell cannot pump a fraction of an ion, so
# the least it can live on is one ion per turnover of its own substrate. A
# methanogen makes one CH₄ per 8 e⁻, so per 2 e⁻ — the axis below — one ion
# per CH₄ is only a quarter of that: **−5 kJ/mol**. The library reads the
# turnover species from its catalogue (`turnover:` in `reactions.yaml`).

# %%
from microbial_thermo.figures.floors import draw_floors, floor_for
from microbial_thermo.library import ion_floor

methanogen_floor = floor_for(methanogenesis, "methane", "methanogen", colour="#2B6CB0", name="CH₄")
pressures = result.axis.values


def pressure_where(level):
    """The H2 pressure at which the curve reaches ``level``, interpolated in
    log pressure, in which the curve is a straight line. ΔG falls as H2
    rises, so the arrays are reversed for np.interp."""
    return 10 ** np.interp(level, result.delta_g[::-1], np.log10(pressures)[::-1])


exergonic_from = pressure_where(0.0)
one_ion_from = pressure_where(methanogen_floor.value)

fig, ax = plt.subplots(figsize=(7, 4.5))
ax.semilogx(pressures, result.delta_g, marker="o", markersize=4)
ax.axhline(0, color="black", linewidth=1)
draw_floors(ax, [methanogen_floor])
ax.set_xlabel("$p_{H_2}$ (bar)")
ax.set_ylabel("ΔG (kJ/mol per 2 e$^-$)")
ax.set_title("Hydrogenotrophic methanogenesis against hydrogen partial pressure")
plt.show()
print(f"floor: {ion_floor(methanogenesis, 'methane'):g} kJ/mol per 2 e-")
print(f"exergonic above {exergonic_from:.1e} bar; one ion per CH4 above {one_ion_from:.1e} bar")

# %% [markdown]
# The curve crosses zero near $4 \times 10^{-6}$ bar, but it pays for one ion
# per CH₄ only above about $3 \times 10^{-5}$ bar — almost a decade more
# hydrogen. That is why methanogens and their syntrophic partners have to
# keep hydrogen so low, and why the two cannot both be comfortable at once.

# %% [markdown]
# ### The syntrophic window
#
# That last claim is worth drawing rather than asserting. A propionate
# oxidiser *releases* hydrogen and is poisoned by it; its methanogenic partner
# *consumes* hydrogen and needs enough to work with. Put both on one axis and
# the overlap where each is exergonic is the only place the partnership can
# live.

# %%
from microbial_thermo.figures import plot_syntrophy_window
from microbial_thermo.figures.floors import floor_for_metabolism
from microbial_thermo.library import metabolism, reaction

sediment = mt.Conditions(
    temperature_c=25.0,
    pH=7.0,
    activity_model="ideal",
    partial_pressures={"H2(g)": 1e-5},
    concentrations={
        "Propanoate(aq)": 1e-4,
        "Acetate": 1e-4,
        "HCO3-": 2e-3,
        "CO2(aq)": 1e-3,
        "Methane(aq)": 1e-4,
    },
)

producer = reaction("syntrophic_propionate_oxidation", sediment)
consumer = reaction("hydrogenotrophic_methanogenesis", sediment)

floors = [
    floor_for_metabolism(
        "syntrophic_propionate_oxidation",
        producer,
        "propionate oxidiser",
        colour="#C0504D",
        species_name="propionate",
    ),
    floor_for_metabolism(
        "hydrogenotrophic_methanogenesis",
        consumer,
        "methanogen",
        colour="#2B6CB0",
        species_name="CH₄",
    ),
]
figure, window = plot_syntrophy_window(
    producer,
    consumer,
    producer_label="propionate oxidation (Syntrophobacter)",
    consumer_label="hydrogenotrophic methanogenesis",
    floors=floors,
)
plt.show()

# %%
print(f"window: {window.low:.2e} to {window.high:.2e} bar H2")
print(f"width : {window.decades:.2f} decades")
pressure, shared = window.best_shared
print(f"at best, the worse-off partner gets {shared:.1f} kJ/mol per 2 e- (at {pressure:.1e} bar)")

# %% [markdown]
# Both partners are normalised to the same electron pair, which is what makes
# one shared y axis legitimate; the figure refuses to draw partners that are
# not.
#
# But an electron pair is not what either organism turns over. The
# propionate oxidiser moves 6 e⁻ per propionate, the methanogen 8 per CH₄, so
# per 2 e⁻ one ion is worth −6.7 kJ/mol to the first and −5 to the second.
# Those are the two dashed floors. Count the energy in ions per turnover
# instead:

# %%
moved = {
    "propionate oxidiser": metabolism("syntrophic_propionate_oxidation").turnovers(producer),
    "methanogen": metabolism("hydrogenotrophic_methanogenesis").turnovers(consumer),
}
# Where the two curves cross, interpolated in log pressure. The difference
# rises with H2: the producer gets worse, the consumer better.
log_p = np.log10(window.pressures)
log_cross = np.interp(0.0, window.producer_delta_g - window.consumer_delta_g, log_p)
at_cross = np.interp(log_cross, log_p, window.producer_delta_g)  # both curves, here
print(
    f"where the curves cross ({10**log_cross:.2e} bar, {at_cross:.2f} kJ per 2 e- each): "
    f"{at_cross / (-20.0 * moved['propionate oxidiser']):.2f} ions per propionate, "
    f"{at_cross / (-20.0 * moved['methanogen']):.2f} per CH4"
)
even_pressure, even = window.even_ions(moved["propionate oxidiser"], moved["methanogen"])
print(f"split evenly per ion: {even:.2f} ions each, at {even_pressure:.2e} bar")
consumer_above, producer_below = window.ion_thresholds(
    moved["propionate oxidiser"], moved["methanogen"]
)
print(f"the methanogen clears one ion per CH4 above {consumer_above:.2e} bar")
print(f"the propionate oxidiser clears one per propionate below {producer_below:.2e} bar")

# %% [markdown]
# Where the curves cross, the methanogen gets a little over one ion per CH₄
# and the propionate oxidiser only about 0.8 per propionate. Shifting the
# hydrogen to treat them evenly gives each about 0.95. And **no hydrogen
# pressure pays both one ion per turnover**: the methanogen needs more than
# about 1.8 × 10⁻⁵ bar, the propionate oxidiser less than about
# 1.4 × 10⁻⁵ bar. The two requirements miss each other by a tenth of a
# decade.
#
# Syntrophs are not merely thermodynamically tight. On this reckoning one of
# the two partners cannot pump a whole ion per turnover however the hydrogen
# is shared. Real syntrophic cultures do grow under conditions like these
# (Jackson & McInerney 2002 found them degrading substrate to near
# ΔG′ = 0 overall), which suggests some ions cost less than 20 kJ — for
# example where an ATP synthase uses more ions per ATP.

# %% [markdown]
# ## Temperature
#
# pyGCC gives real temperature dependence rather than a van 't Hoff
# approximation, over 0.01 to 100 °C.

# %%
from microbial_thermo.sweep import temperature_axis

warm = sweep(methanogenesis, temperature_axis())
fig, ax = plt.subplots(figsize=(7, 4))
ax.plot(warm.axis.values, warm.delta_g)
ax.set_xlabel("temperature (°C)")
ax.set_ylabel("ΔG (kJ/mol per 2 e$^-$)")
ax.set_title("Temperature dependence at fixed composition")
plt.show()

# %% [markdown]
# ## The interactive explorer
#
# Pick the x-axis variable from the dropdown. Writing it to HTML gives a
# self-contained file — dropdown, hover and the SVG download button all work
# with no Python behind it, so it can be handed to students directly.

# %%
from microbial_thermo.figures import plot_energy_explorer
from microbial_thermo.figures.explorer import SVG_CONFIG

figure = plot_energy_explorer(methanogenesis)
figure.show(config=SVG_CONFIG)

# %%
plot_energy_explorer(methanogenesis, save_html="explorer_methanogenesis")
print("wrote explorer_methanogenesis.html")

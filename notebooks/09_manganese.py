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
# # 9. Manganese
#
# Manganese is iron's awkward neighbour. It has more accessible oxidation
# states, its oxides are stronger oxidants, and — unlike iron — its
# intermediate states are genuinely unstable with respect to the ends. Mn(III)
# is the textbook disproportionating species, and this notebook watches it
# stop disproportionating as the pH rises.
#
# It is also the element where our data has a visible flaw, so it is where we
# look at that honestly.

# %%
import warnings

import matplotlib.pyplot as plt

import microbial_thermo as mt
from microbial_thermo.figures import (
    frost_diagram,
    latimer_diagram,
    plot_frost,
    plot_latimer,
    plot_pourbaix,
)
from microbial_thermo.figures.basis import element_grid

warnings.filterwarnings("ignore", category=UserWarning)

# %% [markdown]
# ## The ladder

# %%
ladder = latimer_diagram("Mn", pH=7.0)
ladder.to_frame()

# %%
plot_latimer("Mn", diagram=ladder)
plt.show()

# %% [markdown]
# Five rungs, two of them mixed-valence oxides. Hausmannite is Mn₃O₄ at
# **+8/3** — the manganese analogue of magnetite — and bixbyite is Mn₂O₃ at
# +III. Every step in the table is written per mole of manganese, which is
# why a bixbyite step carries half a bixbyite. Manganite (MnOOH) was offered
# at the same state as bixbyite and beaten to the rung:

# %%
ladder.alternatives

# %% [markdown]
# ## Mn(III) disproportionates, until it does not

# %%
# Frost energies are per mole of manganese; times the Mn count gives them
# per mole of mineral.
for ph in (0.0, 2.0, 4.0, 6.0, 7.0, 8.0):
    diagram = frost_diagram("Mn", pH=ph, activity=1e-6)
    atoms = {point.backend: point.entry.n_element for point in diagram.points}
    off = ", ".join(
        f"{e.species} {e.delta_g:+.1f} per Mn ({e.delta_g * atoms[e.species]:+.1f} per mole)"
        for e in diagram.disproportionation()
    )
    print(f"pH {ph:4.1f}   {off or 'nothing above the hull'}")

# %% [markdown]
# At pH 2 hausmannite is unstable by 45 kJ per mole of manganese and
# bixbyite by 30: 135 kJ per mole of Mn₃O₄, 60 per mole of Mn₂O₃. By pH 7
# those have fallen to 7 and 1.5 per manganese, 21 and 3 per mole of mineral.
# Bixbyite is then within RT (2.5 kJ/mol) of the hull, effectively at
# equilibrium. Hausmannite is close behind, and by pH 8 bixbyite is on the
# hull outright.
#
# (An earlier version of this text called the pH 7 values "inside the
# biological energy quantum". That compared a per-manganese number with a
# yardstick meant for what an organism can conserve, and per mole of
# hausmannite it is not even true. RT is the right ruler for whether a
# mineral is near equilibrium.)
#
# That is the whole reason Mn(III) is a laboratory curiosity in acid and a
# **major environmental species** at circumneutral pH: manganese(III) complexes
# are now known to be a large fraction of dissolved manganese in porewaters,
# and this is the thermodynamic room they occupy.

# %%
plot_frost("Mn", pH=2.0, activity=1e-6)
plt.show()

# %%
plot_frost("Mn", pH=7.0, activity=1e-6)
plt.show()

# %% [markdown]
# ## Where each form lives

# %%
plot_pourbaix("Mn", figsize=(8.5, 6.5))
plt.show()

# %% [markdown]
# Mn²⁺ holds nearly the whole field, with the oxides confined to the top right
# — high pH *and* strongly oxidising. Compare the iron diagram, where the
# ferric oxides take most of the space above the water line. Manganese oxides
# are harder to make and easier to reduce, which is why manganese reduction
# sits above iron reduction on the redox ladder and why manganese oxides are
# the strongest oxidant a sediment normally has after oxygen and nitrate.

# %% [markdown]
# ## Two things about the data, stated plainly
#
# ### Elemental manganese is not zero

# %%
backend = mt.get_backend()
for name in ("Mn", "Fe", "Cu", "Zn", "Ni", "As", "Se"):
    print(f"{name:3s} {backend.delta_Gf(name, 25.0).to('kJ/mol').magnitude:+.4f} kJ/mol")

# %% [markdown]
# Every elemental form should be exactly zero by definition, and every one of
# them comes out within 0.004 kJ/mol of it — except manganese, at −2.5. That
# is a database problem, not a rounding one, and **any manganese Frost or
# Latimer diagram inherits it**: 2.5 kJ/mol over the two-electron Mn²⁺/Mn step
# is about 13 mV.
#
# It affects only the metal itself, which no sediment contains, so every
# environmentally interesting number above is unaffected. It is recorded here
# rather than quietly corrected, because a silently patched database is worse
# than a documented flaw.

# %% [markdown]
# ### Manganite has one temperature

# %%
grid = element_grid("Mn", temperatures=(10.0, 25.0, 40.0))
print("on the interactive grid:", grid.species)
for name, why in grid.dropped:
    print(f"\ndropped: {name}\n  {why}")

# %% [markdown]
# Manganite carries a single log K, at 25 °C, so it can be on the static 25 °C
# diagram and cannot be on one with a temperature slider. A phase that appears
# and vanishes as a slider moves is a different diagram each time, not the
# same diagram at new conditions — so it is dropped from the whole grid and
# named on the figure.
#
# Ask for the default manganese ladder away from 25 °C and the library
# refuses rather than dropping a phase quietly:

# %%
from microbial_thermo.exceptions import OutOfRangeError

try:
    latimer_diagram("Mn", pH=7.0, temperature_c=2.0)
except OutOfRangeError as exc:
    print("refused:", exc)

# %% [markdown]
# The fix is to say which species you mean — the grid has already worked out
# which ones survive the whole temperature range:

# %%
for temperature in (2.0, 25.0, 60.0):
    steps = latimer_diagram(
        "Mn", species=list(grid.species), pH=7.0, temperature_c=temperature
    ).steps
    chain = "  ".join(f"{s.potential:+.3f}" for s in steps)
    print(f"{temperature:5.1f} °C   {chain}")

# %% [markdown]
# ## The cycle
#
# The same forms, arranged by what organisms do with them. Oxidation state is
# the vertical axis; oxidative steps run up on the right, reductive steps down
# on the left, so a couple used both ways appears once on each side. Each
# arrow carries its couple's potential, E°′ at pH 7 as on the redox tower,
# and the electrons in its half reaction. There is no ΔG on a step: a half
# reaction has none until it is paired with a partner.

# %%
from microbial_thermo.figures import interactive_cycle, plot_redox_cycle

plot_redox_cycle("manganese")
plt.show()

# %% [markdown]
# One couple, MnO₂/Mn²⁺ at +0.40 V, run up by manganese oxidisers and down
# by manganese reducers. It sits about 0.4 V below O₂/H₂O, which is why
# manganese oxide is the next acceptor down after oxygen and nitrate in a
# sediment.
#
# There is no Bjerrum plot for manganese, for the same reason as iron: its
# dissolved forms here are bare cations.
#
# Under sliders: at log *a* = 0 the arrows show E°′; move it and every
# dissolved form of the cycle is set to that activity, and the arrows show E.

# %%
interactive_cycle("manganese")

# %% [markdown]
# ## Who lives on each step

# %%
conditions = mt.Conditions(temperature_c=25.0, pH=7.0)
table = mt.energy_table(conditions).set_index("name")
table.loc[
    [
        "manganese_oxidation_oxygen",
        "manganese_reduction_acetate",
        "manganese_reduction_hydrogen",
    ]
][["label", "dG per 2 e- (kJ/mol)", "reaction"]]

# %% [markdown]
# Put manganese reduction beside iron reduction on the same donor and the
# redox zonation stops being a list to memorise:

# %%
for name in ("manganese_reduction_hydrogen", "goethite_reduction_hydrogen"):
    print(
        f"{table.loc[name, 'label']:44s} {table.loc[name, 'dG per 2 e- (kJ/mol)']:+7.1f} kJ/mol per 2 e-"
    )

# %% [markdown]
# Hydrogen against manganese oxide pays about −157 kJ/mol per 2 e⁻; hydrogen against
# goethite does not pay at all at standard state. That gap is why manganese is
# consumed above iron in a sediment profile, and it is larger than most
# textbook ladders suggest — because those ladders draw MnO₂ and FeOOH as
# though they were comparable phases, and thermodynamically they are not
# close.

# %% [markdown]
# ## One thing worth taking away
#
# Manganese oxidation by oxygen is exergonic but notoriously slow abiotically,
# and manganese-oxidising bacteria are catalysing a reaction that
# thermodynamics has already approved. Manganese reduction is the reverse and
# pays well. Between them sits Mn(III), too unstable to accumulate in acid and
# stable enough to matter at pH 7 — which is why the manganese cycle has a
# genuine three-species character that the iron cycle does not.

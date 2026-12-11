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
# # Photoferrotrophy — Fe(II) as the electron donor
#
# Anoxygenic phototrophs such as *Rhodopseudomonas palustris* TIE-1 and
# *Rhodobacter ferrooxidans* oxidise Fe(II) to ferrihydrite while fixing CO₂.
# The reaction is often invoked for banded iron formations, deposited before
# there was oxygen to do the oxidising.
#
# The pattern is the same in all three of the `photo*` notebooks: build the
# CO₂-fixation reaction, confirm it does **not** pay in the dark, then add the
# energy of absorbed photons and see what it takes to close the gap.
#
# Two conventions to keep straight:
#
# * A couple is always written **(reduced, oxidized)**. So the CO₂/biomass
#   acceptor is `Couple.make("Biomass", "CO2")` — biomass is the reduced form.
#   Writing it the other way round still gives the right energy, because the
#   direction comes from which couple is the donor and which the acceptor, but
#   it swaps the `reduced`/`oxidized` labels and the oxidation-state
#   annotations.
# * The reaction direction is CO₂ fixation because `acceptor=` is the couple
#   being reduced. Nothing else needs doing to get that direction.

# %%
import matplotlib.pyplot as plt

import microbial_thermo as mt
from microbial_thermo.figures import (
    light_budget_table,
    plot_energy_explorer,
    plot_light_budget,
    plot_redox_tower,
)
from microbial_thermo.photons import photon_energy, photons_required
from microbial_thermo.reaction import Couple, Reaction
from microbial_thermo.sweep import concentration_axis, partial_pressure_axis, ph_axis

conditions = mt.Conditions(temperature_c=25.0, pH=7)

# %% [markdown]
# ## The biomass placeholder
#
# `<CH2O>` is cell carbon at oxidation state zero, and it is a **placeholder**,
# not a measured compound — it lives in the hand-entered supplemental table and
# warns on every use. Its value is this library's glucose divided by six, so
# writing the acceptor as `glucose` instead gives the same energy per carbon.

# %%
from microbial_thermo.supplemental import supplemental_species

supplemental_species()["Biomass(aq)"]

# %% [markdown]
# ## The reaction
#
# Written against ferrihydrite rather than dissolved Fe³⁺, because
# Fe(OH)₃ is what actually precipitates — and it is a sink, which makes the
# reaction far cheaper: +51 kJ/mol against +226 for the dissolved couple.

# %%
reaction = Reaction.from_couples(
    donor=Couple.make("Fe++", "Fe(OH)3", key_element="Fe"),
    acceptor=Couple.make("Biomass", "CO2"),
    conditions=conditions,
)
print(reaction.summary())

# %% [markdown]
# ## It does not pay in the dark
#
# A positive ΔG is the whole point — this is the reaction a phototroph needs
# light for.

# %%
energy = reaction.delta_G_standard_prime
print(f"dG0' = {energy.magnitude:+.1f} kJ/mol per {reaction.n_electrons} e-")
print(f"uphill: {energy.magnitude > 0}")

# %%
plot_redox_tower(reaction)
plt.show()

# %% [markdown]
# ## Which species the explorer should sweep
#
# Take them straight off the reaction rather than naming the couples one at a
# time. Every species carrying a coefficient is a candidate; three are worth
# dropping:
#
# * **H⁺** because that is pH, and pH gets its own axis below — sweeping it as
#   a concentration as well would plot the same variable twice.
# * **H₂O** because it is the solvent, held at unit activity.
# * **e⁻** because it never survives into a balanced full reaction, so this is
#   only defensive.
#
# Reading it off `reaction.coefficients` also survives a couple whose side
# names several species, which naming `couple.reduced` and `couple.oxidized`
# by hand does not. (Note `Couple` itself has no `.backend` — the backend name
# lives on the `Species`, at `couple.oxidized.backend`.)

# %%
Elist = [s.backend for s in reaction.coefficients if s.backend not in ("H+", "H2O", "e-")]
Elist

# %% [markdown]
# Then pH, plus one axis per species. Two details worth branching on, which is
# what `sweep.default_axes` does internally:
#
# * A **solid** sits at unit activity, so a concentration axis for one is a
#   flat line. `Fe(OH)3` in the iron notebook is exactly that case — it would
#   give the dropdown an entry that does nothing.
# * A **gas** takes a partial pressure rather than a concentration.

# %%
axes = [ph_axis(low=0.0, high=14.0, n=29)]
for species in reaction.coefficients:
    if species.backend not in Elist:
        continue
    if species.is_gas:
        axes.append(partial_pressure_axis(species.backend, n=13))
    elif species.is_aqueous:
        axes.append(concentration_axis(species.backend, n=13))

print(f"{len(axes)} axes: " + ", ".join(a.label for a in axes))

# %%
figure = plot_energy_explorer(reaction, axes=axes)
figure.show()

# %% [markdown]
# ## Adding the energy from phototrophy
#
# A mole of photons carries $N_A hc/\lambda$. Purple bacteria use
# bacteriochlorophyll *a*, absorbing near 870 nm, which is 137.5 kJ/mol.

# %%
print(f"P870 photon: {photon_energy('P870').magnitude:.1f} kJ/mol")
print(f"photons needed here: {photons_required(energy):.2f}")
per_electron = energy.magnitude / reaction.n_electrons
print(
    f"per electron: {per_electron:+.1f} kJ/mol, "
    f"{per_electron / photon_energy('P870').magnitude:.2f} of one P870 photon"
)

# %% [markdown]
# `photons_required` asks how many photons' worth of energy the reaction is
# short by, measured down to the biological energy quantum rather than to
# zero. It is a **floor**, not a quantum requirement: real anoxygenic
# phototrophs run cyclic electron flow and reverse electron transport and
# spend several photons per electron.
#
# The last line reads the same reaction per electron, which is the natural
# unit for phototrophy: a reaction centre moves one electron for each photon
# it absorbs. Set against that, the free-energy gap per electron is a
# fraction of one photon, so the several photons per electron that real
# phototrophs spend are not set by this gap alone.

# %%
plot_light_budget(reaction)
plt.show()

# %% [markdown]
# ## All three donors side by side

# %%
others = {
    "photoarsenotrophy": Couple.make("As(III)", "As(V)"),
    "photoferrotrophy": Couple.make("Fe++", "Fe(OH)3", key_element="Fe"),
    "nitrite photoautotrophy": Couple.make("Nitrite", "Nitrate"),
}
built = {
    name: Reaction.from_couples(
        donor=couple, acceptor=Couple.make("Biomass", "CO2"), conditions=conditions
    )
    for name, couple in others.items()
}
light_budget_table(built)

# %% [markdown]
# Worth noticing on the light-budget plot: this reaction crosses zero near
# pH 9 *in the dark*. Above that, Fe(II) oxidation coupled to CO₂ fixation
# is spontaneous and the light is buying rate, not thermodynamics.

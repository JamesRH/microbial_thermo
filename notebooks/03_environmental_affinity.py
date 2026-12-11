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
# # 3. Speciation, and what pays in a real porewater
#
# Redox zonation is usually presented as a list to memorise. It is not: it
# falls out of the thermodynamics once you put real concentrations in.

# %%
import warnings

import matplotlib.pyplot as plt

import microbial_thermo as mt

warnings.filterwarnings("ignore", category=UserWarning)

# %% [markdown]
# ## pH speciation
#
# Measurements come as totals — total sulfide, DIC, total ammonia — while a
# reaction is written with one specific form. At pH 7 sulfide is almost an even
# split, so treating a measured total as though it were all HS⁻ is wrong by
# about a factor of two.

# %%
mt.speciation_table("sulfide", 7.0)

# %%
for ph in (5.0, 6.0, 7.0, 8.0, 9.0):
    member, fraction = mt.dominant("sulfide", ph)
    print(f"pH {ph}: {member.backend:8s} holds {fraction:.1%}")

# %% [markdown]
# p*K*a values are computed from the backend at the working temperature, not
# looked up, so they move with temperature:

# %%
for temperature in (5.0, 25.0, 60.0, 95.0):
    ladder = mt.pKa_ladder("sulfide", temperature_c=temperature)
    print(f"{temperature:5.1f} °C   pKa = {ladder[0]:.2f}")

# %% [markdown]
# Give a family total and the split is handled for you:

# %%
anoxic = mt.Conditions(
    temperature_c=12.0,
    pH=7.4,
    activity_model="ideal",
    total_concentrations={"sulfide": 1e-5, "DIC": 3e-3},
    concentrations={
        "SO4-2": 2.0e-2,
        "NO3-": 5e-6,
        "Fe+2": 5e-5,
        "Mn+2": 2e-5,
        "acetate": 1e-5,
        "NH4+": 1e-4,
        "NO2-": 1e-7,
        "lactate": 1e-6,
        "methanol": 1e-6,
        "O2(aq)": 1e-6,
    },
    partial_pressures={"H2(g)": 5e-6, "CH4(g)": 1e-3},
)

# %% [markdown]
# ## The curated library
#
# Named metabolisms, so you do not have to remember which couples to pair.

# %%
from microbial_thermo.library import default_library, energy_table

library = default_library()
print(f"{len(library)} metabolisms in {len(library.groups())} groups")
print(library.groups())

# %%
mt.metabolism("anammox")

# %% [markdown]
# ## What actually pays here

# %%
table = energy_table(anoxic)
table[
    [
        "label",
        "group",
        "dG per 2 e- (kJ/mol)",
        "turnover",
        "dG per turnover (kJ/mol)",
        "ions per turnover",
        "reaction",
    ]
]

# %% [markdown]
# Energies are per electron pair, the common currency for comparing
# metabolisms, with the same reaction per turnover beside it.
#
# **Ions per turnover** is the free energy per mole of the organism's own
# substrate, divided by the cost of pumping one ion across a membrane (about
# −20 kJ/mol; Schink 1997). A cell cannot pump a fraction of an ion, so below
# 1.0 a metabolism is exergonic but does not pay for one ion per turnover.
# The `turnover` column says what one turnover is: one CH₄ for a methanogen,
# one sulfate for a hydrogen-eating sulfate reducer, otherwise usually the
# donor.
#
# ## The affinity ladder
#
# The same data as a figure. The black tick on each bar is that metabolism's
# own floor, one ion per turnover put on this per-2 e⁻ axis: −5 kJ/mol for a
# methanogen (one CH₄ per 8 e⁻, so a quarter of a CH₄ per pair), −40 for an
# iron oxidiser (one Fe²⁺ per e⁻, so two per pair). A bar that stops short of
# its tick does not pay for one ion.

# %%
from microbial_thermo.figures import plot_affinity_ladder

plot_affinity_ladder(anoxic, figsize=(11.5, 9))
plt.show()

# %% [markdown]
# Notice what has happened. At standard state the aerobic metabolisms win by a
# wide margin. Under this porewater — oxygen nearly gone, hydrogen at
# 5 × 10⁻⁶ bar — the sulfate reducers' bars are short, but each still
# reaches its tick: about 3 ions per sulfate on H₂ and per acetate, and 8 per
# lactate. Hydrogenotrophic methanogenesis and homoacetogenesis are
# endergonic. Acetoclastic methanogenesis is exergonic but pays well under
# one ion per CH₄, as do elemental sulfur disproportionation, goethite
# reduction with H₂ and syntrophic acetate oxidation. That is exactly the
# regime where syntrophy and very low product concentrations become
# necessary.
#
# The methanogens that clear their ticks are formate, the three methyl
# disproportionations (methylamine, DMS and methanol) and, only just, methyl
# reduction with H₂ (about 1.8 ions per CH₄). The disproportionations use no
# H₂, so scarce hydrogen costs them nothing. (The
# porewater gives no concentration for methylamine or DMS, so both are at
# 1 M. At methanol's 1 µM, methylamine's bar would match methanol's, about
# 2.5 ions per CH₄, and DMS's would shrink to about 1.7, still past its
# tick.)
#
# ### The marginal ones, per electron
#
# Close to equilibrium the per-electron value is the clearer one: it is what
# a single electron carrier, a cytochrome or a flavin handing on one electron,
# has to work with. These are the metabolisms within 20 kJ/mol per 2 e⁻ of
# zero here.

# %%
near = table[(table["problem"] == "") & (table["dG per 2 e- (kJ/mol)"].abs() < 20.0)]
near[["label", "dG per 2 e- (kJ/mol)", "dG per e- (kJ/mol)", "turnover", "ions per turnover"]]

# %% [markdown]
# `plot_affinity_ladder(anoxic, n_electrons=1)` draws the whole ladder per
# electron; the order of the bars does not change, only the scale.
#
# ### Exercise
#
# Raise the hydrogen partial pressure to $10^{-3}$ bar and redraw. Which
# metabolisms reach their ticks that did not before, which lose ground, and
# why those ones?

# %% [markdown]
# ## Comparing the same metabolism across conditions

# %%
from microbial_thermo.library import reaction as build

standard = mt.Conditions(temperature_c=25.0, pH=7.0)
for name in ("acetotrophic_sulfate_reduction", "hydrogenotrophic_methanogenesis"):
    at_standard = 2 * build(name, standard).delta_G_per_electron.magnitude
    in_situ = 2 * build(name, anoxic).delta_G_per_electron.magnitude
    print(f"{name:38s} standard {at_standard:+7.1f}   in situ {in_situ:+7.1f} kJ/mol per 2 e-")

# %%

# %%

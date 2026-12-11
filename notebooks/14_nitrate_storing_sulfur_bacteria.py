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
# # 14. Nitrate-storing sulfur bacteria: *Beggiatoa*, *Thioploca*, *Thiomargarita*
#
# The large sulfur bacteria of the Beggiatoaceae solve a problem of geometry.
# Their electron donor, sulfide, is produced by sulfate reducers in anoxic
# sediment; their electron acceptors, oxygen and nitrate, come down from the
# water above. In most sediments the two never meet: oxygen is used up in the
# top millimetres and sulfide rises only to where it is oxidised. These
# organisms bridge the gap by **storing both ends of the reaction inside the
# cell**:
#
# * **nitrate**, concentrated in a central vacuole that fills most of the cell
#   — up to about 500 mM in *Thioploca* (Fossing et al. 1995), about 800 mM in
#   *Thiomargarita namibiensis* (Schulz et al. 1999) and 130–160 mM in marine
#   vacuolate *Beggiatoa*, 3000–4000 times the ambient level (McHatton et al.
#   1996). Bottom water holds tens of µM;
# * **elemental sulfur**, as globules in the cytoplasm, the product of the
#   first oxidation step (notebook 07, *The step into S⁰ and the step out*).
#
# Each genus moves between the two resources differently. *Thioploca* lives
# in mats under the oxygen-minimum zone off Chile and Peru, and its filaments
# carry nitrate 5–10 cm down into the sediment, gliding in their sheaths
# (Fossing et al. 1995). Their vertical movement follows chemotaxis: towards
# nitrate and towards sulfide below about 100 µM, away from oxygen and
# higher sulfide (Huettel et al. 1996). *Thiomargarita* cells are not motile.
# Schulz and colleagues proposed that they refill their vacuoles when the
# loose sediment they live in is stirred up into nitrate-bearing water, and
# live on stored nitrate and sulfur in between; that is a hypothesis, not a
# measurement.
#
# What they do with the stored nitrate is the subject of this notebook. In
# *Thioploca* the product measured with ¹⁵N is **ammonium** (Otte et al.
# 1999), not N₂: dissimilatory nitrate reduction to ammonium (DNRA), with
# sulfide as the donor. The same study found sulfide oxidised in two steps,
# to S⁰ and then to sulfate, and left open whether *Thioploca* also
# denitrifies. DNRA is the coupled N and S physiology the group is known for,
# and it is the one written out below. Denitrification to N₂ is computed
# beside it throughout, because it is the alternative a nitrate-reducing
# sulfide oxidiser could run (*Thiobacillus denitrificans* does), and the
# comparison is where the thermodynamics says something.
#
# **Conditions.** Where a calculation needs a habitat, it uses a cold shelf
# sediment: 10 °C, pH 7.5, 100 µM total sulfide, 28 mM sulfate (seawater),
# 100 µM total ammonia, N₂ in equilibrium with air (0.78 bar). Nitrate is
# 25 µM outside the cell and 100 mM inside, a conservative vacuole. These are
# illustrative values, stated so they can be changed, not measurements from
# one site.

# %%
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import microbial_thermo as mt
from microbial_thermo.figures import frost_diagram, interactive_element, plot_half_reactions
from microbial_thermo.figures.style import PALETTE

warnings.filterwarnings("ignore", category=UserWarning)

# %% [markdown]
# ## The two elements, side by side
#
# Each widget below draws the element's three diagrams from one decomposition:
# the Latimer ladder (the potential of every step), the Frost diagram (free
# energy against oxidation state; its slopes are those potentials) and the
# Eh–pH diagram (which form predominates where). Temperature, pH and dissolved
# activity are sliders. Both start at 10 °C and pH 7.5, the habitat above,
# with every dissolved form at 10⁻⁴.
#
# ### Nitrogen
#
# The nitrogen widget uses the forms that carry a full temperature
# dependence, the same set as notebook 06's *Interactive* section.
# Hydroxylamine and hydrazine are left out because their data are 25 °C only.

# %%
NITROGEN_SPECIES = [
    "N2(aq)",
    "NO3-",
    "NO2-",
    "HNO2(aq)",
    "NO(aq)",
    "N2O(aq)",
    "NH4+",
    "NH3(aq)",
]
interactive_element(
    "N",
    species=NITROGEN_SPECIES,
    initial_ph=7.5,
    initial_temperature=10.0,
    initial_log_activity=-4.0,
)

# %% [markdown]
# On the Frost panel, nitrate (+5) and ammonium (−3) are the two ends of the
# hull and N₂ is its lowest point. DNRA runs nitrate all the way down the
# right-hand side of the curve, *past* the minimum and up the other side to
# ammonium; denitrification stops at the bottom. Nitrite, N₂O and NO sit above
# the hull, which is why none of them accumulates. N₂ being the lowest point
# is also why the ammonium a DNRA organism releases is not the end of the
# story: any mixture of ammonium and nitrate (or nitrite) lies above N₂. In
# *Thioploca* mats of the Soledad basin, off Mexico's Pacific coast, anammox
# bacteria take exactly that step, living on the ammonium and nitrite
# *Thioploca* supplies (Prokopenko et al. 2013).
#
# ### Sulfur
#
# The sulfur widget uses the library's default sulfur species, which include
# thiosulfate and sulfite (notebook 07).

# %%
interactive_element("S", initial_ph=7.5, initial_temperature=10.0, initial_log_activity=-4.0)

# %% [markdown]
# At 10⁻⁴, elemental sulfur is **off the hull**: a sulfur globule is
# thermodynamically willing to disproportionate into sulfide and sulfate, and
# the cell keeps it anyway; the reaction is slow unless an organism catalyses
# it. The globule section below puts a number on this at the habitat's own
# sulfide and sulfate.
# Drag the activity up to 0 and S⁰ returns to the hull (notebook 07 locates
# the crossing at about 1.7 × 10⁻² at pH 7 and 25 °C). The numbers at the
# starting position:

# %%
for element, species in (("N", NITROGEN_SPECIES), ("S", None)):
    diagram = frost_diagram(element, species=species, pH=7.5, temperature_c=10.0, activity=1e-4)
    print(f"{element}: on the hull {[point.backend for point in diagram.stable]}")
    for event in diagram.disproportionation():
        print("     ", event)

# %% [markdown]
# ## The half reactions
#
# Written as reductions, the convention for comparing potentials. The sulfur
# couples are the donors, and are run backwards by the cell.
#
# **Sulfur, the donor side**
#
# $$S^0 + H^+ + 2e^- \rightarrow HS^-$$
#
# $$SO_4^{2-} + 8H^+ + 6e^- \rightarrow S^0 + 4H_2O$$
#
# $$SO_4^{2-} + 9H^+ + 8e^- \rightarrow HS^- + 4H_2O$$
#
# **Nitrogen, the acceptor side**
#
# $$NO_3^- + 10H^+ + 8e^- \rightarrow NH_4^+ + 3H_2O \qquad \text{(DNRA)}$$
#
# $$NO_3^- + 2H^+ + 2e^- \rightarrow NO_2^- + H_2O \qquad \text{(its first step)}$$
#
# $$2NO_3^- + 12H^+ + 10e^- \rightarrow N_2 + 6H_2O \qquad \text{(denitrification)}$$
#
# The library balances the same couples independently, with their potentials
# at pH 7 and unit activity (E°′):

# %%
standard = mt.Conditions(temperature_c=25.0, pH=7.0)
COUPLES = {
    "S⁰ / HS⁻": ("HS-", "Sulfur(s)"),
    "SO₄²⁻ / S⁰": ("Sulfur(s)", "SO4-2"),
    "SO₄²⁻ / HS⁻": ("HS-", "SO4-2"),
    "NO₃⁻ / NH₄⁺": ("NH4+", "NO3-"),
    "NO₃⁻ / NO₂⁻": ("NO2-", "NO3-"),
    "NO₃⁻ / N₂": ("N2(aq)", "NO3-"),
}
for name, (reduced, oxidized) in COUPLES.items():
    half = mt.half_reaction(reduced, oxidized, standard)
    print(f"{name:12s} E°' = {half.E_standard_prime.to('V').magnitude:+.3f} V   {half.format()}")

# %% [markdown]
# Every sulfur couple sits between −0.27 and −0.20 V and every nitrate couple
# above +0.35 V,
# so electrons fall more than half a volt whichever pair is chosen.
#
# **The coupled reactions.** Sulfide oxidation runs in two stages: sulfide to
# stored S⁰ while sulfide is available, then S⁰ to sulfate when it is not.
# With nitrate reduced to ammonium, the three reactions, in whole numbers, are
#
# $$4HS^- + NO_3^- + 6H^+ \rightarrow 4S^0 + NH_4^+ + 3H_2O \qquad \text{(stage 1)}$$
#
# $$4S^0 + 3NO_3^- + 7H_2O \rightarrow 4SO_4^{2-} + 3NH_4^+ + 2H^+ \qquad \text{(stage 2)}$$
#
# $$HS^- + NO_3^- + H_2O + H^+ \rightarrow SO_4^{2-} + NH_4^+ \qquad \text{(overall)}$$
#
# The overall reaction is eight electrons on both sides: one sulfide gives
# exactly the eight a nitrate needs to become ammonium. Balanced by the
# library:

# %%
DONORS = {
    "stage 1: HS⁻ → S⁰": ("HS-", "Sulfur(s)"),
    "stage 2: S⁰ → SO₄²⁻": ("Sulfur(s)", "SO4-2"),
    "overall: HS⁻ → SO₄²⁻": ("HS-", "SO4-2"),
}
ACCEPTORS = {
    "DNRA (→ NH₄⁺)": ("NH4+", "NO3-"),
    "denitrification (→ N₂)": ("N2(g)", "NO3-"),
}

for name, donor in DONORS.items():
    reaction = mt.Reaction.from_couples(
        donor=donor, acceptor=ACCEPTORS["DNRA (→ NH₄⁺)"], conditions=standard, normalize_to="whole"
    )
    print(f"{name:22s} {reaction.format()}")

# %% [markdown]
# The overall reaction as a half-reaction figure, at the eight electrons one
# sulfide carries:

# %%
overall = mt.Reaction.from_couples(
    donor=DONORS["overall: HS⁻ → SO₄²⁻"],
    acceptor=ACCEPTORS["DNRA (→ NH₄⁺)"],
    conditions=standard,
)
plot_half_reactions(overall, n_electrons=8)
plt.show()

# %% [markdown]
# ## What each stage pays
#
# The table gives each donor stage with each nitrate route, three ways: per
# electron, per nitrate and per sulfur atom oxidised (HS⁻ for stage 1 and
# overall, S⁰ for stage 2). ΔG°′ is at 25 °C, pH 7 and unit activity, with N₂
# as the gas at 1 bar; ΔG is at the habitat conditions above, with nitrate at
# the vacuole's 100 mM.

# %%
VACUOLE_NITRATE = 0.1  # M
SEAWATER_NITRATE = 25e-6  # M


def habitat(pH=7.5, temperature_c=10.0, nitrate=VACUOLE_NITRATE):
    """The cold shelf sediment stated at the top of the notebook."""
    return mt.Conditions(
        temperature_c=temperature_c,
        pH=pH,
        total_concentrations={"sulfide": 1e-4, "sulfate": 28e-3, "ammonia": 1e-4},
        concentrations={"NO3-": nitrate},
        partial_pressures={"N2(g)": 0.78},
    )


def per_mole_of(reaction, backend_name, value):
    """``value`` (kJ) for the reaction as written, per mole of one species."""
    coefficients = {species.backend: v for species, v in reaction.coefficients.items()}
    return value / abs(float(coefficients[backend_name]))


def coupled(donor, acceptor, conditions):
    return mt.Reaction.from_couples(
        donor=donor, acceptor=acceptor, conditions=conditions, normalize_to="whole"
    )


rows = []
for donor_name, donor in DONORS.items():
    for acceptor_name, acceptor in ACCEPTORS.items():
        at_standard = coupled(donor, acceptor, standard)
        at_habitat = coupled(donor, acceptor, habitat())
        g0 = at_standard.delta_G_standard_prime.magnitude
        g = at_habitat.delta_G.magnitude
        n = float(at_habitat.n_electrons)
        rows.append(
            {
                "donor stage": donor_name,
                "nitrate route": acceptor_name,
                "ΔG°′ per 2 e⁻": 2 * g0 / n,
                "ΔG per 2 e⁻": 2 * g / n,
                "ΔG per NO₃⁻": per_mole_of(at_habitat, "NO3-", g),
                "ΔG per S": per_mole_of(at_habitat, donor[0], g),
            }
        )
energies = pd.DataFrame(rows).set_index(["donor stage", "nitrate route"])
energies.round(1)

# %% [markdown]
# All values in kJ/mol. Read down the columns:
#
# * **Per electron pair, denitrification wins every time**, by about 68 kJ/mol.
#   N₂ is a far better sink than ammonium (+0.73 against +0.36 V at pH 7 and
#   unit activity). An affinity ladder, which ranks per electron pair, would put
#   denitrification at the top and DNRA well below it.
# * **Per nitrate, the two are nearly equal.** For the overall reaction they
#   differ by less than 1 kJ in about 450. DNRA spends eight electrons on
#   each nitrate and denitrification five, which makes up almost exactly for
#   the lower potential.
# * **Per sulfur, denitrification is worth 1.6 times as much**, which is the
#   same 8 : 5 ratio seen from the other side.
#
# Which column matters depends on which resource runs out first. A
# vacuolate sulfur bacterium sits in sulfide and has to carry its nitrate
# down from above, so nitrate is the limiting resource and **per nitrate is
# the column that counts**. On that column thermodynamics hardly
# distinguishes the two routes. The cell gets the same energy from its stored
# nitrate either way, and DNRA oxidises 1.6 times as much sulfide with it.
# Notebook 06 makes the same argument for DNRA in carbon-rich sediment:
# the ladder ranks yield per electron pair, but organisms compete over the scarce
# thing.
#
# What thermodynamics leaves open, something else decides. The reasons
# usually offered are that DNRA keeps the nitrogen as ammonium, which the
# cell can assimilate, rather than losing it as gas, and that it avoids NO
# and N₂O. Those are physiological arguments, not ones this library can test.

# %% [markdown]
# ### Is the tie an accident of pH 7.5?
#
# Per nitrate, DNRA consumes more protons than denitrification, so the gap
# between them moves with pH. Across the whole pH range, at the habitat
# concentrations:

# %%
PH_AXIS = np.arange(0.0, 14.01, 0.5)


def per_nitrate_gap(donor, pH):
    """ΔG per nitrate, DNRA minus denitrification (kJ/mol); positive means DNRA pays less."""
    conditions = habitat(pH=pH)
    dnra = coupled(donor, ACCEPTORS["DNRA (→ NH₄⁺)"], conditions)
    denitrification = coupled(donor, ACCEPTORS["denitrification (→ N₂)"], conditions)
    return per_mole_of(dnra, "NO3-", dnra.delta_G.magnitude) - per_mole_of(
        denitrification, "NO3-", denitrification.delta_G.magnitude
    )


gaps = {name: [per_nitrate_gap(donor, ph) for ph in PH_AXIS] for name, donor in DONORS.items()}

figure, ax = plt.subplots(figsize=(8.5, 4.8))
styles = {
    "stage 1: HS⁻ → S⁰": {"color": "#1F6FB4", "linewidth": 2.0},
    "stage 2: S⁰ → SO₄²⁻": {"color": "#C0392B", "linewidth": 2.0},
    "overall: HS⁻ → SO₄²⁻": {"color": "#333333", "linewidth": 2.6},
}
for name, values in gaps.items():
    ax.plot(PH_AXIS, values, label=name, **styles[name])
ax.axhline(0.0, color="#999999", linewidth=0.9)
ax.axvspan(7.0, 8.0, color="#E8B84B", alpha=0.2, label="marine sediment pH")
ax.set_xlabel("pH")
ax.set_ylabel("ΔG per NO₃⁻, DNRA − denitrification\n(kJ/mol; above 0, DNRA pays less)")
ax.set_title("Nitrate routes with sulfide, 10 °C, habitat concentrations", fontsize=11)
ax.grid(color="#E5E5E5", linewidth=0.6)
ax.legend(frameon=False, fontsize=9)
plt.show()

overall_gaps = np.array(gaps["overall: HS⁻ → SO₄²⁻"])
print(
    f"overall reaction: gap between {overall_gaps.min():+.1f} and {overall_gaps.max():+.1f} kJ "
    f"per nitrate across pH 0-14, out of about "
    f"{-energies.loc[('overall: HS⁻ → SO₄²⁻', 'DNRA (→ NH₄⁺)'), 'ΔG per NO₃⁻']:.0f}"
)
for name in ("stage 1: HS⁻ → S⁰", "stage 2: S⁰ → SO₄²⁻"):
    in_range = [g for ph, g in zip(PH_AXIS, gaps[name], strict=True) if 7.0 <= ph <= 8.0]
    print(f"{name}: {min(in_range):+.1f} to {max(in_range):+.1f} kJ per nitrate at pH 7-8")

# %% [markdown]
# For the reaction as a whole, the tie holds at every pH: the two routes stay
# within about 3 % of each other per nitrate from pH 0 to 14. The stages separate more. In
# the first, sulfide to S⁰, denitrification gets ahead per nitrate as the pH
# rises, by about 11 to 22 kJ between pH 7 and 8 (3 to 5 %); in the second,
# S⁰ to sulfate, DNRA is slightly ahead. A cell that stores S⁰ and finishes
# it later does both, so over the whole cycle it is the overall row that
# applies.

# %% [markdown]
# ## What the vacuole costs
#
# Concentrating nitrate from 25 µM in seawater to 100 mM in the vacuole is
# uphill. The chemical part of that work, per mole of nitrate, is
#
# $$\Delta G_{\text{uptake}} = RT \ln \frac{[NO_3^-]_{\text{vacuole}}}{[NO_3^-]_{\text{seawater}}}$$
#
# This ignores the membrane potential, which acts on a charged ion as well
# and whose size across the vacuole membrane is not known here, so it is the
# least the cell can pay, not what it does pay.

# %%
R_KJ = 8.314462618e-3  # kJ/(mol K)
temperature_k = 10.0 + 273.15
for vacuole in (0.1, 0.5):
    uptake = R_KJ * temperature_k * np.log(vacuole / SEAWATER_NITRATE)
    print(f"{1000 * vacuole:4.0f} mM in the vacuole: at least {uptake:.1f} kJ per mole of nitrate")

donor, acceptor = DONORS["overall: HS⁻ → SO₄²⁻"], ACCEPTORS["DNRA (→ NH₄⁺)"]
inside = coupled(donor, acceptor, habitat(nitrate=VACUOLE_NITRATE)).delta_G.magnitude
outside = coupled(donor, acceptor, habitat(nitrate=SEAWATER_NITRATE)).delta_G.magnitude
print(f"\noverall DNRA with 25 µM nitrate:  {outside:.1f} kJ per nitrate")
print(f"overall DNRA with 100 mM nitrate: {inside:.1f} kJ per nitrate")
print(f"difference:                       {inside - outside:.1f} kJ")

# %% [markdown]
# Two things follow.
#
# **The cost is small.** About 20 kJ per nitrate, or about 23 kJ at 500 mM,
# against the 450 or so the nitrate returns: 4 to 5 %.
#
# **It is paid back exactly.** The nitrate reduced at 100 mM releases more
# than the same nitrate would at 25 µM, and the difference is the uptake cost
# to the decimal. That is not a coincidence. Both numbers are
# $RT \ln$ of the same concentration ratio, the chemical potential the cell
# pumped into the nitrate and then drew back out. So the vacuole buys no
# energy. What it buys is **separation in space and time**: nitrate taken up
# where there is no sulfide, used where there is no nitrate, hours or days
# later. The S⁰ globules do the same on the donor side.

# %% [markdown]
# ## What the sulfur globule stores, and what it costs
#
# The globules are elemental sulfur, oxidation state 0. In *Beggiatoa alba*
# and *Thiomargarita* X-ray absorption spectroscopy found mainly
# cyclo-octasulfur, S₈ (Prange et al. 2002; disputed on method by George et
# al. 2002); single-cell Raman spectra of living *Beggiatoa* show S₈ with
# some polysulfide chains (Berg et al. 2014). The calculations here use
# rhombic α-S₈, the standard form, so they describe a well-crystallised
# globule. Amorphous or finely divided sulfur sits slightly higher in free
# energy.
#
# State 0 is two electrons up from sulfide's −2 and six below sulfate's +6.
# A globule is therefore **sulfide with a quarter of its electrons spent**.
# Four questions, each with a number:
#
# 1. How much of the energy is still in it?
# 2. What does stopping at S⁰ cost?
# 3. What does keeping it cost?
# 4. Can it go the other way?

# %%
stage_1 = energies.loc[("stage 1: HS⁻ → S⁰", "DNRA (→ NH₄⁺)")]
stage_2 = energies.loc[("stage 2: S⁰ → SO₄²⁻", "DNRA (→ NH₄⁺)")]
whole = energies.loc[("overall: HS⁻ → SO₄²⁻", "DNRA (→ NH₄⁺)")]

print("Per sulfur atom, with nitrate to ammonium, at the habitat:")
print(f"  stage 1, HS⁻ → S⁰    {stage_1['ΔG per S']:7.1f} kJ")
print(f"  stage 2, S⁰ → SO₄²⁻  {stage_2['ΔG per S']:7.1f} kJ")
print(f"  sum                  {stage_1['ΔG per S'] + stage_2['ΔG per S']:7.1f} kJ")
print(f"  overall, HS⁻ → SO₄²⁻ {whole['ΔG per S']:7.1f} kJ")
print(f"  share left in the globule: {stage_2['ΔG per S'] / whole['ΔG per S']:.0%}")
print()
print("Per nitrate:")
print(
    f"  stage 1 {stage_1['ΔG per NO₃⁻']:7.1f}   stage 2 {stage_2['ΔG per NO₃⁻']:7.1f}   "
    f"overall {whole['ΔG per NO₃⁻']:7.1f} kJ"
)
print("  sulfide oxidised per nitrate: 4 HS⁻ stopping at S⁰, 1 HS⁻ going to sulfate")

# %% [markdown]
# **1. Most of the energy.** The globule holds three quarters of the
# electrons and 77 % of the free energy the sulfide was worth: the second
# stage is worth about 349 kJ per sulfur against 102 for the first. The two
# add up to the overall reaction, as they must, since free energy depends
# only on where the sulfur starts and ends.
#
# **2. Stopping at S⁰ costs little per nitrate.** Nitrate spent on stage 1
# returns 409 kJ, about 9 % less than the 451 it would return on the whole
# oxidation, and the nitrate spent later on stage 2 returns 3 % more (465).
# Path independence again: one nitrate on stage 1 and three on stage 2 return
# exactly what four would on the whole reaction. What stopping at S⁰ buys is
# **rate**. A cell short of nitrate and sitting in sulfide can take up four
# sulfides per nitrate instead of one, clearing the sulfide (which crosses
# membranes readily as H₂S) and banking the rest of the electrons as a solid.

# %%
SULFUR_DENSITY = 2.07  # g/cm³, rhombic α-sulfur
SULFUR_MOLAR_MASS = 32.06  # g/mol

sulfur_per_litre = 1000.0 * SULFUR_DENSITY / SULFUR_MOLAR_MASS
electrons_per_litre = 6 * sulfur_per_litre
nitrate_needed = electrons_per_litre / 8  # DNRA takes 8 e⁻ per nitrate
print(
    f"one litre of globule: {sulfur_per_litre:.1f} mol S, {electrons_per_litre:.0f} mol e⁻ to give"
)
print(f"nitrate to take them (to NH₄⁺): {nitrate_needed:.1f} mol")
for vacuole in (0.1, 0.5):
    litres = nitrate_needed / vacuole
    print(f"  = {litres:.0f} L of vacuole at {1000 * vacuole:.0f} mM nitrate")

# %% [markdown]
# **3. Keeping it costs almost nothing, and that is the difference from
# nitrate.** A pure solid has unit activity however much of it there is, so
# the globule has no $RT \ln$ term: there is no uptake cost and no osmotic
# load. It is also dense. A litre of sulfur holds about 390 mol of
# electrons waiting to be given away; to accept them takes 48 mol of
# nitrate, which is about 480 L of vacuole at 100 mM, or 97 L at 500 mM.
# Per volume, the donor store is a hundred times more compact than the
# acceptor store. That is one way to see why the nitrate, not the sulfur, is
# what fills these cells.
#
# The cost is that S⁰ is **metastable**. In the habitat's own sulfide and
# sulfate it is above the Frost hull, and disproportionation,
#
# $$4S^0 + 4H_2O \rightarrow 3HS^- + SO_4^{2-} + 5H^+$$
#
# is downhill:

# %%
DISPROPORTIONATION = {"donor": ("Sulfur(s)", "SO4-2"), "acceptor": ("HS-", "Sulfur(s)")}
SULFIDE_LEVELS = (1e-3, 1e-4, 1e-5)


def disproportionation_per_sulfur(pH, sulfide):
    conditions = mt.Conditions(
        temperature_c=10.0,
        pH=pH,
        total_concentrations={"sulfide": sulfide, "sulfate": 28e-3},
    )
    reaction = mt.Reaction.from_couples(
        **DISPROPORTIONATION, conditions=conditions, normalize_to="whole"
    )
    return per_mole_of(reaction, "Sulfur(s)", reaction.delta_G.magnitude)


at_standard = mt.Reaction.from_couples(
    **DISPROPORTIONATION, conditions=standard, normalize_to="whole"
)
print(
    f"ΔG°′ (25 °C, pH 7, unit activity): "
    f"{per_mole_of(at_standard, 'Sulfur(s)', at_standard.delta_G_standard_prime.magnitude):+.1f} kJ per S"
)
print("\nΔG at 10 °C, 28 mM sulfate (kJ per S):")
print("        " + "".join(f"  {1e6 * s:6.0f} µM HS⁻" for s in SULFIDE_LEVELS))
for ph in (7.0, 7.5, 8.0):
    row = "".join(f"  {disproportionation_per_sulfur(ph, s):+13.1f}" for s in SULFIDE_LEVELS)
    print(f"pH {ph:.1f} {row}")

# %% [markdown]
# Uphill by 10 kJ per sulfur at unit activity, downhill by 4 to 18 kJ at
# every sulfide level and pH in the table. A globule is always a little out of
# equilibrium with its surroundings. It survives because nothing catalyses
# the reaction fast. A sulfur disproportionator (notebook 07) is the catalyst,
# and these numbers are its entire income.
#
# **4. It can go the other way.** State 0 is in the middle of sulfur's
# range, so S⁰ is an acceptor as well as a donor. A marine *Beggiatoa*
# strain (35Flor) that moves down into anoxic, sulfidic sediment loses its
# sulfur and its stored polyhydroxyalkanoate (PHA) while making sulfide:
# it respires the globule, with the PHA as donor, and returns to the
# oxygen–sulfide interface afterwards (Schwedt et al. 2012). The same
# globule is an electron reserve when there is an acceptor and an acceptor
# reserve when there is not, which nitrate cannot be. Nitrate at +5 has
# nowhere higher to go.

# %% [markdown]
# ## One thing worth taking away
#
# For a cell that carries its acceptor with it, the right unit is the
# acceptor. Per electron, sulfide-driven denitrification beats DNRA by more
# than half again. Per stored nitrate, which is what a *Thioploca* filament
# hauls down its sheath, the two are a tie, and DNRA gets 1.6 times as much
# sulfide oxidised for it.
#
# The two stores are built differently for a reason. Nitrate is dissolved,
# so every bit of it costs $RT \ln$ to concentrate and takes up a hundred
# times the volume of the electrons it will accept. Sulfur is a solid, free
# to keep, compact, and only slightly unstable. It also sits at oxidation
# state 0, so it serves as a donor when there is nitrate or oxygen, and as
# an acceptor when there is neither.
#
# ### Sources
#
# * Berg, J. S. et al. (2014) Polysulfides as intermediates in the oxidation
#   of sulfide to sulfate by *Beggiatoa* spp. *Appl. Environ. Microbiol.* 80,
#   629–636.
# * Fossing, H. et al. (1995) Concentration and transport of nitrate by the
#   mat-forming sulphur bacterium *Thioploca*. *Nature* 374, 713–715.
# * George, G. N., Pickering, I. J., Yu, E. Y. & Prince, R. C. (2002) X-ray
#   absorption spectroscopy of bacterial sulfur globules. *Microbiology* 148,
#   2267–2268. (A comment on Prange et al. 2002, with their reply following.)
# * Huettel, M., Forster, S., Klöser, S. & Fossing, H. (1996) Vertical
#   migration in the sediment-dwelling sulfur bacteria *Thioploca* spp. in
#   overcoming diffusion limitations. *Appl. Environ. Microbiol.* 62,
#   1863–1872.
# * McHatton, S. C., Barry, J. P., Jannasch, H. W. & Nelson, D. C. (1996) High
#   nitrate concentrations in vacuolate, autotrophic marine *Beggiatoa* spp.
#   *Appl. Environ. Microbiol.* 62, 954–958.
# * Otte, S. et al. (1999) Nitrogen, carbon, and sulfur metabolism in natural
#   *Thioploca* samples. *Appl. Environ. Microbiol.* 65, 3148–3157.
# * Prange, A. et al. (2002) Quantitative speciation of sulfur in bacterial
#   sulfur globules: X-ray absorption spectroscopy reveals at least three
#   different species of sulfur. *Microbiology* 148, 267–276.
# * Prokopenko, M. G. et al. (2013) Nitrogen losses in anoxic marine
#   sediments driven by *Thioploca*–anammox bacterial consortia. *Nature*
#   500, 194–198.
# * Schulz, H. N. et al. (1999) Dense populations of a giant sulfur bacterium
#   in Namibian shelf sediments. *Science* 284, 493–495.
# * Schwedt, A., Kreutzmann, A.-C., Polerecky, L. & Schulz-Vogt, H. N. (2012)
#   Sulfur respiration in a marine chemolithoautotrophic *Beggiatoa* strain.
#   *Front. Microbiol.* 2, 276.

# %% [markdown]
# ## Figures for a presentation
#
# The argument of this notebook in four slides, each drawn twice: once at
# standard conditions (25 °C, pH 7, every species at unit activity, gases at
# 1 bar) and once at stated in situ conditions.
#
# 1. **The ladder.** Three habitats side by side on one potential axis: what
#    the sediment can do on its own, what the bottom water can do on its own,
#    and what the cell does by bringing the two together.
# 2. **Sediment.** Its reduced nitrogen, ammonium, can give electrons to the
#    only oxidant marine porewater holds in bulk, sulfate. That oxidant is
#    present (28 mM) but too weak to pay:
#    $$8NH_4^+ + 3SO_4^{2-} \rightarrow 4N_2 + 3HS^- + 12H_2O + 5H^+$$
# 3. **Bottom water.** Its nitrate has no donor in bulk except water itself:
#    $$NO_3^- + 2H^+ + H_2O \rightarrow NH_4^+ + 2O_2$$
# 4. **The cell.** Sulfide from the sediment, nitrate from the vacuole:
#    $$HS^- + NO_3^- + H^+ + H_2O \rightarrow SO_4^{2-} + NH_4^+$$
#
# The in situ conditions, all at 10 °C:
#
# | | pH | composition |
# |---|---|---|
# | sediment porewater | 7.5 | 100 µM total sulfide, 28 mM sulfate, 100 µM total ammonia, N₂ at 0.78 bar |
# | bottom water | 7.8 | 25 µM nitrate, 0.1 µM total ammonia, 28 mM sulfate, O₂ at 0.01 bar (about 13 µM, a low-oxygen shelf) |
# | the cell | 7.5 | the porewater, with 100 mM nitrate from the vacuole |
#
# The half-reaction slides are drawn with `at_conditions=True` for the in
# situ versions, so their right-hand column gives E at the stated
# conditions above E°′, and their titles give ΔE and ΔG rather than ΔE°′
# and ΔG°′. The sediment reaction is drawn in whole numbers, at 24
# electrons; the ladder compares all three per 8 electrons.
#
# Every figure is written to `figures_out/14_slides/` as SVG and PNG.

# %%
SLIDES = Path("..") / "figures_out" / "14_slides"
SLIDES.mkdir(parents=True, exist_ok=True)

SEDIMENT = mt.Conditions(
    temperature_c=10.0,
    pH=7.5,
    total_concentrations={"sulfide": 1e-4, "sulfate": 28e-3, "ammonia": 1e-4},
    partial_pressures={"N2(g)": 0.78},
)
BOTTOM_WATER = mt.Conditions(
    temperature_c=10.0,
    pH=7.8,
    total_concentrations={"sulfate": 28e-3, "ammonia": 1e-7},
    concentrations={"NO3-": SEAWATER_NITRATE},
    partial_pressures={"O2(g)": 0.01},
)
CELL = habitat()  # the porewater with 100 mM vacuole nitrate

SLIDE_REACTIONS = {
    "sediment": {
        "donor": ("NH4+", "N2(g)"),
        "acceptor": ("HS-", "SO4-2"),
        "in_situ": SEDIMENT,
        "label": "Sediment alone: ammonium oxidised by sulfate",
        "column": "sediment porewater\n(reduced N and S,\nweak oxidant)",
    },
    "water": {
        "donor": ("H2O", "O2(g)"),
        "acceptor": ("NH4+", "NO3-"),
        "in_situ": BOTTOM_WATER,
        "label": "Bottom water alone: nitrate reduced by water",
        "column": "bottom water\n(oxidised N and S,\nno donor but water)",
    },
    "coupled": {
        "donor": ("HS-", "SO4-2"),
        "acceptor": ("NH4+", "NO3-"),
        "in_situ": CELL,
        "label": "In the cell: sulfide oxidised by stored nitrate",
        "column": "the cell\n(sediment sulfide,\nvacuole nitrate)",
    },
}
VERSIONS = {
    "standard": "standard: 25 °C, pH 7, unit activity",
    "in_situ": "in situ: 10 °C, stated concentrations",
}


def slide_reaction(key, version):
    spec = SLIDE_REACTIONS[key]
    conditions = standard if version == "standard" else spec["in_situ"]
    return mt.Reaction.from_couples(
        donor=spec["donor"], acceptor=spec["acceptor"], conditions=conditions, normalize_to="whole"
    )


def slide_energy(reaction, version):
    """(ΔG per 8 e⁻ in kJ, donor E, acceptor E in V) for the chosen version."""
    if version == "standard":
        delta_g = reaction.delta_G_standard_prime.magnitude
        donor_e = reaction.donor_half.E_standard_prime
        acceptor_e = reaction.acceptor_half.E_standard_prime
    else:
        delta_g = reaction.delta_G.magnitude
        donor_e = reaction.donor_half.E
        acceptor_e = reaction.acceptor_half.E
    per_8 = 8.0 * delta_g / float(reaction.n_electrons)
    return per_8, donor_e.to("V").magnitude, acceptor_e.to("V").magnitude


def save_slide(figure, name):
    for suffix in ("svg", "png"):
        figure.savefig(SLIDES / f"{name}.{suffix}", dpi=200, bbox_inches="tight")


summary = pd.DataFrame(
    {
        version: {
            SLIDE_REACTIONS[key]["label"]: slide_energy(slide_reaction(key, version), version)[0]
            for key in SLIDE_REACTIONS
        }
        for version in VERSIONS
    }
)
summary.columns = ["ΔG°′ per 8 e⁻ (kJ)", "ΔG in situ per 8 e⁻ (kJ)"]
summary.round(1)

# %% [markdown]
# ### Slide 1: the ladder
#
# Potential runs down the page, as on the redox tower: the best donors at the
# top, the best acceptors at the bottom. Electrons falling down the page
# release energy, electrons pushed up it cost energy. Each column is one
# habitat and its arrow runs from its donor couple to its acceptor couple.

# %%
LADDER_ORDER = ("sediment", "coupled", "water")
COLUMN_SPACING = 1.7  # wide enough that a couple's label clears the next arrow


def plot_ladder(version, figsize=(13.0, 6.8)):
    figure, ax = plt.subplots(figsize=figsize)
    for i, key in enumerate(LADDER_ORDER):
        x = COLUMN_SPACING * i
        reaction = slide_reaction(key, version)
        per_8, donor_e, acceptor_e = slide_energy(reaction, version)
        # Donor labels sit just above their line and acceptor labels just
        # below, so the two stay apart even where the potentials coincide.
        for e, couple, colour, role, offset, align in (
            (donor_e, reaction.donor, PALETTE["oxidation"], "donor", 4, "bottom"),
            (acceptor_e, reaction.acceptor, PALETTE["reduction"], "acceptor", -4, "top"),
        ):
            ax.hlines(e, x - 0.22, x + 0.22, color=colour, linewidth=3.0)
            ax.annotate(
                f"{role}  ${couple.label}$  {e:+.2f} V",
                xy=(x + 0.25, e),
                xytext=(0, offset),
                textcoords="offset points",
                va=align,
                fontsize=10,
                color=colour,
            )
        verdict = PALETTE["exergonic"] if per_8 < 0 else PALETTE["endergonic"]
        ax.annotate(
            "",
            xy=(x, acceptor_e),
            xytext=(x, donor_e),
            arrowprops={"arrowstyle": "-|>", "color": verdict, "linewidth": 2.2},
        )
        ax.text(
            x - 0.27,
            (donor_e + acceptor_e) / 2.0,
            f"{per_8:+.0f} kJ\nper 8 e⁻",
            ha="right",
            va="center",
            fontsize=11,
            fontweight="bold",
            color=verdict,
        )
    ax.set_xticks([COLUMN_SPACING * i for i in range(len(LADDER_ORDER))])
    ax.set_xticklabels([SLIDE_REACTIONS[key]["column"] for key in LADDER_ORDER], fontsize=10)
    ax.set_xlim(-0.85, COLUMN_SPACING * (len(LADDER_ORDER) - 1) + 1.25)
    low, high = ax.get_ylim()
    ax.set_ylim(high + 0.08, low - 0.08)  # inverted: donors at the top
    ax.set_ylabel(("E°′" if version == "standard" else "E") + " (V)", fontsize=11)
    ax.grid(axis="y", color=PALETTE["grid"], linewidth=0.6)
    ax.set_title(
        "Neither habitat can pay on its own; the cell joins them\n"
        + VERSIONS[version]
        + ("" if version == "standard" else " (pH 7.5 sediment and cell, 7.8 water)"),
        fontsize=13,
    )
    figure.tight_layout()
    return figure


for version in VERSIONS:
    figure = plot_ladder(version)
    save_slide(figure, f"1_ladder_{version}")
    plt.show()

# %% [markdown]
# ### Slides 2–4: the half reactions

# %%
for number, key in enumerate(("sediment", "water", "coupled"), start=2):
    for version in VERSIONS:
        reaction = slide_reaction(key, version)
        figure = plot_half_reactions(
            reaction, n_electrons=None, at_conditions=(version == "in_situ"), figsize=(12.0, 4.4)
        )
        ax = figure.axes[0]
        ax.set_title(
            f"{SLIDE_REACTIONS[key]['label']} ({VERSIONS[version]})\n{ax.get_title()}",
            fontsize=12,
            pad=14,
        )
        figure.tight_layout()
        save_slide(figure, f"{number}_{key}_{version}")
        plt.show()

print("written:", ", ".join(sorted(p.name for p in SLIDES.glob("*.png"))))

# %% [markdown]
# **Reading the six half-reaction slides together.** In the sediment the two
# potentials nearly coincide, so the reaction is close to equilibrium: a
# little downhill at standard conditions and essentially zero in situ. In the
# bottom water the donor, water, sits *below* the acceptor on the tower, so
# the reaction is uphill by more than 300 kJ per 8 electrons. The cell takes
# the top couple of one habitat and the bottom couple of the other, and the
# gap between them is more than half a volt.
#
# **One caution for the talk.** These slides pair what each habitat holds *in
# bulk*. A free energy does not show scarcity. Bottom water does contain a
# trace of sulfide, and with nitrate it would react just as exergonically,
# because ΔG moves by only $RT \ln 10$, about 5.4 kJ, per tenfold dilution
# of one reactant:

# %%
trace = BOTTOM_WATER.replace(
    total_concentrations={**BOTTOM_WATER.total_concentrations, "sulfide": 1e-9}
)
trace_reaction = mt.Reaction.from_couples(
    donor=("HS-", "SO4-2"), acceptor=("NH4+", "NO3-"), conditions=trace, normalize_to="whole"
)
print(
    f"1 nM sulfide with 25 µM nitrate, in the bottom water: {trace_reaction.delta_G.magnitude:+.0f} kJ"
)
print(f"RT ln 10 at 10 °C: {R_KJ * temperature_k * np.log(10):.2f} kJ/mol")

# %% [markdown]
# The reaction is as favourable in the water as in the cell; there is just
# almost nothing to run it on. What the habitats lack is supply, and what the
# cell supplies is the meeting.

# %% [markdown]
# ## The reverse coupling: ammonium as the donor (class project)
#
# Everything above runs electrons from sulfur to nitrogen. The project question
# runs them the other way: **can an anoxic organism oxidise ammonium with a
# sulfur compound as the acceptor?** The sediment slide already showed one case,
# ammonium oxidised by sulfate (*sulfammox*). This section adds elemental sulfur
# and dimethyl sulfoxide (DMSO), and asks what happens if ammonium is taken
# past N₂.
#
# **Conditions** (the project defaults): 10 °C, pH 7.5, 10 mM sulfate, 1 mM total
# ammonia, 0.1 mM total sulfide, N₂ at 0.78 bar (air), 1 µM nitrite and nitrate,
# 10 nM N₂O, 1 nM each of DMS and DMSO, COS at 0.5 ppb (5 × 10⁻¹⁰ atm), CO₂
# at 10⁻³ atm, solids at unit activity. Elemental sulfur is taken two ways:
# solid α-S₈ at unit activity, the case where the cell reaches the solid itself
# by contact or extracellular electron transfer; and dissolved S₈(aq) at its
# saturation, 11 nM at 10 °C, the case where the cell must take sulfur up.
#
# **What is not here yet**: the protonated polysulfides HSₙ⁻, whose acid
# constants could not be traced to a readable source, and Frost-diagram
# overlays of the new species. Both are in the README's *Future work*. The
# iron sulfides, the sinks and the pyrite reactions are at the end of this
# section.
#
# **S₈(aq) and COS are not in any database either.** S₈(aq) comes from
# Kamyshny's (2009) solubility measurements: ΔG = +42.93 kJ and ΔH = +47.4 kJ
# for S₈(s) → S₈(aq). COS(g) is from the NIST-JANAF tables, and COS(aq) from
# that by its Henry's law constant (0.020 mol L⁻¹ bar⁻¹ at 25 °C). All three
# are marked unverified, and away from 25 °C each follows its partner species
# through a measured enthalpy, with a warning.
#
# **DMSO is not in any database** (pyGCC or OBIGT). Its formation energy is
# derived from the DMSO/DMS potential of +0.160 V at pH 7 (Wood 1981), on this
# library's DMS, and is marked unverified. It is tabulated at 25 °C only; at
# 10 °C the library holds the DMSO/DMS standard potential at its 25 °C value
# and warns. An unknown reaction entropy of ±100 J/(mol K) would move it by
# about ±1.5 kJ/mol.
#
# The half reactions, as reductions:
#
# $$SO_4^{2-} + 9H^+ + 8e^- \rightarrow HS^- + 4H_2O$$
#
# $$S^0 + H^+ + 2e^- \rightarrow HS^-$$
#
# $$(CH_3)_2SO + 2H^+ + 2e^- \rightarrow (CH_3)_2S + H_2O \qquad E^{\circ\prime} = +0.160\ \text{V}$$
#
# $$S_8(aq) + 8H^+ + 16e^- \rightarrow 8HS^-$$
#
# $$S^0 + CO_2 + 2H^+ + 2e^- \rightarrow COS + H_2O$$
#
# $$N_2 + 8H^+ + 6e^- \rightarrow 2NH_4^+$$
#
# All thirteen reactions are in the library's catalogue, in the group
# *ammonium oxidation, sulfur acceptors*. Per 2 electrons, at standard prime
# and in situ, with the number of ions (−20 kJ/mol each, Schink 1997) that one
# NH₄⁺ could pump. Ammonium gives 3 electrons on its way to N₂, so **one ion per
# NH₄⁺ is −13.3 kJ per 2 e⁻**, not −20.

# %%
PROJECT = mt.Conditions(
    temperature_c=10.0,
    pH=7.5,
    total_concentrations={"sulfate": 10e-3, "ammonia": 1e-3, "sulfide": 1e-4, "nitrite": 1e-6},
    concentrations={
        "NO3-": 1e-6,
        "N2O(aq)": 1e-8,
        "dimethyl sulfide": 1e-9,
        "DMSO(aq)": 1e-9,
        "S8(aq)": 1.1e-8,  # saturation at 10 C (Kamyshny 2009); 19 nM is a 25 C figure
    },
    partial_pressures={"N2(g)": 0.78, "CO2(g)": 1e-3, "COS(g)": 0.5e-9},
)
REVERSE = [
    entry.name for entry in mt.default_library().in_group("ammonium oxidation, sulfur acceptors")
]
ONE_ION_PER_2E = -20.0 * 2.0 / 3.0  # one ion per NH4+, which gives 3 e- on its way to N2


def per_2e(name, conditions, standard=False):
    reaction = mt.metabolism(name).build(conditions)
    value = reaction.delta_G_standard_prime if standard else reaction.delta_G
    return 2.0 * value.magnitude / float(reaction.n_electrons), reaction


with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always")
    rows = []
    for name in REVERSE:
        in_situ, reaction = per_2e(name, PROJECT)
        g0, _ = per_2e(name, standard, standard=True)
        electrons_per_nh4 = float(reaction.n_electrons) / mt.metabolism(name).turnovers(reaction)
        rows.append(
            {
                "reaction": mt.metabolism(name).label,
                "ΔG°′ per 2 e⁻": g0,
                "ΔG per 2 e⁻": in_situ,
                "ions per NH₄⁺": (
                    -in_situ * electrons_per_nh4 / 2.0 / 20.0 if in_situ < 0 else np.nan
                ),
            }
        )
reverse_table = pd.DataFrame(rows).set_index("reaction")
notes = sorted(
    {
        str(w.message).split(".")[0]
        for w in caught
        if any(key in str(w.message) for key in ("DMSO", "COS", "S8"))
    }
)
print("\n".join(notes))
reverse_table.round(1)


# %% [markdown]
# Read down the in-situ column:
#
# * **DMSO pays well**: −74 kJ per 2 e⁻, about 5.6 ions per NH₄⁺. It is the one
#   acceptor here with a potential well above N₂/NH₄⁺ (+0.16 V against about
#   −0.28 V for N₂ gas at pH 7). What it lacks is supply: the project puts it
#   at 1 nM.
# * **Solid S⁰ only just pays one ion**: −14.4 kJ per 2 e⁻, 1.1 ions per NH₄⁺.
#   Its standard value is close to zero (−1.7); the energy comes from keeping
#   the sulfide low.
# * **Sulfammox to sulfide does not pay one ion**: −3.3 kJ per 2 e⁻, a quarter
#   of an ion per NH₄⁺. To S⁰ it is uphill (+0.4).
# * **Past N₂, nothing pays.** Every route to N₂O, nitrite or nitrate is uphill
#   by 50 to 110 kJ per 2 e⁻, with either acceptor.
# * **COS as the product costs energy**: −5.6 kJ per 2 e⁻ with S⁰ (−1.1 with
#   sulfate), against −14.4 for the same S⁰ reduced to HS⁻. The gap is COS
#   hydrolysis, worked out below. The quick estimate was −7 to −8.
# * **Dissolved S₈ at saturation matches the solid**: −14.4 either way, as it
#   must, since the dissolved sulfur is in equilibrium with the solid.
#
# **Against the expected values.** The quick estimates (sulfammox ≈ −10, S⁰
# ≈ −20, DMSO ≈ −85, past N₂ +50 to +110) fit the standard-prime column for
# sulfammox (−11.8) and DMSO (−84.5), and the in-situ column past N₂. The
# in-situ values for the three N₂-forming reactions are less negative than the
# estimates by more than 3 kJ, and one term accounts for most of it:
# **ammonium at 1 mM**. Each 2 e⁻ consumes ⅔ NH₄⁺, which costs
# ⅔ RT ln 1000 = 10.8 kJ at 10 °C. Changing one condition at a time:

# %%
print(f"one ion per NH4+ = {ONE_ION_PER_2E:.1f} kJ per 2 e-")
for name in ("sulfammox", "ammonium_oxidation_sulfur", "ammonium_oxidation_dmso"):
    steps = {"ΔG°′ (25 °C, pH 7, unit activity)": per_2e(name, standard, standard=True)[0]}
    steps["in situ"] = per_2e(name, PROJECT)[0]
    unit_nh4 = PROJECT.replace(
        total_concentrations={**PROJECT.total_concentrations, "ammonia": 1.0}
    )
    steps["in situ, NH₄⁺ at 1 M"] = per_2e(name, unit_nh4)[0]
    steps["in situ, at 25 °C"] = per_2e(name, PROJECT.replace(temperature_c=25.0))[0]
    print(name, "  ".join(f"{k}: {v:+.1f}" for k, v in steps.items()))


# %% [markdown]
# With ammonium at 1 M, DMSO lands on −85 and sulfammox on −14. For S⁰ the
# estimate of −20 lies between the in-situ value at 10 °C (−14.4) and at 25 °C
# (−18.7): this reaction releases 5/3 H⁺ and one HS⁻ per 2 e⁻, so its entropy
# term is large and the temperature matters by about 4 kJ.
#
# ### Solid or dissolved sulfur
#
# The standard free energies differ a lot: S₈(aq)'s standard state is 1 M,
# far above saturation, so per 2 e⁻ it carries ⅛ of the +42.9 kJ dissolution
# energy as extra drive. In situ, the only difference is how far the dissolved
# sulfur is from saturation, and it enters as ⅛ RT ln(ratio) per 2 e⁻: a
# factor of ten in S₈(aq) moves the reaction by 0.7 kJ.

# %%
backend = mt.get_backend()
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    dissolution = (
        backend.delta_Gf("S8(aq)", PROJECT.temperature_c)
        - 8 * backend.delta_Gf("Sulfur(s)", PROJECT.temperature_c)
    ).magnitude
    rt = 8.314462618e-3 * (PROJECT.temperature_c + 273.15)
    saturation = np.exp(-dissolution / rt)
    print(f"S8(aq) saturation at {PROJECT.temperature_c:g} C: {saturation * 1e9:.1f} nM")
    sulfur_rows = {"solid S⁰, unit activity": per_2e("ammonium_oxidation_sulfur", PROJECT)}
    for label, s8 in [("at saturation", saturation), ("1 nM", 1e-9), ("0.1 nM", 1e-10)]:
        case = PROJECT.replace(concentrations={**PROJECT.concentrations, "S8(aq)": s8})
        sulfur_rows[f"S₈(aq), {label}"] = per_2e("ammonium_oxidation_dissolved_sulfur", case)
    sulfur_table = pd.DataFrame(
        {
            "ΔG per 2 e⁻": {k: v[0] for k, v in sulfur_rows.items()},
            "ΔG°′ per 2 e⁻ (10 °C)": {
                k: 2 * v[1].delta_G_standard_prime.magnitude / float(v[1].n_electrons)
                for k, v in sulfur_rows.items()
            },
        }
    )
sulfur_table.round(2)


# %% [markdown]
# A cell that has to take sulfur up from solution loses almost nothing
# thermodynamically, as long as the dissolved sulfur stays near saturation.
# It drops below one ion per NH₄⁺ (−13.3) only when S₈(aq) falls to about a
# tenth of a nanomolar. What dissolved sulfur at 11 nM limits is rate, and
# this calculation says nothing about rate.
#
# ### COS: the product, and its hydrolysis
#
# Making COS instead of HS⁻ is the sulfide route with COS hydrolysis run
# backwards. Hydrolysis is not a redox reaction:
#
# $$COS + H_2O \rightarrow CO_2 + HS^- + H^+$$
#
# So the COS variant and the sulfide variant must differ by exactly the
# hydrolysis free energy, at any conditions. The cell checks that.

# %%
from microbial_thermo.reaction import gibbs, standard_gibbs  # noqa: E402

registry = mt.default_registry()
HYDROLYSIS = {
    registry.resolve("COS(g)"): -1,
    registry.resolve("H2O"): -1,
    registry.resolve("CO2(g)"): 1,
    registry.resolve("HS-"): 1,
    registry.resolve("H+"): 1,
}
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    hydrolysis_standard = standard_gibbs(HYDROLYSIS, PROJECT, backend).magnitude
    hydrolysis = gibbs(HYDROLYSIS, PROJECT, backend).magnitude
    to_sulfide = per_2e("ammonium_oxidation_sulfur", PROJECT)[0]
    to_cos = per_2e("ammonium_oxidation_sulfur_to_cos", PROJECT)[0]
print(
    f"COS(g) + H2O -> CO2(g) + HS- + H+: ΔG° {hydrolysis_standard:+.1f}, in situ {hydrolysis:+.1f} kJ"
)
print(
    f"S0 -> HS- route {to_sulfide:+.2f} = COS route {to_cos:+.2f} + hydrolysis {hydrolysis:+.2f}"
    f" (difference {to_sulfide - to_cos - hydrolysis:+.1e})"
)


# %% [markdown]
# Hydrolysis is downhill even at 0.5 ppb COS. A cell that made COS would leave
# the hydrolysis energy, about 9 kJ per 2 e⁻, to whatever hydrolysed it;
# carbonic anhydrase does that readily. With COS as the product, the S⁰
# reaction no longer pays one ion.
#
# ### How sulfide sets the energy
#
# Sulfide is the product of both sulfur acceptors, so removing it is what
# makes them pay. Each line below holds everything else at the defaults.

# %%
SULFIDE = np.logspace(-9, -2, 57)
LINES = {
    "ammonium_oxidation_sulfur": ("NH₄⁺ + S⁰(s) → N₂ + HS⁻", "#1B9E77"),
    "sulfammox": ("NH₄⁺ + SO₄²⁻ → N₂ + HS⁻", "#D95F02"),
    "sulfammox_to_sulfur": ("NH₄⁺ + SO₄²⁻ → N₂ + S⁰(s)", "#7570B3"),
}
curves = {}
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    for name in LINES:
        curves[name] = np.array(
            [
                per_2e(
                    name,
                    PROJECT.replace(
                        total_concentrations={**PROJECT.total_concentrations, "sulfide": s}
                    ),
                )[0]
                for s in SULFIDE
            ]
        )
    dmso_in_situ = per_2e("ammonium_oxidation_dmso", PROJECT)[0]

for name, values in curves.items():
    floor = SULFIDE[values <= ONE_ION_PER_2E]
    reach = f"below {floor.max():.1e} M" if floor.size else "nowhere on this axis"
    print(f"{name}: {values[0]:+.1f} at 1 nM, {values[-1]:+.1f} at 10 mM; one ion per NH4+ {reach}")


# %% [markdown]
# Elemental sulfur clears one ion per NH₄⁺ below about 0.13 mM total sulfide,
# so the project's 0.1 mM sits just on the paying side. Sulfammox to sulfide
# never reaches the floor on this axis: even at 1 nM sulfide it gives −10 kJ
# per 2 e⁻. Sulfammox to S⁰ makes no sulfide and does not move. Whether an
# iron sulfide sink changes this is the last part of the section.
#
# The figure is written to `figures_out/14_slides/` with the other slides.
#
# **Colour check.** The line colours are ColorBrewer Dark2. The cell below
# simulates protan, deutan and tritan vision (Machado et al. 2009, full
# severity) and reports the smallest CIE76 difference between any two colours.
# It is a report, not a test.

# %%
figure, ax = plt.subplots(figsize=(6.4, 4.2))
# Direct labels: (x position, offset in points, vertical alignment) per line.
LABEL_AT = {
    "ammonium_oxidation_sulfur": (1e-2, (4, 0), "center"),
    "sulfammox": (1e-6, (0, -6), "top"),
    "sulfammox_to_sulfur": (1e-8, (0, 3), "bottom"),
}
for name, (label, colour) in LINES.items():
    values = curves[name]
    ax.plot(SULFIDE, values, color=colour, linewidth=2.0)
    x, offset, align = LABEL_AT[name]
    ax.annotate(
        label,
        xy=(x, np.interp(np.log10(x), np.log10(SULFIDE), values)),
        xytext=offset,
        textcoords="offset points",
        va=align,
        fontsize=8.5,
        color=colour,
    )
ax.axhline(0.0, color="#999999", linewidth=0.8)
ax.axhline(ONE_ION_PER_2E, color="#555555", linewidth=1.0, linestyle="--")
ax.annotate(
    "one ion per NH₄⁺",
    xy=(SULFIDE[0], ONE_ION_PER_2E),
    xytext=(2, -3),
    textcoords="offset points",
    va="top",
    fontsize=8.5,
    color="#555555",
)
ax.axvline(1e-4, color="#BBBBBB", linewidth=0.8, linestyle=":")
ax.annotate(
    "0.1 mM",
    xy=(1e-4, 1.0),
    xycoords=("data", "axes fraction"),
    xytext=(3, -3),
    textcoords="offset points",
    va="top",
    fontsize=8,
    color="#888888",
)
ax.annotate(
    f"NH₄⁺ + DMSO → N₂ + DMS: {dmso_in_situ:.0f}, off scale".replace("-", "−"),
    xy=(0.98, 0.03),
    xycoords="axes fraction",
    ha="right",
    fontsize=8.5,
    color="#E7298A",
)
ax.set_xscale("log")
ax.set_xlim(SULFIDE[0], SULFIDE[-1])
ax.set_ylim(top=4.5)  # room for the label on the sulfate-to-S0 line
ax.set_xlabel("total sulfide (M)")
ax.set_ylabel("ΔG (kJ per 2 e⁻)")
ax.tick_params(which="both", direction="in", top=True, right=True)
figure.tight_layout()
figure.savefig(SLIDES / "15_ammonium_sulfur_acceptors.png", dpi=200, bbox_inches="tight")
figure.savefig(SLIDES / "15_ammonium_sulfur_acceptors.svg", bbox_inches="tight")
plt.show()


# %%
# Colour-vision check: Machado, Oliveira & Fernandes (2009) matrices at full
# severity, in linear RGB, then the smallest CIE76 colour difference between
# any two line colours. Reported, not enforced.
MACHADO = {
    "protan": [
        [0.152286, 1.052583, -0.204868],
        [0.114503, 0.786281, 0.099216],
        [-0.003882, -0.048116, 1.051998],
    ],
    "deutan": [
        [0.367322, 0.860646, -0.227968],
        [0.280085, 0.672501, 0.047413],
        [-0.011820, 0.042940, 0.968881],
    ],
    "tritan": [
        [1.255528, -0.076749, -0.178779],
        [-0.078411, 0.930809, 0.147602],
        [0.004733, 0.691367, 0.303900],
    ],
}


def _linear(rgb):
    rgb = np.asarray(rgb, dtype=float)
    return np.where(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055) ** 2.4)


def _lab(linear_rgb):
    xyz = np.array(
        [[0.4124, 0.3576, 0.1805], [0.2126, 0.7152, 0.0722], [0.0193, 0.1192, 0.9505]]
    ) @ np.clip(linear_rgb, 0, 1)
    xyz = xyz / np.array([0.95047, 1.0, 1.08883])
    f = np.where(xyz > 0.008856, np.cbrt(xyz), 7.787 * xyz + 16 / 116)
    return np.array([116 * f[1] - 16, 500 * (f[0] - f[1]), 200 * (f[1] - f[2])])


from matplotlib.colors import to_rgb  # noqa: E402

line_colours = {label: colour for label, colour in LINES.values()}
line_colours["DMSO label"] = "#E7298A"
for vision, matrix in [("normal", np.eye(3)), *MACHADO.items()]:
    labs = {k: _lab(np.asarray(matrix) @ _linear(to_rgb(c))) for k, c in line_colours.items()}
    keys = list(labs)
    pairs = [
        (np.linalg.norm(labs[a] - labs[b]), a, b) for i, a in enumerate(keys) for b in keys[i + 1 :]
    ]
    worst = min(pairs)
    print(f"{vision:7s} smallest ΔE = {worst[0]:5.1f}  ({worst[1]} vs {worst[2]})")

# %% [markdown]
# ### Iron sulfide sinks
#
# With Fe²⁺ in the water, the sulfide an acceptor makes can leave as an iron
# sulfide instead of staying dissolved, as FeS does for S⁰
# disproportionation in notebook 07. The reaction then consumes Fe²⁺ instead
# of releasing HS⁻:
#
# $$2NH_4^+ + 3S^0 + 3Fe^{2+} \rightarrow N_2 + 3FeS + 8H^+$$
#
# $$2NH_4^+ + 6S^0 + 3Fe^{2+} \rightarrow N_2 + 3FeS_2 + 8H^+$$
#
# The FeS is mackinawite, the iron sulfide that forms first in sediments. No
# pyGCC database has it; **Thermoddem** (Blanc et al. 2012), bundled with
# pyGCC, does, as a log K with a temperature function, and the library reads
# it the way it reads the GWB minerals. Pyrite rebuilt the same way lands
# 0.75 kJ/mol from pyGCC's own pyrite, which is the size of the error this
# route carries. **Fe²⁺ is 10 µM here**, an assumption; the figure scans it.

# %%
IRON = PROJECT.replace(
    concentrations={**PROJECT.concentrations, "Fe++": 1e-5},
    partial_pressures={**PROJECT.partial_pressures, "H2(g)": 1e-6},
)
SINKS = {
    "ammonium_oxidation_sulfur_fes_sink": ("S⁰ → FeS", "#1B9E77", "-"),
    "ammonium_oxidation_sulfur_pyrite_sink": ("S⁰ → FeS₂", "#1B9E77", "--"),
    "sulfammox_fes_sink": ("SO₄²⁻ → FeS", "#D95F02", "-"),
    "sulfammox_pyrite_sink": ("SO₄²⁻ → FeS₂", "#D95F02", "--"),
}
FE2 = np.logspace(-9, -3, 49)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    sink_curves = {
        name: np.array(
            [
                per_2e(name, IRON.replace(concentrations={**IRON.concentrations, "Fe++": fe}))[0]
                for fe in FE2
            ]
        )
        for name in SINKS
    }
    sink_table = pd.Series(
        {SINKS[name][0]: per_2e(name, IRON)[0] for name in SINKS}, name="ΔG per 2 e⁻"
    )
    # How far the default water is from mackinawite saturation.
    FES_DISSOLUTION = {
        registry.resolve("Mackinawite"): -1,
        registry.resolve("H+"): -1,
        registry.resolve("Fe++"): 1,
        registry.resolve("HS-"): 1,
    }
    fes_dissolution = gibbs(FES_DISSOLUTION, IRON, backend).magnitude
    gain = (
        per_2e("ammonium_oxidation_sulfur_fes_sink", IRON)[0]
        - per_2e("ammonium_oxidation_sulfur", IRON)[0]
    )
rt_ln10 = 8.314462618e-3 * (IRON.temperature_c + 273.15) * np.log(10)
print(f"mackinawite saturation index at the defaults: {fes_dissolution / rt_ln10:+.2f}")
print(f"FeS sink gain over the HS- route: {gain:+.2f} kJ per 2 e- (= -ΔG of FeS dissolution)")
for name, values in sink_curves.items():
    pays = FE2[values <= ONE_ION_PER_2E]
    where = f"from {pays.min():.0e} M Fe2+" if pays.size else "nowhere on this axis"
    print(f"{SINKS[name][0]}: one ion per NH4+ {where}")
sink_table.round(1)

# %%
figure, ax = plt.subplots(figsize=(6.4, 4.2))
SINK_LABEL_AT = {
    "ammonium_oxidation_sulfur_fes_sink": (1e-4, (0, 4), "bottom"),
    "ammonium_oxidation_sulfur_pyrite_sink": (1e-7, (0, 4), "bottom"),
    "sulfammox_fes_sink": (1e-5, (0, 4), "bottom"),
    "sulfammox_pyrite_sink": (1e-4, (0, 3), "bottom"),
}
for name, (label, colour, style) in SINKS.items():
    ax.plot(FE2, sink_curves[name], color=colour, linestyle=style, linewidth=2.0)
    x, offset, align = SINK_LABEL_AT[name]
    ax.annotate(
        label,
        xy=(x, np.interp(np.log10(x), np.log10(FE2), sink_curves[name])),
        xytext=offset,
        textcoords="offset points",
        va=align,
        fontsize=8.5,
        color=colour,
    )
ax.axhline(0.0, color="#999999", linewidth=0.8)
ax.axhline(ONE_ION_PER_2E, color="#555555", linewidth=1.0, linestyle=":")
ax.annotate(
    "one ion per NH₄⁺",
    xy=(FE2[0], ONE_ION_PER_2E),
    xytext=(2, -3),
    textcoords="offset points",
    va="top",
    fontsize=8.5,
    color="#555555",
)
ax.set_xscale("log")
ax.set_xlim(FE2[0], FE2[-1])
ax.set_xlabel("Fe²⁺ (M)")
ax.set_ylabel("ΔG (kJ per 2 e⁻)")
ax.tick_params(which="both", direction="in", top=True, right=True)
figure.tight_layout()
figure.savefig(SLIDES / "16_ammonium_iron_sulfide_sinks.png", dpi=200, bbox_inches="tight")
figure.savefig(SLIDES / "16_ammonium_iron_sulfide_sinks.svg", bbox_inches="tight")
plt.show()


# %% [markdown]
# **Does a sink make it pay?** For S⁰, yes. At 10 µM Fe²⁺ and 0.1 mM
# sulfide the water is already supersaturated with mackinawite (saturation
# index +1.8), so trapping the sulfide as FeS adds exactly the free energy of
# that precipitation, 9.6 kJ per 2 e⁻, taking S⁰ from −14.4 to −24. It pays
# one ion per NH₄⁺ from about 0.1 µM Fe²⁺ upward. Water at FeS saturation
# would gain nothing: the sink only helps to the extent the sulfide is out of
# equilibrium with it. Pyrite is so insoluble that the S⁰ → FeS₂ route is
# −64 to −96 kJ per 2 e⁻ across the whole axis, but pyrite does not
# precipitate directly from solution at these temperatures (it forms through
# FeS), so that line is an upper bound, not a pathway.
#
# For sulfate the sink barely matters: each 2 e⁻ moves only ¼ (FeS) or ⅐
# (FeS₂) of a sulfur atom. Sulfammox with an FeS sink never pays one ion; with
# a pyrite sink it reaches the line only at about 1 mM Fe²⁺.
#
# The two figures share colours: teal for S⁰, orange for sulfate. Solid lines
# are FeS, dashed FeS₂, so the colour check above covers this figure too.
#
# ### Pyrite: the Thiel et al. (2019) checks
#
# Thiel et al. (2019) grew a methanogenic enrichment on pyrite formation,
# FeS + H₂S → FeS₂ + H₂, and give its ΔG°′ as about −41 kJ, and −64 to −75 kJ
# for FeS reacting with polysulfide. The table computes both with each FeS
# phase. The reaction has no H⁺, so ΔG°′ = ΔG°.

# %%
G25 = {}
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    for name in (
        "Mackinawite",
        "FeS(am)",
        "Troilite",
        "Pyrite",
        "Marcasite",
        "H2S(aq)",
        "H2(g)",
        "H2(aq)",
        "HS-",
        "Sulfur(s)",
        "S4--",
        "S5--",
    ):
        G25[name] = backend.delta_Gf(name, 25.0).magnitude
rt_ln10_25 = 8.314462618e-3 * 298.15 * np.log(10)
thiel = {}
for fes in ("Mackinawite", "FeS(am)", "Troilite"):
    thiel[fes] = {
        "+ H₂S → FeS₂ + H₂(g)": G25["Pyrite"] + G25["H2(g)"] - G25[fes] - G25["H2S(aq)"],
        "+ H₂S → FeS₂ + H₂(aq)": G25["Pyrite"] + G25["H2(aq)"] - G25[fes] - G25["H2S(aq)"],
        "+ S⁰ → FeS₂": G25["Pyrite"] - G25[fes] - G25["Sulfur(s)"],
        # FeS + Sn2- + H+ -> FeS2 + HS- + (n-2) S0, at pH 7
        **{
            f"+ S{n}²⁻ → FeS₂ + HS⁻ + {n - 2}S⁰ (pH 7)": (
                G25["Pyrite"]
                + G25["HS-"]
                + (n - 2) * G25["Sulfur(s)"]
                - G25[fes]
                - G25[f"S{n}--"]
                + 7 * rt_ln10_25
            )
            for n in (4, 5)
        },
    }
print(f"marcasite - pyrite: {G25['Marcasite'] - G25['Pyrite']:+.2f} kJ/mol (NIST-JANAF)")
pd.DataFrame(thiel).round(1)


# %% [markdown]
# **Against Thiel's −41 kJ**: the closest the library comes is −36 (FeS(am),
# H₂ as gas), 5 kJ short; with mackinawite it is −33, and with dissolved H₂
# about 18 kJ less negative again. The FeS phase moves the answer by 3 kJ and
# the H₂ standard state by 18, so the comparison turns on which data Thiel
# used, and the paper was not read here. **The polysulfide range**, −64 to
# −75, is matched by FeS + S₄²⁻ or S₅²⁻ written to release HS⁻ at pH 7 (−74 to
# −81); FeS + S⁰ gives −61 to −64. The polysulfides S₂²⁻ to S₅²⁻ are in pyGCC;
# their protonated forms are not.
#
# ### Pyrite as donor and as acceptor
#
# At the same defaults, with Fe²⁺ at 10 µM and H₂ at 10⁻⁶ bar. Per 2 e⁻, and
# per pyrite where pyrite is the substrate.

# %%
PYRITE = [
    "pyrite_oxidation_nitrate_to_n2",
    "pyrite_oxidation_nitrate_to_ammonium",
    "pyrite_formation_h2s",
    "pyrite_reductive_dissolution_h2",
    "ammonium_oxidation_pyrite",
]
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    pyrite_rows = {}
    for name in PYRITE:
        value, reaction = per_2e(name, IRON)
        entry = mt.metabolism(name)
        pyrite_rows[entry.label] = {
            "ΔG per 2 e⁻": value,
            "ΔG per turnover": reaction.delta_G.magnitude / entry.turnovers(reaction),
            "turnover": entry.turnover,
        }
pyrite_table = pd.DataFrame(pyrite_rows).T
pyrite_table.round(1)


# %% [markdown]
# * **Nitrate oxidises pyrite with a great deal to spare**: about −1190 kJ per
#   pyrite to N₂ (15 electrons, one from iron and seven from each sulfur), and
#   −700 kJ to ammonium. Thermodynamics is not what limits it; pyrite's
#   reactivity is.
# * **Pyrite does not serve as an acceptor for ammonium**: FeS₂ → FeS + HS⁻
#   with NH₄⁺ is +47 kJ per 2 e⁻. Nor does H₂ dissolve it reductively at
#   these conditions (+51).
# * **Pyrite formation from FeS and H₂S** is −41 kJ per FeS in situ (H₂ at
#   10⁻⁶ bar), the same number as Thiel's standard-prime figure here only by
#   coincidence.

# %% [markdown]
# The weakest pair is under deutan vision, the S⁰ line against the DMSO label.
# The label is text in its own corner, not a line, so position carries it.
#
# **Sources for this section**
#
# * Machado, G. M., Oliveira, M. M. & Fernandes, L. A. F. (2009) A
#   physiologically-based model for simulation of color vision deficiency.
#   *IEEE Trans. Vis. Comput. Graph.* 15, 1291–1298.
# * Schink, B. (1997) Energetics of syntrophic cooperation in methanogenic
#   degradation. *Microbiol. Mol. Biol. Rev.* 61, 262–280.
# * Schulte, M. (2010) *Aquat. Geochem.* 16, 621–637: the DMS data, via
#   OBIGT.
# * Blanc, P. et al. (2012) Thermoddem: a geochemical database focused on low
#   temperature water/rock interactions and waste materials. *Appl. Geochem.*
#   27, 2107–2116. Mackinawite, FeS(am) and greigite, from the V1.10 file
#   bundled with pyGCC.
# * Thiel, J. et al. (2019) Pyrite formation from FeS and H₂S is mediated
#   through microbial redox activity. *PNAS* 116, 6897–6902,
#   doi:10.1073/pnas.1814412116. The −41 and −64 to −75 kJ checks, as given
#   in the project brief; the paper was not read here.
# * Grønvold, F. & Westrum, E. F. (1976) and NIST-JANAF tables Fe-027 and
#   Fe-028: marcasite against pyrite.
# * Kamyshny, A. (2009) Solubility of cyclooctasulfur in pure water and sea
#   water at different temperatures. *Geochim. Cosmochim. Acta* 73, 6022–6028.
#   The S₈(aq) values; read from the abstract, not the paper.
# * Chase, M. W. (1998) NIST-JANAF Thermochemical Tables, 4th ed.,
#   *J. Phys. Chem. Ref. Data Monograph* 9: COS(g), table C-094.
# * Burkholder, J. B. et al. (2019) *Chemical Kinetics and Photochemical Data
#   for Use in Atmospheric Studies*, Evaluation 19, JPL Publication 19-5: the
#   COS Henry's law constant, via Sander's compilation (henrys-law.org).
# * Wood, P. M. (1981) The redox potential for dimethyl sulphoxide reduction
#   to dimethyl sulphide. *FEBS Lett.* 124, 11–14. The +0.160 V is the value
#   as commonly cited; the paper itself was not read here.

# microbial_thermo <a href="https://github.com/JamesRH/microbial_thermo"> <img src="https://raw.githubusercontent.com/JamesRH/microbial_thermo/main/static/logo.png"  align="left" height="250"/></a>

<!-- badges: start -->
![License: AGPL v3](https://img.shields.io/badge/License-AGPL_v3-blue.svg)
![Python 3.11](https://img.shields.io/badge/python-3.11-blue.svg)
[![Made with Jupyter](https://img.shields.io/badge/Made%20with-Jupyter-orange?logo=Jupyter&logoColor=white)](https://github.com/JamesRH/microbial_thermo/tree/main/notebooks)
[![Open in Streamlit](https://static.streamlit.io/badges/streamlit_badge_black_white.svg)](https://microbialthermo.streamlit.app)
<!-- badges: end -->

Thermodynamic calculations and figures for microbial physiology and
biogeochemistry. Given a redox couple or a whole reaction, it balances the
chemistry, computes $E^\circ$, $E^{\circ\prime}$ and $\Delta G$ from a real
thermodynamic database, and draws the three figures a course needs: a stacked
half-reaction diagram, a redox tower, and an interactive free-energy explorer.

Built as a teaching aid. Every result can be asked to show its work.

**Code not reviewed, not production ready scientific software**

**Backend:** [pyGCC](https://bitbucket.org/Tutolo-RTG/pygcc/) only.
**Range:** 0.01–100 °C, near-surface pressure.

---

## Web interface

For full capabilities, local use in jupyter lab notebooks and as a library,
see below. For quick reaction calculations,
[click here](https://microbialthermo.streamlit.app). For the interactive
diagrams — redox tower, Eh–pH, Frost, the syntrophic window — see
[jamesrh.github.io/microbial_thermo](https://jamesrh.github.io/microbial_thermo/),
which needs nothing running at all.

The web app exposes three of the library's teaching tools in a browser, no
install required: compound formation-energy ($\Delta G_f^\circ$) lookup with
name suggestions, half-reaction $E^\circ$/$E^{\circ\prime}$/$E$ potentials, and
a free-text reaction balancer with a $\Delta G^{\circ\prime}$ reveal. A shared
sidebar sets temperature, pH, concentrations and the activity model, so
results can move off the standard state without leaving the browser.
The reaction tool also builds any reaction in the curated catalogue, picked
by group, and warns when a result carries a 25 °C-only value to another
temperature. The sidebar has its own boxes for Fe²⁺ (for the iron-sulfide
sinks) and dissolved S₈(aq) (solid S⁰ is always at unit activity). A fourth
tab, **Species and terms**, lists every species the library knows: the names
it accepts, per-atom oxidation states, the source of its formation energy,
the temperatures it can be used at, and whether it is verified.

---

## Installation

```bash
source setup.sh
```

That one command builds the `microbial-thermo` environment if it is missing,
activates it, installs this package in editable mode, and registers the Jupyter
kernel. Pass `--force` to rebuild from scratch.

It must be **sourced**, not executed — activating an environment changes the
current shell, and a subshell would discard that. Running it directly prints a
reminder and exits rather than half-working.

Then launch the notebooks:

```bash
./run_notebooks.sh              # JupyterLab, notebooks/ directory, right kernel
./run_notebooks.sh --classic    # the classic Notebook interface
```

`run_notebooks.sh` is executed rather than sourced: it activates the environment
for its own process and leaves your shell alone.

<details>
<summary>Doing it by hand instead</summary>

```bash
mamba env create -f environment.yaml
mamba activate microbial-thermo
pip install -e .
```

Or piece by piece:

```bash
mamba create -n microbial-thermo python=3.11
mamba activate microbial-thermo
mamba install -c conda-forge numpy pandas scipy chempy sympy pint matplotlib seaborn plotly rdkit click jupytext pyyaml ipykernel ipywidgets ruff
pip install pygcc==1.5.3
```

```bash
mamba activate microbial-thermo
python -m ipykernel install --user --name microbial-thermo --display-name "microbial-thermo"
```

</details>

`pygcc` is installed with `pip` because it is not published on conda-forge;
PyPI is its only distribution channel. Everything else comes from conda-forge.

### Jupyter

Pick **microbial-thermo** as the notebook kernel. Notebooks in
`notebooks/` are paired to `.py` scripts with jupytext in `percent` format;
edit the `.py` and run `jupytext --sync <notebook>.ipynb`.

**Every notebook name below links to GitHub's rendered view**, outputs and
figures included — no clone, no kernel, no install. Browse them all at
[`notebooks/`](https://github.com/JamesRH/microbial_thermo/tree/main/notebooks).

| notebook | covers |
|---|---|
| [`01_half_reactions`](https://github.com/JamesRH/microbial_thermo/blob/main/notebooks/01_half_reactions.ipynb) | couples, balancing, oxidation states, show-your-work, the half-reaction figure |
| [`02_redox_tower_and_energy`](https://github.com/JamesRH/microbial_thermo/blob/main/notebooks/02_redox_tower_and_energy.ipynb) | the tower and its scale bar, the interactive tower, hydrogen and temperature sweeps, the syntrophy window, the interactive explorer |
| [`03_environmental_affinity`](https://github.com/JamesRH/microbial_thermo/blob/main/notebooks/03_environmental_affinity.ipynb) | pH speciation, the curated library, and the affinity ladder for a real porewater |
| [`04_when_the_library_refuses_to_guess`](https://github.com/JamesRH/microbial_thermo/blob/main/notebooks/04_when_the_library_refuses_to_guess.ipynb) | the three places the library asks instead of guessing: contested names, underdetermined equations, and averaged oxidation states |
| [`05_carbon`](https://github.com/JamesRH/microbial_thermo/blob/main/notebooks/05_carbon.ipynb) | the template for the element series: the ladder, the Frost curve, the Eh–pH field, and why formate is thermodynamically doomed and completely ordinary |
| [`06_nitrogen`](https://github.com/JamesRH/microbial_thermo/blob/main/notebooks/06_nitrogen.ipynb) | the widest ladder in biology, the honest gap where NO and N₂O should be, why nitrite falls apart, and why DNRA survives despite paying less |
| [`07_sulfur`](https://github.com/JamesRH/microbial_thermo/blob/main/notebooks/07_sulfur.ipynb) | elemental sulfur disproportionation: on the hull at unit activity, off it at 10 µM, and a living organism in the gap; thiosulfate and sulfite, which disproportionate everywhere; and why sulfide oxidisers store S⁰ globules, read off the step potentials |
| [`08_iron`](https://github.com/JamesRH/microbial_thermo/blob/main/notebooks/08_iron.ipynb) | mixed-valence rungs, why pyrite is refused one, and the three diagrams answering three different questions |
| [`09_manganese`](https://github.com/JamesRH/microbial_thermo/blob/main/notebooks/09_manganese.ipynb) | Mn(III) disproportionating in acid and surviving at pH 7, plus two documented flaws in the manganese data |
| [`10_arsenic`](https://github.com/JamesRH/microbial_thermo/blob/main/notebooks/10_arsenic.ipynb) | why reducing an aquifer mobilises arsenic: no insoluble sink, and a neutral arsenite that will not sorb |
| [`11_selenium`](https://github.com/JamesRH/microbial_thermo/blob/main/notebooks/11_selenium.ipynb) | the counter-example — measuring how much of the water window each element spends as a solid |
| [`12_chromium_and_uranium`](https://github.com/JamesRH/microbial_thermo/blob/main/notebooks/12_chromium_and_uranium.ipynb) | a Frost diagram with no honest zero, and a couple that ignores pH entirely |
| [`13_methanogenesis`](https://github.com/JamesRH/microbial_thermo/blob/main/notebooks/13_methanogenesis.ipynb) | every methanogenic substrate on one Frost diagram (methanogenesis as disproportionation), half reactions and ΔG°′ per CH₄ for H₂/CO₂, formate, acetate, methanol, methylammonium, trimethylammonium, methanethiol and DMS, syntrophy as three pages, H₂ floors and how methyl reducers exclude hydrogenotrophs, and reverse methanogenesis |
| [`14_nitrate_storing_sulfur_bacteria`](https://github.com/JamesRH/microbial_thermo/blob/main/notebooks/14_nitrate_storing_sulfur_bacteria.ipynb) | *Beggiatoa*, *Thioploca* and *Thiomargarita*: interactive N and S diagrams at a cold shelf sediment, the half reactions of sulfide oxidation with nitrate reduced to ammonium (DNRA), why DNRA ties denitrification per stored nitrate while losing 34 kJ/mol e⁻ per electron, why the nitrate vacuole buys separation, not energy, what a sulfur globule stores and costs, and eight presentation slides (standard and in situ) written to `figures_out/14_slides/` |
| [`photoAs`](https://github.com/JamesRH/microbial_thermo/blob/main/notebooks/photoAs.ipynb), [`photoFe`](https://github.com/JamesRH/microbial_thermo/blob/main/notebooks/photoFe.ipynb), [`photoNO2`](https://github.com/JamesRH/microbial_thermo/blob/main/notebooks/photoNO2.ipynb) | phototrophy: an uphill CO₂-fixation reaction per donor, then the photons that pay for it |
| [`Scratchbook`](https://github.com/JamesRH/microbial_thermo/blob/main/notebooks/Scratchbook.ipynb) | a worked problem end to end, starting from nothing but an equation string |

The numbered notebooks are committed with their outputs and are **executed by
the test suite** (`tests/test_notebooks.py`), so a library change that breaks
one is caught rather than discovered in class. They run from the `.py` pair,
never from the committed `.ipynb`, so the check does not depend on stored
outputs.

To regenerate the committed outputs after changing a notebook:

```bash
jupytext --sync --execute notebooks/02_redox_tower_and_energy.py
```

The `.py` and `.ipynb` of every pair are asserted to hold the same cells
(`TestNotebooksAreInSync`). Nothing else would catch drift — the execution
tests run from the `.py` on purpose, so a stale `.ipynb` breaks nothing and is
silently wrong for everyone reading it on GitHub. Outputs and execution
counters are free to differ; re-running two cells in JupyterLab is not drift.

**One caveat on the ipywidgets cells.** Notebook 02's interactive tower and
the `interactive_element` widgets in notebooks 05, 07 and 10 need a live
kernel. Their widget state is embedded, so JupyterLab and nbviewer render
them, but **GitHub's notebook viewer shows those cells blank**. Everything
around them — the static figures, the tables, the prose — renders normally.
The `save_html=` exports are the route that works with nothing behind them,
and they are the subject of the next section.

### The interactive pages

**[jamesrh.github.io/microbial_thermo](https://jamesrh.github.io/microbial_thermo/)**
is the landing page: a short summary, every page below, and the notebooks.

Twelve self-contained pages are published on **GitHub Pages**. Each bundles
Plotly, needs no server, no Python and no kernel — click and they run:

| page | what it is |
|---|---|
| [**Redox tower**](https://jamesrh.github.io/microbial_thermo/notebooks/tower_interactive.html) | the tower, with pH, temperature and oxidised:reduced ratio on sliders |
| [**Free-energy explorer**](https://jamesrh.github.io/microbial_thermo/notebooks/explorer_methanogenesis.html) | hydrogenotrophic methanogenesis across its conditions |
| [**Arsenic redox diagrams**](https://jamesrh.github.io/microbial_thermo/notebooks/arsenic_interactive.html) | Latimer, Frost and Eh–pH together, with temperature, pH and activity sliders and the `show` / `label` dropdowns |
| [**Carbon**](https://jamesrh.github.io/microbial_thermo/figures_out/elements/carbon_interactive.html), [**nitrogen**](https://jamesrh.github.io/microbial_thermo/figures_out/elements/nitrogen_interactive.html), [**sulfur**](https://jamesrh.github.io/microbial_thermo/figures_out/elements/sulfur_interactive.html), [**iron**](https://jamesrh.github.io/microbial_thermo/figures_out/elements/iron_interactive.html), [**manganese**](https://jamesrh.github.io/microbial_thermo/figures_out/elements/manganese_interactive.html) | the same three diagrams for each cycle element; static SVG and PNG copies sit beside them in `figures_out/elements/` |
| [**Methanogenic substrates**](https://jamesrh.github.io/microbial_thermo/notebooks/methanogenesis_interactive.html) | the same three diagrams for every methanogenic substrate (notebook 13), on an HS⁻/NH₄⁺ basis |
| [**Syntrophy: the H₂ producer alone**](https://jamesrh.github.io/microbial_thermo/notebooks/syntrophy_ethanol_oxidizer.html) | ethanol oxidation to acetate and H₂ (the "S organism"), across its conditions |
| [**Syntrophy: the methanogen alone**](https://jamesrh.github.io/microbial_thermo/notebooks/syntrophy_methanogen.html) | hydrogenotrophic methanogenesis at the same digester conditions |
| [**Syntrophy: both together**](https://jamesrh.github.io/microbial_thermo/notebooks/syntrophy_together.html) | the two against H₂ partial pressure, crossing, with the window where both pay shaded |

They are served from `main` at `/`, so they update on push; the source files
live in `notebooks/` and are regenerated by the notebook that owns each one.
A `.nojekyll` at the repository root makes Pages serve the tree verbatim.

**Why Pages rather than a link into the repository.** GitHub serves raw files
as `content-type: text/plain` with `nosniff`, so a `raw.githubusercontent.com`
link shows the HTML source instead of running it. That is deliberate policy,
not a quirk to route around — third-party `htmlpreview` proxies exist, but
these files are 4.3 MB each and the proxy is someone else's uptime.

The five cycle-element pages and their static files are written by one call
(or `mthermo elements`), with each element's notebook activity and, for
nitrogen, notebook 06's species list:

```python
from microbial_thermo.figures.element_pages import write_cycle_figures, write_element_figures
write_cycle_figures()                          # C, N, S, Fe, Mn into figures_out/elements/
write_element_figures("Fe", "figures_out/elements", pH=6.0, page=False)  # static only
```

Each element gets `<name>_latimer`, `<name>_frost`, `<name>_pourbaix` and
`<name>_cycle` (and `<name>_bjerrum` for C, N and S) as SVG and PNG (25 °C, pH 7, Eh–pH over pH 0–14) and `<name>_interactive.html`.
The nitrogen page leaves out hydroxylamine and hydrazine, which have data at
25 °C only; the static nitrogen files keep them. To build a page for any
other element:

```python
from microbial_thermo.figures import plot_interactive_element
plot_interactive_element("Se", save_html="notebooks/selenium_interactive")
```

`webfrontend.md` §7.1 records the naming convention for a full per-element set
and why serving static pages is likely cheaper than rebuilding these controls
inside the Streamlit app.

---

## Running the web app locally

```bash
mamba install -c conda-forge streamlit   # or: pip install -e ".[web]"
streamlit run app.py
```

Opens `http://localhost:8501` in a browser. This is the same `app.py` behind
[microbialthermo.streamlit.app](https://microbialthermo.streamlit.app);
running it locally is useful for testing changes before they reach the
hosted app, or for offline, no-network-exposure use. See `webfrontend.md` §4
for the hosted-deployment story and §5 for the app's architecture.

---

## Library usage

```python
import microbial_thermo as mt

conditions = mt.Conditions(temperature_c=25.0, pH=7.0)

reaction = mt.Reaction.from_couples(
    donor=("H2(g)", "H+"),        # couples are always (reduced, oxidized)
    acceptor=("HS-", "SO4-2"),
    conditions=conditions,
    normalize_to="integer",
)
print(reaction.summary())
```

```
Reaction:  H+ + 4 H2(g) + SO4-- -> HS- + 4 H2O
  donor     H+/H2(g)  (oxidative)  E0' = -0.414 V
  acceptor  SO4--/HS-  (reductive)  E0' = -0.217 V
  n electrons        8
  dE0'               +0.197 V
  dG0'               -152.2 kJ/mol
  dG (conditions)    -152.2 kJ/mol
  dG per electron    -19.0 kJ/mol e-
```

### From a written equation

Type the reaction and let the library work out the rest:

```python
mt.Reaction.from_equation("NO3- + H2 -> NH2OH", conditions=conditions)
# H+ + 3 H2(aq) + NO3- -> NH2OH(aq) + 2 H2O
```

**What the string may contain:** species names only, separated by a spaced `+`.
No electrons — they are inferred. No stoichiometric coefficients — the point is
that it is unbalanced. No H⁺ or H₂O unless you want them; they are supplied. A
bare `+` with no space after it is a charge (`Fe+3`, `VO2+`), which is why the
spacing matters.

It finds which elements change oxidation state, forms the donor and acceptor
couples from that, and balances water, protons and electrons as usual. Species
the writer left implicit are supplied — nobody writes the proton that H₂
oxidises to.

Hydrogen and oxygen are considered last, since they double as the auxiliary
balancing species. In the example above the hydrogens of hydroxylamine are not
an oxidation product of H₂; they are just hydrogens, and preferring nitrogen
keeps that straight.

Disproportionation works too — `"S2O3-2 + H2O -> SO4-2 + HS-"` resolves to
thiosulfate as both donor and acceptor, which is a reaction conservation alone
leaves underdetermined.

`balance_equation` on its own has no couples to lean on, so where the nullspace
has more than one dimension it says so and hands back the basis in readable
form rather than picking for you:

```python
balance_equation("HS- + O2 -> SO4-2 + Sulfur(s) + H2O + H+")
# AmbiguousReactionError: 2 independent balanced solutions ... any combination
# of these balances: (0) 4·HS- , 5·O2(aq) , -2·SO4-- , -2·Sulfur(s) , -2·H2O;
# (1) 1·HS- , 2·O2(aq) , -1·SO4-- , -1·H+
```

Supply the missing information with `fix`, one entry per degree of freedom —
they set both the ratio between solutions and the overall scale. Moles are
positive; the sign comes from which side you wrote the species on:

```python
balance_equation(equation, fix={"HS-": 2, "Sulfur(s)": 1})
# HS- -2, O2(aq) -5/2, SO4-- 1, Sulfur(s) 1, H2O 1
```

Different constraints give different chemistry, which is the point — you are
choosing a reaction, not discovering one. Where the equation does *not* resolve to exactly one
donor and one acceptor it raises rather than guessing; name the couples with
`from_couples` in that case.

### One couple, one line

```python
mt.half_reaction("HS-", "SO4-2").E_standard          # +0.2491 V
mt.half_reaction("HS-", "SO4-2").E_standard_prime    # -0.2168 V at pH 7
```

| property | meaning |
|---|---|
| `.E_standard` | E° — every activity 1, **H⁺ included** (pH 0) |
| `.E_standard_prime` | E°′ — every activity 1, H⁺ at the conditions' pH |
| `.E` | the actual potential at your concentrations |

`E_standard` ignores the `pH` field, since it holds the proton at 1 M too; only
temperature reaches it. Pass conditions, a `key_element` hint, or `n_electrons`
to rescale the displayed equation — the last changes how the half reaction
reads, not the potential, since E is intensive.

Either side may name several species, as couples do generally:
`mt.half_reaction("Propanoate(aq)", ["Acetate", "HCO3-"])`.

### Realistic conditions

Anything not named is held at unit activity, so the standard state is the
default and you only specify what you actually measured.

```python
conditions = mt.Conditions(
    temperature_c=60.0,
    pH=8.2,
    concentrations={"SO4-2": 2.8e-2, "HS-": 1e-6},
    partial_pressures={"H2(g)": 1e-5},
    ionic_strength=0.7,
    activity_model="bdot",     # extended Debye-Huckel; "ideal" or "unit" also
)
```

### Show your work

```python
reaction.show_work()           # renders as Markdown + LaTeX in a notebook
print(reaction.show_work().to_text())
```

Eight numbered steps: identifying the couples and their oxidation-state
changes, balancing each half reaction, cancelling electrons, a table of every
formation energy with its source, the reaction quotient term by term, the
$RT\ln Q$ arithmetic, conversion to potentials, and the independent
cross-check.

Step 8 works the potentials out in full rather than asserting them. For each
half reaction it tabulates the Nernst correction species by species —

$$E = E^\circ - \frac{RT}{nF}\sum_i \nu_i \ln a_i$$

— then shows $E^\circ$ becoming $E^{\circ\prime}$ by the proton term alone,
and $E$ by every term, before taking $\Delta E$ and comparing $-nF\Delta E$
against the formation-energy sum. The tests parse the rendered numbers back out
and check they add up, so the narrative cannot drift from the arithmetic.

### Normalisation

Default is an electron pair. Override with `normalize_to=`:

| value | meaning |
|---|---|
| `"electron_pair"` | 2 electrons (default) |
| `"electron"` | 1 electron |
| `"donor"` / `"acceptor"` | 1 mol of that half reaction |
| `"integer"` | smallest count giving whole-number coefficients |
| any species name | 1 mol of that species |

`"integer"` is usually what you want for a figure: it turns
`H2 + ¼CO2 → ¼CH4 + ½H2O` into `4 H2 + CO2 → CH4 + 2 H2O`.

### Oxidation states

```python
mt.mean_oxidation_state("S", "SO4-2")     # Fraction(6)   -- what figures show
mt.nosc("C6H12O6")                        # Fraction(0)   -- LaRowe & Van Cappellen
mt.atom_oxidation_states("CC(=O)[O-]")    # per-atom, acetate: C at -3 and +3
```

Exact `Fraction`s, so magnetite iron reports `+8/3` rather than `2.6666667`.

Pass `per_atom=True` to `plot_half_reactions` and a species with a SMILES shows
each atom's own state instead of the mean — acetate as `-3, +3` rather than `0`,
since its methyl and carboxyl carbons really are four units apart and the mean
describes neither. Repeats collapse: butyrate reads `-3, -2(x2), +3`.

### Which phase a bare name means

`H2`, `O2`, `N2`, `CO2` and `CH4` are each claimed by a dissolved and a gaseous
entry. The **dissolved** form wins, declared in `species.yaml` rather than
falling out of file ordering, because that is the form a cell sees. It matters:
H₂(aq) and H₂(g) are 91 mV apart at pH 7. `CO` and `COS` follow the same rule.
Solids declare a winner too: `FeS2` is pyrite (not marcasite), `FeS` is
troilite (ask for `mackinawite` by name), and `S8` is solid sulfur, not
`S8(aq)`.

```python
mt.resolve("H2")               # H2(aq)
mt.resolve("H2", phase="g")    # H2(g)
mt.default_registry().ambiguities()          # every contested name
mt.default_registry().undeclared_ambiguities # must stay empty; a test enforces it
```

### pH speciation

Measurements are reported as totals — total sulfide, DIC, total ammonia — while
a reaction is written with one specific form. Give the total and the split is
handled for you:

```python
conditions = mt.Conditions(
    temperature_c=25.0, pH=7.0, activity_model="ideal",
    total_concentrations={"sulfide": 1e-6, "DIC": 2.2e-3},
)
```

At pH 6 only 9% of total sulfide is HS⁻; at pH 8 it is 91%. Naming one form and
treating a measured total as all of it is wrong by roughly a factor of two near
a p*K*a, so the library warns when you do that.

```python
mt.speciation_table("sulfide", 7.0)
#  species  fraction   percent  pKa to next
#  H2S(aq)  0.492942   49.294   6.99
#  HS-      0.507058   50.706
```

p*K*a values are **computed from the backend at the working temperature**, not
tabulated, so sulfide's p*K*a falls from 6.99 at 25 °C to 6.65 at 60 °C and the
distribution shifts with it. At 25 °C the computed values reproduce the
literature: carbonate 6.34 / 10.33, ammonium 9.24, phosphate 2.17 / 7.21 /
12.32, acetate 4.76.

The carbonate step is balanced with water — CO₂(aq) + H₂O ⇌ HCO₃⁻ + H⁺ — which
a proton-only treatment gets wrong by tens of p*K* units.

Twenty-three families ship: sulfide, carbonate, ammonia, methylamine,
dimethylamine, trimethylamine, phosphate, acetate, lactate, formate,
propanoate, butanoate, sulfite, thiosulfate, nitrite, hydroxylamine,
hydrazine, sulfate, arsenate, arsenite, selenate, selenite and chromate.
Sulfite's first step, like carbonate's, is balanced with water:
SO₂(aq) + H₂O ⇌ HSO₃⁻ + H⁺.

**Selenite disagrees with the textbook.** These data put HSeO₃⁻/SeO₃²⁻ at
p*K*a 7.29; the CRC Handbook (84th ed.) tabulates 8.32, though some
compilations quote 7.3. At pH 7.5 that is 62 % SeO₃²⁻ against 13 %. The
selenium Eh–pH boundary sits at 7.29 too, since it uses the same energies.
It is recorded, not corrected, and `tests/test_speciation.py` pins it.
Selenate (1.91 here, 1.7 in the CRC table) and chromate (6.52 against 6.49)
agree within the test tolerances. H₂SeO₃ and dichromate are not in the
database.

### Where the numbers come from

Five sources, consulted in this order. **A later source can only ever add a
species; it never changes a number an earlier one already produced.**

| order | source | route | what it carries |
|---|---|---|---|
| 1 | `speq23.dat` | HKF, direct | 1597 aqueous species, gases, common minerals |
| 2 | `thermo.com.dat` | GWB log K + HKF basis | 2937 entries, chiefly minerals |
| 3 | `supcrtbl.dat` | Holland & Powell (HP11) | 266 species nothing else has |
| 4 | OBIGT (`data/external/`) | HKF, imported | 541 organic aqueous species, plus NO and N₂O, with per-species citations |
| 5 | supplemental table | hand-entered | 6 species no database carries |

`speq23.dat` replaced pyGCC's default `speq21.dat` and the upgrade was free:
a strict superset, +3 species, and **not one formation energy of the 85
species this library exposes moved by as much as 1e-9 kJ/mol**. That is
asserted, not assumed. Pinning the file by name also lets the provenance
record say which one was read.

**`supcrtbl.dat` is a supplement, never a base.** SUPCRTBL (Zimmer *et al.*
2016) revised SUPCRT92's mineral end-members against Holland & Powell (2011),
so it is not a newer edition of the same numbers — it disagrees with
`speq23`/GWB by real amounts (hematite 1.7, goethite 2.4, magnetite 3.4
kJ/mol). Consulting it last means those disagreements cannot silently move a
published figure. It also holds only 444 species and lacks 1458 that
`speq23` has, so it could not be a base even if we wanted it.

It needs a different equation of state, and this is the trap worth knowing: a
SUPCRT92 mineral record carries Maier–Kelley coefficients in **calories**, a
SUPCRTBL one carries Holland & Powell parameters in **kJ** — pyrite is
`-38293.0` against `-160.16`. pyGCC evaluates both but has to be told which,
and it converts internally, returning calories either way. Converting again
lands you 4.184× out on a number that still looks perfectly plausible.

What it buys: **scorodite** (FeAsO₄·2H₂O, −1287 kJ/mol), the phase that
controls arsenic solubility in oxidised sediments, along with arsenopyrite
variants, barium arsenates and 260-odd other minerals.

### Imported external data

`data/external/` holds data taken wholesale from a published database, with
the source recorded once in `sources.yaml` rather than per species. That is
the difference from the hand-entered supplemental table: these arrive with a
citation already attached, so they are verified on arrival rather than
pending.

Currently one database, in two files: **OBIGT**, the database inside CHNOSZ. It is
SUPCRT-lineage, so the standard state already matches — and that is checkable
rather than asserted: **acetate's HKF parameters are identical in OBIGT and
`speq23` to the last digit**, which is what licensed the import. 536 organic
aqueous species arrive with full HKF parameters, so they carry real
temperature dependence rather than a single 25 °C value.

What it adds, measured: **432 genuinely new** species, 104 already present
under a different spelling. Of the TCA cycle, succinate, fumarate and malate
were already in `speq23` — the real additions are **citrate, isocitrate,
oxaloacetate**, plus glutamate, aspartate, cysteine and the phosphoglycerates.

**The ordering is the safety property, and it earned its keep here.** Of 103
species both sources carry with the same formula, 78 agree to better than
0.01 kJ/mol — but 25 do not, and the amino acids are the worst of it:
**methionine differs by 181 kJ/mol**, tyrosine by 19, asparagine by 13.
Because the import is consulted last, `speq23` wins every one of those and
nothing moved. Had OBIGT been preferred, methionine would have shifted by
181 kJ/mol without a word. That disagreement is asserted in
`tests/test_external.py` so it cannot quietly go away.

OBIGT tabulates 80 organic rows in joules rather than calories. CHNOSZ
applies the energy unit to the HKF coefficients as well as to *G*, *H* and
*S* (every one of a1–a4, c1, c2 and ω, but not the charge), and a mis-scaled
coefficient is wrong only away from 25 °C, where a 25 °C check would not
catch it. **Five of them are imported**, from a separate file whose manifest
entry says `energy_units: J`: methylammonium, dimethylamine, dimethylammonium,
trimethylamine and trimethylammonium, from Robinson *et al.* (2024,
*Geochim. Cosmochim. Acta* 372:62). Neutral methylamine is speq23's. The
conversion is tested where it can fail: the converted coefficients reproduce
the heat capacity the source tabulates separately, Cp = −*T* ∂²*G*/∂*T*²,
which depends on all of them. The other 75 are still skipped; the prize
there is N-acetylglucosamine, N-acetylmuramic acid and diaminopimelic acid,
i.e. peptidoglycan.

A second, much smaller file takes **two rows** from OBIGT's *inorganic* table:
dissolved **NO and N₂O**, the denitrification intermediates, from Schulte,
Shock & Wood (2001). Only those two, not the whole table, because the rest
would need the same species-by-species audit against `speq23` the organic
table had. Both were cross-checked on the way in: NO(aq) against NO(g) from
the GWB file gives a solvation energy of 15.50 kJ/mol, which is the tabulated
solubility of nitric oxide (asserted in `tests/test_external.py`). The same
table also carries arsine (AsH₃), otherwise in none of our databases, if the
arsenic notebook ever wants it.

### Species pyGCC does not have

Hydroxylamine, glucose and pyruvate are in none of pyGCC's databases, so they
come from a small hand-entered table instead. The biomass placeholder
`<CH2O>` lives there too, though it is a different kind of thing again — see
below. So do two **derived** species, hydroxylammonium (`NH3OH+`) and neutral
hydrazine (`N2H4(aq)`): each is its partner's formation energy plus
2.303 *RT* p*K*a (5.96 and 7.99), added so that a pH slider shows the form
that actually dominates at each end of the scale. Hydrazinium (`N2H5+`) itself
needs no such help; it is in `speq23.dat` (Shock *et al.* 1997) and is
verified.

**These values are of a different kind from everything else here.** They are
literature figures typed in by hand, not computed from an equation of state and
not cross-checked against a second source the way the mineral data was. Each
carries a `verified` flag, an unverified one **warns every time it is used**, and
any figure resting on one is footnoted in red — the redox tower, the half-reaction
figure, the Frost diagram and the interactive element panels all do this.
**Two of the six are now traced.** Glucose and pyruvate come from the OBIGT
database of CHNOSZ, and through it from Amend & Plyasunov (2001) and Canovas &
Shock (2016) respectively. OBIGT is SUPCRT-lineage, so the standard state
matches the rest of this library. Tracing them also gained each an enthalpy,
which is what makes a van 't Hoff correction possible away from 25 °C. Glucose
moved 4.7 kJ/mol in the process (−917.2 → −912.5), which is a useful reminder
of what an untraced "commonly cited" number is worth.

Hydroxylamine is still unverified, and its provenance now records where it was
looked for and not found, so nobody repeats the search. `NH3OH+` inherits its
doubt, plus about 0.1 kJ/mol from the p*K*a; `N2H4(aq)` rests on a verified
parent and carries only the p*K*a's spread (7.93–8.1, about ±0.6 kJ/mol).
`Biomass(aq)` is unverified permanently and by design.

**DMSO** (`DMSO(aq)`, aliases `DMSO`, `dimethyl sulfoxide`) is in no pyGCC
database and not in OBIGT. It is derived from the DMSO/DMS potential of
+0.160 V at pH 7 (Wood 1981) on this library's DMS (OBIGT, Schulte 2010), so
that couple reproduces +0.160 V by construction, and it is unverified. It is
also the one supplemental entry with an **anchor**: away from 25 °C it moves
with DMS + H₂O, holding the DMSO/DMS standard potential at its 25 °C value,
and warns, instead of being refused as hydroxylamine is. An unknown reaction
entropy of ±100 J/(mol K) would move it by about ±1.5 kJ/mol at 10 °C.

**Dissolved sulfur, COS and marcasite** are in no pyGCC database and not in
OBIGT either; all are unverified, and each follows a partner species away
from 25 °C through a *measured* enthalpy (`anchor_dH_kJ_mol`), so the
partner reaction obeys van 't Hoff instead of being held fixed:

| Species | 25 °C value, kJ/mol | From | Anchored to |
|---|---|---|---|
| `S8(aq)` | +42.93 | Kamyshny (2009) solubility, ΔH +47.4 (abstract only) | 8 S(s) |
| `COS(g)` | −165.601 | NIST-JANAF C-094 | COS(aq), ΔH +29.10 |
| `COS(aq)` | −155.903 | COS(g) and Henry's law, 0.020 mol L⁻¹ bar⁻¹, 3500 K (Burkholder et al. 2019) | CO₂(aq) + H₂S(aq) − H₂O |
| `Marcasite` | −156.317 | pyrite + 3.901 (NIST-JANAF Fe-027 − Fe-028) | pyrite, ΔH +4.184 |

S₈(aq) gives a saturation of 30 nM at 25 °C and 10.9 nM at 10 °C. The
species table (`mt.species_table()`) shows all of this per species.

**Mackinawite, FeS(am) and greigite** come from the Thermoddem database
bundled with pyGCC (Blanc et al. 2012), read as log K with Thermoddem's
analytic temperature function (`backends/thermoddem.py`) and converted with
this library's basis species, the same route as the GWB minerals. Pyrite
rebuilt that way lands 0.75 kJ/mol from pyGCC's own pyrite. The bare name
`FeS` still means troilite; ask for `mackinawite` or `FeS(am)` by name.

**`Biomass(aq)` is not a compound at all.** `<CH2O>` is a stand-in for cell
carbon at oxidation state zero, and its value is this library's own glucose
divided by six, so the two are at least mutually consistent. It gets two
things wrong on purpose: real biomass is nearer CH₁.₈O₀.₅N₀.₂ — slightly more
reduced, so a little costlier to make — and it contains nitrogen this term
ignores entirely, so the cost of assimilating N is missing. Treat any
autotrophy yield built on it as a statement about sign and scale. The example
script below takes a `--biomass-dgf` override precisely so you can check
whether a conclusion survives the choice.

They are single-temperature values, honoured at 25 °C and refused elsewhere
unless an enthalpy is available, in which case a van 't Hoff correction is
applied and a warning issued — the same stance taken for the isothermal
manganese oxides.

### Iron and manganese

Aqueous ions come from the HKF database; solid phases are derived from log K
values in pyGCC's GWB database, because no direct-access database it ships
contains the manganese oxides.

```python
mt.Reaction.from_couples(donor=("Fe+2", "goethite"), acceptor=("H2O", "O2(aq)"))
mt.Reaction.from_couples(donor=("acetate", "CO2(aq)"), acceptor=("Mn+2", "pyrolusite"))
```

Available: `Fe+2`, `Fe+3`, `Mn+2`, `Mn+3`, `MnO4-`, permanganate/manganate;
goethite, hematite, magnetite, siderite, pyrite, ferrihydrite; pyrolusite,
manganite, hausmannite, bixbyite, birnessite, rhodochrosite.

Goethite, hematite and magnetite exist in two independent databases, giving two
routes to the same number. They agree with each other and with published values
to within 1–3 kJ/mol, which is what licenses trusting the manganese oxides,
where only one route exists.

### Vanadium

Aqueous ions from the HKF database, oxides and the sulfate ion pair through the
log K route — no hand-entered values. `V+2`, `V+3`, `VO+2` (vanadyl),
`VO2+` (dioxovanadium), `VO4-3` (vanadate), `V2O4`, `V3O5`, `VOSO4(aq)`.

Two naming traps:

- **`VO2` is the solid**, vanadium(IV) oxide, stored as `V2O4` — the doubled
  formula of the same compound. **`VO2+` is not that**: it is the aqueous
  dioxovanadium(V) cation, one oxidation state higher. One character apart,
  V(IV) against V(V).
- **`VOSO4(aq)` is an ion pair**, not a redox form, and it is tabulated at 25 °C
  only. Pairing it against `VO2+` fails conservation because it carries sulfur;
  use `VO+2` for redox work. Likewise `V2O4` against `VO+2` is a dissolution,
  not a couple — both are V(IV) — and the library says so rather than inventing
  a potential.

The two reduction couples come out at +0.173 V (V(V)/V(IV)) and −0.486 V
(V(IV)/V(III)) at pH 7, so the simplest vanadate reduction is just

```python
mt.Reaction.from_equation("H2 + VO2+ -> VO+2")
# 2 H+ + H2(aq) + 2 VO2+ -> 2 VO++ + 2 H2O
```

To keep VOSO₄ explicitly, `from_equation` cannot infer it — vanadium's state is
unreadable in that formula — so name the couple yourself, carrying sulfate along
on the same side so sulfur conserves:

```python
from microbial_thermo.reaction import Couple, Reaction

Reaction.from_couples(
    donor=Couple.make("H2(g)", "H+"),
    acceptor=Couple.make(["VOSO4(aq)"], ["VO2+", "SO4-2"], key_element="V"),
    conditions=conditions, normalize_to="integer",
)
# 2 H+ + H2(g) + 2 VO2+ + 2 SO4-- -> 2 VOSO4(aq) + 2 H2O,  ΔG°′ = -141.6 kJ/mol
```

VOSO₄ then goes unannotated on the half-reaction diagram, since its oxidation
state cannot be assigned, but everything else is labelled normally.

### Arsenic

`As(III)` and `As(V)`, both from pyGCC — the arsenate ladder as direct HKF
data, As(III) by the log K route. No hand-entered values.

```python
mt.Reaction.from_couples(donor=("H2(g)", "H+"), acceptor=("As(III)", "As(V)"))
mt.Reaction.from_couples(donor=("As(III)", "As(V)"), acceptor=("H2O", "O2(aq)"))
```

Available: `As(OH)3(aq)`, `H2AsO3-`, `HAsO2(aq)`, `AsO2-` for As(III);
`H3AsO4(aq)`, `H2AsO4-`, `HAsO4--`, `AsO4---` for As(V). A bare `As(III)` means
`As(OH)3(aq)` and `As(V)` means `HAsO4--`.

Arsenic is worth having because **the couple is run in both directions**.
As(V)/As(III) sits at **+0.013 V** at pH 7 — almost exactly in the middle of
the tower, above the sulfur and carbon donors and below the nitrogen and oxygen
acceptors. So arsenate pays as a respiratory acceptor against hydrogen
(−82 kJ/mol per electron pair) *and* arsenite pays as a lithotrophic donor
against oxygen (−163 kJ/mol), and both organisms exist. Five metabolisms are
catalogued, three reducing and two oxidising.

Two things to know before quoting a number:

- **As(III) has two representations** in SUPCRT-lineage data, differing by one
  water: `As(OH)3` / `H2AsO3-` and `HAsO2` / `AsO2-`. Both are registered and
  they agree to 0.21 kJ/mol over 0–100 °C. That agreement is worth something,
  because the two arrive by *different routes* — `As(OH)3(aq)` through the GWB
  log K path, `HAsO2(aq)` as direct HKF. `HAsO2(aq)` is the one species where
  the two databases disagree at all (0.26 kJ/mol), which is why the bare name
  resolves to `As(OH)3(aq)`.
- **E°′ depends on which arsenate you write.** The three arsenate forms differ
  in proton count, so at pH 7 the couple reads +0.160 V against `H3AsO4`,
  +0.020 V against `H2AsO4-`, and +0.013 V against `HAsO4--`. Published E°′
  values for As(V)/As(III) disagree largely for this reason. The standard-state
  form is the unambiguous anchor: H₃AsO₄ + 2 H⁺ + 2 e⁻ → H₃AsO₃ + H₂O comes out
  at **+0.574 V** against a published +0.560 V, agreeing to 14 mV.

Arsenate's second p*K*a is **6.76**, right on physiological pH, so at pH 7 it is
a 36:64 mixture of `H2AsO4-` and `HAsO4--` and neither form alone is "arsenate".
Use the family for anything quantitative:

```python
mt.Conditions(pH=7.0, total_concentrations={"arsenate": 1e-6})
```

Arsenite, by contrast, is 99.4% the neutral `As(OH)3` at pH 7 — its p*K*a is
9.2 — which is the reason As(III) is the mobile, membrane-permeant and more
toxic state. It only ionises in genuinely alkaline water, which is where the
Mono Lake organisms live.

### Phototrophy: paying for an uphill reaction with light

A phototroph's defining trick is running a reaction that does not pay.
Photoferrotrophy, photoarsenotrophy and nitrite-driven photoautotrophy all fix
CO₂ with a donor far too weak to do it in the dark.

```python
from microbial_thermo.photons import photon_energy, photons_required
from microbial_thermo.figures import plot_light_budget
from microbial_thermo.reaction import Couple, Reaction

fixation = Reaction.from_couples(
    donor=Couple.make("As(III)", "As(V)"),
    acceptor=Couple.make("Biomass", "CO2"),   # (reduced, oxidized), as always
    conditions=conditions,
)
fixation.delta_G_standard_prime          # +80.3 kJ/mol — uphill
photon_energy("P870")                    # 137.5 kJ/mol per mole of photons
photons_required(fixation.delta_G_standard_prime)   # 0.73
plot_light_budget(fixation)
```

The reaction direction comes from which couple is the **acceptor**, not from
the order within a couple. `acceptor=Couple.make("Biomass", "CO2")` reduces
CO₂, so the reaction is written in the CO₂-fixation direction. Writing the
couple backwards still gives the right energy — it only swaps the
`reduced`/`oxidized` labels and the oxidation-state annotations.

At 870 nm (bacteriochlorophyll *a*, the pigment of purple bacteria), the three
donors rank:

| donor | ΔG°′ (kJ/mol per 2 e⁻) | photons needed |
|---|---|---|
| Fe(II) → ferrihydrite | +51.2 | 0.52 |
| As(III) → As(V) | +80.3 | 0.73 |
| NO₂⁻ → NO₃⁻ | +156.4 | 1.28 |

So one photon per electron pair covers iron and arsenite but **not** nitrite.
Two things worth knowing before quoting any of that:

- **`photon_energy` is an upper bound.** It returns $N_A hc/\lambda$; radiation
  carries entropy and a reaction centre captures only part of the excitation.
  Pass `efficiency=` to ask a less generous question.
- **`photons_required` is a floor, not a quantum requirement.** Real anoxygenic
  phototrophs run cyclic electron flow and reverse electron transport and spend
  several photons per electron. This answers only "how many photons' worth of
  energy is the reaction short by".

Photoferrotrophy against ferrihydrite is the interesting one: it crosses zero
near **pH 9 in the dark**, so above that the light is buying rate rather than
thermodynamics.

The `notebooks/photoAs`, `photoFe` and `photoNO2` notebooks work each donor
through the same steps.

### An arbitrary answer, when you want one

`balance_equation` refuses an underdetermined equation by default, because
conservation genuinely does not pick an answer. `choose="minimal"` overrides
that: it solves an integer program for the smallest whole-number coefficients
and **warns that it chose**.

```python
balance_equation("HS- + O2 -> SO4-2 + Sulfur(s) + H2O + H+", choose="minimal")
# UserWarning: ...has 2 independent balanced solutions and choose='minimal'
#              picked one of them by minimising the coefficients. That is an
#              arithmetic preference, not a chemical one...
# 5 HS- + 7 O2 -> 3 SO4-2 + 2 S + 2 H2O + H+
```

Use it to explore, never for a number you intend to quote — `fix=` is how you
say which reaction you actually mean, and it gives a different, equally valid
answer.

This is the same integer program `chempy.balance_stoichiometry(...,
underdetermined=None)` solves, through the same free CBC solver, and the two
agree on this equation. It is solved here rather than delegated because
chempy parses its own formula strings and this library's backend names are not
formulas — `Acetate`, `Methane(aq)`, `SO4--` — so the round trip would fail or
silently re-parse a species into something else.

**Solver note.** CBC is COIN-OR, open source. `pulp` from PyPI vendors a
binary; conda-forge's does not but installs `cbc` on PATH, which is why
chempy's own underdetermined mode fails on a conda install with the misleading
message *"check permissions on cbc"*. This library asks for whichever is
available, so it works either way.

### Reference state and ionic strength

```python
mt.Conditions.biochemical()                    # pH 7, 25 °C, I = 0.25 M, b-dot
mt.Conditions.biochemical(ionic_strength=0.7)  # seawater
reaction.activity_correction()                 # what the coefficients are worth
```

`Conditions.biochemical()` is the biochemical reference state: pH 7, 25 °C and
**I = 0.25 M**, the ionic strength the transformed biochemical tables are
quoted at and close to physiological.

**It will not reconcile a number here with an Alberty-convention table**, and
it is worth being precise about why. An ionic strength scales activity
*coefficients*. ΔG°′ is defined at unit activity, so there is nothing for a
coefficient to multiply and the shift is not small but exactly **zero** —
measured, not argued. What remains is the *convention* difference, and no
choice of ionic strength touches it.

Where ionic strength does bite is a reaction with stated concentrations.
`activity_correction()` reports exactly how much:

| ionic strength | ΔG (kJ/mol) | activity correction |
|---|---|---|
| 0 (ideal) | −10.97 | 0 |
| 0.10 | −10.49 | +0.48 |
| 0.25 | −10.32 | +0.65 |
| 0.70 (seawater) | −10.12 | +0.85 |

Under a kJ/mol from fresh water to seawater for this reaction — a real
correction, but not the reason two sources disagree by ten.

### Provenance

```python
record = reaction.provenance()
record.to_text()      # human-readable block to paste under a figure
record.to_dict()      # JSON-ready
record.to_bibtex()    # a citable @misc entry
record.unverified     # species resting on hand-entered values
```

Records the four things a computed number rests on: software versions, the
database files **with their hashes**, a per-species source line, and the
standard-state conventions applied. The hash matters more than it looks —
pyGCC ships several SUPCRT and GWB files, they are revised between releases,
and nothing in a computed value otherwise records which one was read.

```
Species
  As(OH)3(aq) <- thermo.com.dat (log K route)
  Biomass(aq) <- hand-entered supplemental table (A PLACEHOLDER…)  [UNVERIFIED]
  CO2(aq)     <- pyGCC speq21.dat (pyGCC default)
  H2O         <- IAPWS-95 via pygcc.iapws95
```

### Minerals and trace metals

Phases a sediment actually contains, so a reaction can be written against the
solid that is really there. Sources vary by phase — `reaction.provenance()`
says which for any result.

| group | available |
|---|---|
| iron | goethite, hematite, magnetite, siderite, pyrite, ferrihydrite, **pyrrhotite**, **troilite**, **vivianite**, **jarosite** |
| manganese | pyrolusite, manganite, hausmannite, bixbyite, birnessite, rhodochrosite |
| carbonates | **calcite**, **aragonite**, **dolomite**, **magnesite** |
| sulfates | **gypsum**, **anhydrite**, **barite** |
| arsenic | **scorodite**, **orpiment**, **claudetite** |
| metal sulfides | **sphalerite**, **galena**, **chalcopyrite**, **covellite**, **millerite**, **cinnabar** |
| phosphate | **hydroxyapatite** |
| uranium | **uraninite** |

Plus the aqueous ions they need — Zn²⁺, Cu²⁺/Cu⁺, Ni²⁺, Co²⁺/Co³⁺, Cd²⁺,
Pb²⁺, Hg²⁺, Ag⁺, Ca²⁺, Mg²⁺, Ba²⁺, K⁺, Na⁺, Cl⁻ — and the redox-active
metalloids: **selenate/selenite/Se(0)**, **chromate/Cr(III)**, molybdate,
tungstate, **uranyl/uraninite**. Elemental As, Se, Fe, Mn, Cu, Zn and Ni are
registered too, as the origin a Frost or Latimer diagram needs.

**A mineral needs its counter-ion.** Writing sphalerite against sulfate leaves
the zinc nowhere to go, and this library will not invent it:

```python
Couple.make("Sphalerite", "SO4-2", key_element="S")        # refused
Couple.make("Sphalerite", ["SO4-2", "Zn++"], key_element="S")   # works
```

Three caveats worth meeting here rather than in the audit:

- **Hydroxyapatite disagrees by 51 kJ/mol** between the two databases — the
  largest gap in the library. It is a solid-solution mineral and they have
  made different choices. Fine for a qualitative argument; check both routes
  before quoting a phosphate saturation state.
- **Chromium ions** disagree by 15 (Cr²⁺) and 8 (Cr³⁺) kJ/mol.
- **Arsenopyrite is deliberately absent.** Three routes give −50, −110 and
  −126 kJ/mol, and the first rests on a single log K point. Exposing any would
  be picking one at random.

Elemental forms come out within 0.004 kJ/mol of zero, as they must — a free
check on the log K route — **except manganese**, which evaluates to
−2.5 kJ/mol. A manganese Frost diagram inherits that offset.

### The curated metabolism library

Sixty named metabolisms, so you need not remember which couples to pair.
Nothing thermodynamic is stored — energies are computed at whatever conditions
you ask for.

```python
from microbial_thermo.library import default_library, energy_table, reaction

reaction("anammox", conditions)
energy_table(conditions)          # every metabolism, per 2 e- (and per e-, per turnover)
default_library().groups()        # methanogenesis, sulfate reduction, nitrification, ...
```

At pH 7 and 25 °C the table reproduces canonical redox zonation unprompted:
oxygen (−109 kJ/mol e⁻) > denitrification (−96) > Mn(IV) (−65) > Fe(III) (−13)
> sulfate (−5) > methanogenesis (−1.4). Acetoclastic methanogenesis and AOM land
at the famously marginal −1.4 and −3.7 kJ/mol e⁻. The zonation order is asserted
in the test suite: if it broke, the thermodynamics would be wrong.

Acetoclastic methanogenesis is counted per electron of acetate oxidised to
CO₂ (8 per CH₄), like every other acetate consumer, which is what lets them be
ranked against each other. The cell itself moves 2. Counted that way, it would
outrank acetate-driven sulfate reduction, which pays 3.6 times as much per
acetate. Ladders mark its bar with a † and say so in a footnote, through the
entry's `ladder_note` field. The methyl disproportionations, which have no
competitor for their donor, count the 2 e⁻ per CH₄ their methyls move (#30).

#### Energy floors: one ion per turnover

Exergonic is not enough to live on. A cell conserves energy by pumping ions,
and one H⁺ or Na⁺ costs about −20 kJ/mol (Schink 1997). It cannot pump a
fraction of one, so an organism needs at least one ion per turnover of **its
own substrate**. Every curated entry names that species in a `turnover:`
field, and the library puts the floor on the reaction's own axis:

$$\Delta G_\text{floor} = -20\ \text{kJ/mol} \times \nu_\text{turnover}$$

```python
from microbial_thermo.library import ion_floor, metabolism, turnovers

built = reaction("hydrogenotrophic_methanogenesis", conditions)   # per 2 e-
turnovers(built, "methane")                       # 0.25: a quarter of a CH4
ion_floor(built, "methane")                       # -5.0 kJ/mol per 2 e-
metabolism("syntrophic_ethanol_oxidation").turnover   # 'Ethanol(aq)': -10 per 2 e-
energy_table(conditions)[["name", "turnover", "ions per turnover"]]
```

`energy_table` adds `turnover`, `dG per turnover (kJ/mol)`, `ions per
turnover` (1.0 is exactly the floor), and `floor per 2 e- (kJ/mol)` beside
`dG per 2 e- (kJ/mol)`; the per-electron columns are kept too. How the
turnover species was chosen is written at the top of `reactions.yaml`: the
donor by default; the acceptor where the donor is H₂ (one sulfate, one
nitrate); one CH₄ for every methanogen and one acetate for an acetogen.
A single band at −20 per electron pair, which this library drew until
December 2026, matches no organism: per 2 e⁻ a methanogen's floor is −5 and
an ethanol oxidiser's −10.

The **disproportionation** group is the odd one: donor and acceptor are the
same element, no external partner. Sulfur does it at three oxidation states,
and elemental sulfur is the case worth knowing — *endergonic* at standard
state (+6.7 kJ/mol e⁻), which is exactly what the Frost diagram says when it
puts S⁰ on the convex hull, and exergonic only once the sulfide is drawn down.
Notebook 07 shows the two routes agreeing.

### Multi-product couples and syntrophy

Either side of a couple may name several species, which is what lets
*incomplete* oxidations be expressed:

```python
mt.Reaction.from_couples(
    donor=("Propanoate(aq)", ["Acetate", "HCO3-"]),   # two products
    acceptor=("H2(g)", "H+"),
    conditions=conditions,
    normalize_to="integer",
)
# Propanoate(aq) + 3 H2O -> Acetate + HCO3- + H+ + 3 H2(g)
```

Give explicit proportions where they are not one-to-one: `[("Acetate", 2)]` for
butyrate. Proportions *within* a side are yours to state, because conservation
cannot supply them — propionate could in principle go to 1.5 acetate, or to
3 bicarbonate, and which happens is biochemistry. Conservation then fixes the
scale *between* the sides, and any element that fails to balance is caught.

This is what makes syntrophy expressible. Both reactions come out **endergonic
at standard state** — +78 kJ/mol for propionate against a published +76, +50 for
butyrate against +48 — which is exactly why they need a partner to draw the
hydrogen down. The test suite asserts that a syntrophic window exists: a range
of $p_{H_2}$ where propionate oxidation and hydrogenotrophic methanogenesis are
*both* exergonic, with neither working outside it.

### Figures

```python
from microbial_thermo.figures import (
    plot_half_reactions, plot_redox_tower, plot_energy_explorer,
)

plot_half_reactions(reaction, save="figures/sulfate")     # SVG + PNG
plot_half_reactions(reaction, at_conditions=True)         # E and ΔG at the reaction's own conditions
plot_redox_tower(reaction, save="figures/tower")          # SVG + PNG
plot_affinity_ladder(conditions, save="figures/ladder")   # SVG + PNG, per 2 e-
plot_affinity_ladder(conditions, n_electrons=1)           # the same ladder per electron
fig = plot_energy_explorer(reaction, save_html="figures/explorer")
fig = plot_energy_explorer(methanogenesis, turnover="methane", organism="methanogen")  # + its floor
```

The **affinity ladder** is the counterpart to the tower: where the tower shows
what is possible from standard potentials, the ladder shows what actually pays
under one measured water chemistry. Each bar carries a tick at that
metabolism's own floor, one ion per turnover put on the per-2 e⁻ axis
(−5 kJ/mol for a methanogen, −40 for an iron oxidiser); a bar that stops
short of its tick does not pay for one ion. `n_electrons=1` draws it per
electron, the clearer reading for one-electron (cytochrome) chemistry and
near-equilibrium metabolisms; the order of the bars is the same. Its x axis
is kJ/mol, so ATP equivalents are a genuine second axis there.

**Which basis, where.** Every figure and table in the notebooks reports
ΔG per electron pair unless it says otherwise. Where the organism's own
substrate is the point (per CH₄, per nitrate, per S⁰) that column sits
beside it, and near-equilibrium metabolisms, iron (cytochrome) chemistry
and phototrophy also give the per-electron value. The energy floor is
always one ion per turnover, converted to whichever basis the axis uses.

The half-reaction figure reports **standard values** (E°′ over E°, and
ΔE°′ and ΔG°′ in the title) unless told otherwise, even for a reaction built
with concentrations. Pass `at_conditions=True` to report the reaction at the
conditions it was built with: E over E°′ in the right-hand column, and ΔE and
ΔG in the title, marked "stated activities". Notebook 14 draws each of its
presentation slides both ways.

Both static figures normalise to **an electron pair** by default, whatever
electron count the reaction was built with; pass `n_electrons=None` to draw it
as given, or another integer to rescale.

Pinning n is also what makes the tower's energy scale bar exact. Since
$\Delta G = -nF\Delta E$, a *difference* in potential converts to free energy
by the constant $nF$, so at an electron pair the bar marks 0.104 V as the
−20 kJ/mol energy quantum and 0.259 V as one ATP. You can read a reaction's
yield straight off the tower by comparing its donor–acceptor gap to the bar. An
absolute kJ/mol *axis* would be wrong — it would imply each couple has an
absolute free energy, when only differences carry energy.

The bar carries **both conventions**, because they answer different questions
and only one of them depends on n:

| | at n = 2 | at n = 6 |
|---|---|---|
| per reaction — 1 ATP | 0.259 V | 0.086 V |
| per electron — 1 ATP per e⁻ | 0.518 V | 0.518 V |

The potential axis is intensive: every rung stays exactly where it is under
renormalisation. The reference quantities (one ATP, the energy quantum) are
per-reaction, so *their* position does move with n. Giving both readings makes
that visible instead of leaving it to a caption — and the gap between the two
sets is n itself.

The explorer writes a self-contained HTML file: dropdown, hover, and the SVG
download button all work with no Python process behind it, so you can hand the
file to students directly.

#### The syntrophy window

Two partners on one axis, with the overlap shaded where each is exergonic.

```python
from microbial_thermo.figures import plot_syntrophy_window
from microbial_thermo.library import reaction

producer = reaction("syntrophic_propionate_oxidation", sediment)
consumer = reaction("hydrogenotrophic_methanogenesis", sediment)

figure, window = plot_syntrophy_window(producer, consumer)
print(window.low, window.high, window.decades)   # 2.3e-06 2.1e-04 1.95
print(window.best_shared)                        # (2.2e-05, -5.5) bar, kJ/mol
```

The same window as a standalone Plotly page, with hover — pass the window
back in and nothing is recomputed:

```python
from microbial_thermo.figures import plot_syntrophy_interactive

figure, _ = plot_syntrophy_interactive(producer, consumer, window=window,
                                       save_html="figures_out/syntrophy")
```

The window edges are interpolated in log pressure off whichever curve is the
binding constraint at that edge, so the reported width is a property of the
chemistry rather than of how finely the axis was sampled — a 13-point and a
25-point grid agree to six decimal places.

`best_shared` gives the pressure at which the *worse-off* partner does best,
and what it gets there, per electron pair. For propionate against
hydrogenotrophic methanogenesis at pH 7 that is −5.5 kJ/mol on the default
grid. Whether that pays depends on each partner's turnover, so count ions:

```python
from microbial_thermo.figures.floors import floor_for_metabolism

floors = [floor_for_metabolism("syntrophic_propionate_oxidation", producer),
          floor_for_metabolism("hydrogenotrophic_methanogenesis", consumer)]
figure, window = plot_syntrophy_window(producer, consumer, floors=floors)

moved = (1 / 3, 1 / 4)            # propionate and CH4 per 2 e-; see library.turnovers
window.even_ions(*moved)          # (1.6e-05, 0.95): both get 0.95 ions per turnover
window.ion_thresholds(*moved)     # (1.76e-05, 1.42e-05): methanogen above, oxidiser below
```

No hydrogen pressure pays both partners one ion per turnover: the methanogen
needs more than 1.76 × 10⁻⁵ bar, the propionate oxidiser less than
1.42 × 10⁻⁵. That is the figure's point. `show_quantum_band=True` restores
the old band from 0 to −20, off by default because it is no organism's floor.

Both partners must be normalised to the same electron count; sharing a y axis
between a per-6-electron and a per-8-electron free energy would look fine and
mean nothing, so the function refuses it.

#### The interactive tower

The static tower draws one set of conditions, which invites the reading that
the tower is a fixed table. It is not — couples move at different rates and
change places.

```python
from microbial_thermo.tower import tower_grid
from microbial_thermo.figures import interactive_tower, plot_interactive_tower

grid = tower_grid()                          # a few seconds per temperature
interactive_tower(grid)                      # ipywidgets, live in a notebook
plot_interactive_tower(grid, save_html="tower")   # standalone HTML, no kernel
```

Three sliders — pH, temperature, and the oxidised:reduced activity ratio — over
a precomputed grid. Nothing calls the backend while a slider moves. The grid
samples pH finely and temperature coarsely, because that asymmetry is real:
formation energies are cached per temperature, so a new pH costs about 10 ms
and a new temperature about 2.5 s. The activity ratio is not stored at all; it
is a closed-form Nernst shift, $(RT/nF)\ln(\text{ratio})$, applied on lookup, so
it stays continuous rather than quantised to grid steps.

The crossing worth showing students: at pH 7 and 25 °C oxygen sits above iron,
and raising the ferric:ferrous ratio past about $10^{1.5}$ puts iron on top,
because a one-electron couple moves twice as fast per decade as a two-electron
one.

Plotly's native sliders cannot express three *independent* dimensions — a
slider's steps have no access to the other sliders' positions — so the exported
page builds its own sliders and redoes the Nernst shift in JavaScript. Both
implementations agree to five decimal places, which is itself a cross-check.

#### Slider widgets of your own

Redraw into an `ipywidgets.Output` with `show_in_output`, not with
`with output: plt.show()` and not with `widgets.interact`. Those two route the
figure through the front end. Under `nbconvert --execute` or the notebook
tests, that round trip occasionally hangs the next cell for good (`NOTES.md`
has the traces). `show_in_output` formats the figure in the kernel and hands
the widget the result, so nothing comes back. Notebooks 06 and 07 use it:

```python
import ipywidgets as widgets
import matplotlib.pyplot as plt
from microbial_thermo.figures import show_in_output

slider = widgets.FloatSlider(value=7.0, min=0.0, max=14.0, description="pH")
output = widgets.Output()

def redraw(*_):
    figure = draw(slider.value)        # any function that returns a Figure
    show_in_output(output, figure)     # replaces what the widget showed
    plt.close(figure)

slider.observe(redraw, names="value")
redraw()
widgets.VBox([slider, output])
```

### Eh–pH (Pourbaix) diagrams

Which form of an element wins, and where.

```python
from microbial_thermo.figures import plot_pourbaix

plot_pourbaix("Fe")                       # Fe–S–CO2 at 25 °C
plot_pourbaix("As", activity=1e-8)
plot_pourbaix("Fe", fixed={"S": ("SO4-2", 1e-5)})
```

Every species of the element is formed from a common basis — the element,
water, protons and electrons — and at each point the one with the lowest free
energy per mole of element is drawn. Defaults exist for As, Fe, Mn, S, Se, N,
C, Cr, U and Cu; pass `species=` for anything else.

**Two inputs that are not details.** The **dissolved activity** sets where
solids appear, and lowering it *shrinks* the solid fields — dilution moves you
further from saturation. And a species containing another element only has a
field because that element is present at some concentration: iron's pyrite
field exists because there is sulfide about. Those are declared through
`fixed=` and printed on the figure. A species whose extra elements are not
covered is **refused**, not silently mis-weighted.

An auxiliary activity of exactly **zero means the element is absent**: every
species needing it is dropped by name, with the reason in `series.skipped`,
and the figure stops listing it as held fixed. (`log(0)` would put those
species at `+inf` and give the same picture, but an infinity in the array is
a bug waiting for the first caller to average one.) A negative activity is
refused, and the element being drawn may not be zeroed at all.

The water stability lines are computed from the library's own couples using
O₂(g) and H₂(g) at 1 bar, which reproduces the published 1.229 V exactly.
(Against O₂(aq) at unit activity it comes out 43 mV higher — a different
reference state, and the wrong one here.)

The coloured fill is rasterised inside the SVG; the boundaries, labels and
water lines stay vectors. Drawn as 240 × 240 vector cells it made a 12 MB
file, and now it is under 100 kB.

**It reproduces the speciation layer independently.** The vertical boundaries
of the arsenate fields fall at pH 2.28, 6.77 and 11.61; the pKa ladder
computed from formation energies by a completely different route gives 2.26,
6.76 and 11.60. Sulfur's boundaries land on 2 and 7, matching bisulfate and
H₂S. That agreement is asserted in the tests.

### Bjerrum plots

The fraction of each acid–base form against pH, one panel per family:

```python
from microbial_thermo.figures import plot_bjerrum, bjerrum_families

plot_bjerrum("S")                     # sulfide, sulfite, thiosulfate, sulfate
plot_bjerrum("C", temperature_c=60)
plot_bjerrum("N", families=["ammonia", "nitrite"])
[f.name for f in bjerrum_families("C")]   # ['carbonate', 'acetate', 'formate']
```

A family is drawn when one of its members is on the element's Eh–pH diagram,
so the Bjerrum plot is that diagram's pH axis read one oxidation state at a
time: two neighbouring forms are equal exactly at their p*K*a, which is where
the vertical boundary between them falls. The tests read NH₄⁺/NH₃ off the
nitrogen Eh–pH field and find it at the p*K*a, 9.24, to within one grid step. Selenium (selenate, selenite) and
chromium (chromate) have families too. Every element notebook from 05 to 12
draws its Bjerrum plot beside its Eh–pH diagram where it has one, and
notebooks 05–09 draw the redox cycle (below), static and under sliders.
The p*K*a values are in each panel's title and come from
`speciation.pKa_ladder`, so they follow temperature. Iron and manganese have
no family on their diagrams, nor has uranium, and they raise rather than
draw an empty figure. A
family built on a hand-entered energy (hydroxylamine, hydrazine) carries the
unverified footnote. Static only, by choice. `figures_out/elements/` holds
`carbon_bjerrum`, `nitrogen_bjerrum` and `sulfur_bjerrum`.

### Redox-cycle diagrams

An element's forms by oxidation state, with each microbial step as an arrow:

```python
import microbial_thermo as mt
from microbial_thermo.figures import plot_redox_cycle, interactive_cycle, cycle_steps

plot_redox_cycle("nitrogen")                                  # E0' at pH 7, 25 °C
plot_redox_cycle("Fe", mt.Conditions(pH=6.5, concentrations={"Fe+2": 1e-5}), primed=False)
interactive_cycle("sulfur")                                   # pH, T and log a sliders
[(s.reduced, s.oxidized, s.branch, round(s.potential_v, 3)) for s in cycle_steps("S")]
```

Oxidation state is the vertical axis and every form sits on the centre line
at its state; two forms at one state (Fe³⁺ and goethite) are stacked about
it. **Oxidative steps run up in lanes on the right, reductive steps down in
lanes on the left**, so a couple used both ways, such as NO₃⁻/NO₂⁻, appears
once on each side with the same potential. Each arrow is labelled with its
couple's potential and the electrons in its half reaction as written
(NH₄⁺/N₂ is 3 e⁻ per N). Lanes are packed so no two steps in one lane
overlap, and a label slides along its lane to stay clear of legs that cross
it.

The potential is E°′, every species at unit activity and protons at the pH,
exactly as on the redox tower: the tests check every cycle step that is
also a tower couple against the tower to the microvolt. With
`primed=False` it is E at the conditions' concentrations. **There is no ΔG
on a step**: a half reaction has none until it is paired with a partner
couple. There are no enzyme or gene names. The steps are data, in
`data/redox_cycles.yaml`; CO₂/methanol is the one step that is not a tower
couple.

Hydroxylamine has data at 25 °C only, so away from 25 °C its two nitrogen
steps are left out and named under the figure, as the tower leaves them
out; its unverified formation energy is footnoted. `interactive_cycle`
needs a live kernel: at log *a* = 0 it draws E°′, anywhere else it sets
every dissolved form of the cycle to that activity and draws E. No gas
slider, because every form on these cycles is the dissolved one.
`figures_out/elements/<name>_cycle.{svg,png}` holds the five at pH 7.

### Latimer diagrams

An element's redox ladder, as a chain of couple potentials.

```python
from microbial_thermo.figures import plot_latimer, latimer_diagram

plot_latimer("As", pH=7.0)                     # the ladder a cell sees
plot_latimer("Cu", pH=0.0, show_half_reactions=True)

ladder = latimer_diagram("Mn", pH=8.0, temperature_c=4.0)
ladder.to_frame()
ladder.potential("Pyrolusite", "Mn++")         # any pair, not just adjacent
```

Each species is decomposed onto the same basis the Eh–pH diagram uses, giving
its free energy per mole of the element and its oxidation state; for two forms
A and B the couple `A + n e⁻ → B` has `n = z_A − z_B` and `E = (g_A − g_B)/nF`.
No table of standard potentials is consulted anywhere, so agreement with
published values is a real check: Cu²⁺/Cu⁺ comes out +0.162 V against a
tabulated +0.153, Cu⁺/Cu +0.518 against +0.521, S/H₂S +0.145 against +0.144,
NO₃⁻/NO₂⁻ +0.821 against +0.835.

**The point of computing rather than copying** is that every published Latimer
diagram is drawn at pH 0 or pH 14 and 25 °C. This one is drawn wherever you
ask, and **which species sits on each rung changes with it** — arsenic(V) is
H₃AsO₄ at pH 0, H₂AsO₄⁻ at pH 4 and HAsO₄²⁻ at pH 7. The rung is whichever form
has the lowest energy at the working pH; the others are kept in
`.alternatives`.

**Skip-step potentials are electron-weighted**, which is the classic exercise
and the classic mistake — `ladder.potential()` does it properly rather than
averaging the arrows.

### Frost–Ebsworth diagrams

The same information, plotted so the eye does the work.

```python
from microbial_thermo.figures import plot_frost, frost_diagram

plot_frost("N", pH=0.0, annotate_slopes=True)
plot_frost("Mn", pH=7.0)

diagram = frost_diagram("Cu", pH=0.0)
diagram.most_stable.backend                     # 'Cu'
[str(d) for d in diagram.disproportionation()]
# ['Cu+ -> Cu++ + Cu  (0.5 : 0.5 of the Cu, -17.2 kJ/mol Cu)']
```

Volt equivalent against oxidation state: the **slope** between two points is
that couple's potential, a point **above** the line joining two others
disproportionates, and the **lowest** point is where the element ends up. The
stable forms are the lower convex hull, and everything off it is reported with
the reaction it would run and the energy it would release. **Both are per mole
of the element**, like the diagram: the fractions are the shares of the
element's atoms going to each product, and the energy is per mole of N, Cu or
Mn. That is per mole of the species only when every form carries one atom of
the element; hydrazinium (N₂H₅⁺) falls 84.5 kJ per mole of N at pH 7, which is
169 per mole of N₂H₅⁺.

**Showing every form of a state.** By default each oxidation state
contributes one point — the form with the lowest energy at the working pH,
which is the one that exists. `predominant_only=False` keeps them all, and
then several species share an x: graphite and acetate at C(0), all four
arsenates at As(V).

```python
plot_frost("As", pH=7.0, predominant_only=False)              # show all, name the predominant
plot_frost("As", pH=7.0, predominant_only=False, label="all") # name every form
plot_frost("As", pH=7.0, predominant_only=False, show="predominant")
```

`show=` decides which points get a marker and `label=` which get named; both
take `"all"` or `"predominant"`, independently. Labels in a crowded column are
staggered with leader lines back to their markers, because H₂AsO₄⁻ and
HAsO₄²⁻ differ by a few millivolts at pH 7 and print on top of each other
otherwise.

**Predominant is not the same as stable**, and the diagram distinguishes them.
Predominant is a comparison *within* one oxidation state — which arsenate,
decided by pH. Stable is a comparison *across* states — whether that arsenate
survives at all, decided by the hull. A minority acid form is drawn as an open
grey marker rather than a red one: it is not falling apart, it is simply
outcompeted at its own oxidation state. It is never reported as
disproportionating, and the hull is computed over the predominant forms only —
without that, H₃AsO₄ came out "stable" at pH 7 and the hull ran vertically down
the As(V) column, drawing an acid dissociation as a redox step.

Distances *across* the diagram are potentials; distances *up and down within*
one oxidation state are free energies. `slope()` refuses a same-state pair
rather than dividing by n = 0.

**The convention for negative oxidation states**, which is where this stalled,
turns out not to be a convention at all. Write each species' formation from the
element, `E + b H₂O + c H⁺ + (−z) e⁻ → S`, take that reaction's free energy per
mole of the element with electrons at the SHE zero, and divide by the Faraday.
A hydride simply has a *positive* electron count and comes out negative on its
own. Ammonium lands at −0.823 V against the textbook −0.82 and sulfide at
−0.289 against −0.288, with no sign rule applied anywhere.

**What does need care is the reference.** On an Eh–pH diagram the element
reference cancels; here it *is* the zero of the y axis. Drawing nitrogen
against dissolved N₂ instead of N₂ gas puts every point 0.094 V low — which is
how this was caught. Where no elemental form exists at all (chromium and
uranium metal are in none of our databases) the figure says so, in the
footnote under the axis: the slopes remain valid, the heights do not.

**Two rules keep the ladders honest.** A species only earns a rung if its
electron count really is an oxidation state, which means no auxiliary
elements — this is what keeps **pyrite off the iron ladder**, where its count
against a sulfate basis is −12 for an iron that is plainly Fe(II). Siderite is
refused with it, although its carbonate carbon would have been fine; a
mechanical rule that is never wrong beats a clever one that is sometimes wrong
and silent about it. Nothing is lost, because siderite is Fe(II) and the Eh–pH
diagram is where a siderite field belongs.

The one exception is a species with a **SMILES**, where the auxiliary's state
can be read off the bonds rather than assumed. Dimethyl sulfide is admitted to
the carbon ladder against a bisulfide basis — S(−II) in both — and refused
against the default sulfate one:

```python
frost_diagram("C", species=["HCO3-", "dimethyl sulfide", "Methane(aq)"],
              fixed={"S": ("HS-", 1.0)})
```

Minerals carry no SMILES, so pyrite and siderite are refused exactly as before.

**Nothing asked for disappears without a word.** A species can miss a ladder
three ways: the basis cannot decompose it at all (methylamine with no nitrogen
basis), its electron count is not an oxidation state (pyrite), or another form
of the same state wins at this pH (CO₂(aq) against bicarbonate at pH 7). The
first two are in `.excluded` as `(species, reason)` pairs and the third in a
Latimer diagram's `.alternatives`, and both figures print a note under the axis
naming each one with its reason. `show_omitted=False` turns the note off; a
panel drawn into an axis you supplied never gets one. On a Frost diagram the
arbitrary-zero warning and the unverified-data notice share that footnote,
so they cannot overlap it, and neither is switched off with the omissions.

Points that are not the lowest at their oxidation state are drawn as open
grey squares and keyed "other species at the same state". Usually they are
acid–base forms (H₂AsO₄⁻ beside HAsO₄²⁻). With `species=` they can also be
different compounds (methanol and DMS at C(−II)), and the key makes no claim
about whether those are stable.

```python
diagram = latimer_diagram("C", species=["HCO3-", "CO2(aq)", "Methanamine(aq)", "Methane(aq)"])
diagram.excluded       # (('Methanamine(aq)', 'Methanamine(aq) contains N, ...'),)
diagram.alternatives   # ((4.0, 'CO2(aq)'),)
```

### All three, under sliders

```python
from microbial_thermo.figures import interactive_element, plot_interactive_element

interactive_element("Mn")                              # ipywidgets, live kernel
plot_interactive_element("As", save_html="figures_out/as")   # standalone page
```

```python
interactive_element("As", panels=("latimer", "frost"), label="all")
```

Latimer, Frost and Eh–pH on one canvas, with temperature, pH and dissolved
activity on sliders. The pH slider is drawn on the Eh–pH panel as a vertical
line, so the other two panels are visibly a slice through it.

The Frost panel gets **two dropdowns of its own** — `show` and `label`, each
`"all"` or `"predominant"` — so the minority forms of an oxidation state can
be brought in and out while the sliders move. Arsenic is the case they were
built for: six species across two oxidation states, swapping places as the pH
changes. `panels=` selects which of `"latimer"`, `"frost"` and `"pourbaix"` to
draw; the Latimer–Frost pair needs no expensive axis and is the lightest
useful widget. Both controls are in the exported HTML too, as `<select>`
elements wired into the same redraw.

**Only temperature costs anything.** A pH change is already a coefficient on
the decomposition and an activity change is $RT\ln(a_2/a_1)$ per mole of the
element on the aqueous species, so the grid is built once over temperature and
every slider move afterwards is arithmetic on floats already in memory — the
Eh–pH panel included, since it is an argmin over a stack of planes. The tests
assert that a series taken from the grid at a new pH and activity equals one
built from scratch, exactly rather than approximately.

**A species has to be available at every temperature or at none.** Manganite
carries a single log K at 25 °C, so it is on the static 25 °C diagram and
cannot be on an interactive one: a phase that appears and vanishes as a slider
moves is a different diagram each time, not the same one at new conditions. It
is dropped from the whole grid and named on the figure.

The exported HTML carries the *decomposition* — base energy, proton and
electron coefficients per species per temperature — and rebuilds all three
diagrams in JavaScript, convex hull included. That means two implementations
of the same equations, so the test suite runs the real exported script in
node and checks it against the library: volt equivalents and Latimer
potentials agree to 1e-9, the hulls match, and the Eh–pH fields agree cell by
cell. The check skips where node is not installed rather than pretending to
pass.

### Sweeps without plotting

```python
from microbial_thermo.sweep import sweep, partial_pressure_axis

result = sweep(reaction, partial_pressure_axis("H2(g)"))
result.to_frame()          # a pandas DataFrame
```

---

## Command line

```
$ mthermo --help
Usage: mthermo [OPTIONS] COMMAND [ARGS]...

  Thermodynamics for microbial physiology and biogeochemistry.

Options:
  --version        Show the library and dependency versions, then exit.
  --database TEXT  Path to an alternative pyGCC database file.
  --help           Show this message and exit.

Commands:
  couple      Balance one redox couple and report its potentials.
  elements    Write Latimer, Frost and Eh-pH files and a standalone page...
  figure      Render a figure to SVG and PNG, or to standalone HTML for...
  reaction    Compute a whole reaction from a donor and an acceptor couple.
  speciation  Show acid-base speciation at a given pH and temperature.
  species     List known species, optionally filtered by a substring.
  tower       Print the reference redox couples, ordered by potential.
```

Examples:

```bash
mthermo couple HS- SO4-2
mthermo reaction -d "H2(g)" "H+" -a HS- SO4-2 --normalize-to integer --show-work
mthermo reaction -d "H2(g)" "H+" -a methane CO2 -p "H2(g)=1e-5" --ph 6.8
mthermo figure -d acetate CO2 -a H2O O2 --kind tower -o figures/acetate
mthermo figure -d "H2(g)" "H+" -a HS- SO4-2 --kind explorer -o figures/explorer
mthermo tower --ph 7 -T 25
mthermo speciation                      # every family and its pKa ladder
mthermo speciation sulfide --ph 7 -T 60
mthermo species sulf
mthermo elements                        # C, N, S, Fe, Mn into figures_out/elements/
mthermo elements Fe Mn --no-page --ph 6
```

```
$ mthermo couple HS- SO4-2
reduction   SO4-- + 9 H+ + 8 e- -> HS- + 4 H2O
oxidation   HS- + 4 H2O -> SO4-- + 9 H+ + 8 e-
n electrons 8
S oxidation state 6 -> -2
E0          +0.249 V
E0'         -0.217 V
```

### Version tracking

```
$ mthermo --version
microbial_thermo 0.1.0
computational dependencies:
  pygcc        1.5.3
  numpy        2.4.6
  pandas       2.3.3
  scipy        1.17.1
  chempy       0.10.1
  sympy        1.14.0
  pint         0.25.3
  matplotlib   3.11.1
  plotly       7.0.0
```

---

## How it works, and why

### The two-path cross-check

Every `Reaction` computes its free energy twice on construction: once by
summing formation energies over the whole reaction, and once as $-nF\Delta E$
from the two half-reaction potentials. Disagreement raises
`ThermodynamicConsistencyError`. Redox sign errors are the characteristic
failure in this field — textbooks included — so the check runs on every
calculation, not only in the test suite.

### Working with pyGCC

pyGCC exposes no arbitrary-reaction API: `calcRxnlogK` only evaluates a
species' *database-defined* formation reaction. So this library assembles
$\Delta G_\mathrm{rxn} = \sum_i \nu_i \Delta G_{f,i}$ itself from per-species
values. Three consequences worth knowing:

- **Water is not a database species.** HKF parameterises solutes, not the
  solvent, so H₂O comes from `iapws95` instead.
- **Gases and minerals are not HKF solutes.** They carry Maier–Kelley
  coefficients and are routed through `heatcap`.
- **There is a cliff at 100 °C.** At exactly 100 °C, 1 bar is below the
  saturation pressure and water would be steam, so `supcrtaq` returns `NaN`.
  Pressure follows the saturation curve at and above 99 °C.

### Are the databases mutually comparable?

Numbers come from four places: `speq21.dat` (HKF aqueous solutes), `speq21.dat`
again via `heatcap` (gases and some minerals), `thermo.com.dat` (minerals the
others lack, through log K), and `iapws95` (water). The mineral route *mixes*
sources — log K from one file, basis-species energies from another — so it has
to be justified rather than assumed.

It was checked directly. For the 900-odd species present in **both** databases,
the tabulated log K was compared against the log K predicted from the HKF
parameters. The median discrepancy is 0.0000 log K and 809/939 agree within
0.1, so the two files are the same SUPCRT lineage and may be combined. The
basis species the mineral route actually leans on (Fe³⁺, HS⁻, CO₂(aq), OH⁻)
agree to better than 0.15 kJ/mol.

The audit found one real inconsistency, now corrected. IAPWS-95 puts liquid
water at −237.140 kJ/mol while the rest of the data assumes the SUPCRT
convention of −237.18 — a 9 cal/mol reference-state difference, not an error
(−237.14 is modern CODATA). Back-calculating the water energy implied by the
OH⁻, Fe³⁺ and CO₂(aq) reactions gives −56687.7 cal/mol every time. Water is
therefore shifted by a constant onto the SUPCRT datum, which preserves the
IAPWS-95 temperature dependence exactly and removes a systematic 0.041 kJ/mol
error *per mole of water* from every reaction. Pass
`PygccBackend(water_convention="iapws")` to opt out.

Three genuine inter-database disagreements survive and are documented rather
than hidden: rhodochrosite (2.5 kJ/mol — we use the `speq21` value, which is
nearer the published one), FeOH⁺ (1.1 kJ/mol), and the Mn(III)/Mn(VII) set
(0.4 kJ/mol). All are held to declared tolerances by
`tests/test_database_consistency.py`, so a database change that widened them
would fail the suite.

### Validation

Checked against independent published values:

| quantity | computed | published |
|---|---|---|
| $\Delta G_f$(H₂O) | −237.14 kJ/mol | −237.1 |
| $\Delta G_f$(SO₄²⁻) | −744.46 kJ/mol | −744.5 |
| $\Delta G_f$(acetate) | −369.32 kJ/mol | −369.3 |
| $E^{\circ\prime}$(H⁺/H₂) | −0.414 V | −0.414 |
| $E^{\circ\prime}$(O₂/H₂O) | +0.815 V | +0.816 |
| $E^{\circ\prime}$(SO₄²⁻/HS⁻) | −0.217 V | −0.217 |
| $E^{\circ\prime}$(Fe³⁺/Fe²⁺) | +0.770 V | +0.770 |
| $\gamma$(Na⁺) at I = 0.1 | 0.775 | ~0.77 |

Textbook potentials are asserted as ranges rather than equalities: published
tables differ by tens of millivolts between sources because of differing
standard states and database vintages, and asserting equality would encode one
textbook's conventions as truth.

---

## Development

```bash
python -m unittest discover -s tests     # 850 tests, ~230 s plugged in
MT_SKIP_NOTEBOOKS=1 python -m unittest discover -s tests   # skip the slow notebook runs
ruff format microbial_thermo tests
ruff check microbial_thermo tests
```

---

## Known limitations

- **Glucose, pyruvate and hydroxylamine are absent** from every database pyGCC
  ships. Acetate, formate, lactate, propanoate, butanoate, methanol and ethanol
  are present. The three missing ones come from the hand-entered supplemental
  table instead. Glucose and pyruvate are now traced; hydroxylamine, and the
  two species derived by p*K*a (`NH3OH+`, `N2H4(aq)`), are flagged
  `verified: false` — they warn on every use and footnote any figure that
  depends on them. All three are 25 °C only, so a nitrogen diagram that
  includes them cannot also have a temperature slider.
- **NO and N₂O are dissolved forms only.** They come from OBIGT (see
  *Imported external data*). NO(g) is available from the GWB file; N₂O(g) is
  in none of our databases. Published denitrification potentials are usually
  for the gases and differ from the dissolved ones by the solvation energy,
  0.16 V for nitrite/NO. `N2H6++` is in `speq23.dat` but unregistered; it
  matters only below pH ≈ −1.
- **Isothermal minerals.** A few phases — manganite and birnessite among them —
  are tabulated at 25 °C only in the source database. They evaluate at 25 °C and
  raise `OutOfRangeError` elsewhere rather than inventing a temperature
  dependence the data does not contain.
- **N₂O is absent**, so the full denitrification pathway cannot be stepped
  through species by species.
- **Neutral species are treated as ideal** ($\gamma = 1$) under the B-dot model,
  the usual Helgeson convention. Dissolved-gas activities are therefore not
  salted out.
- **Speciation acts on activities, not on a transformed standard state.**
  Giving a family total yields the correct activity of each form, which is what
  in-situ ΔG needs. It is not the same as eQuilibrator's Legendre-transformed
  ΔG′ over pseudoisomer groups, where protons are implicit and reactions are
  balanced without H⁺. Here H⁺ is always explicit and balanced. See Future work
  item 1.

---

## Future work

Ordered by logical dependency first, then by effort within each tier. Earlier
items unblock later ones.

**Numbering is stable, and now actually is.** Completed items keep their
original number and move to the table above rather than being renumbered,
because `NOTES.md` and commit messages refer to them by number.

These were ordered-list items until 24 September 2026, which quietly broke that
promise: Markdown renumbers an ordered list from its first item regardless of
the digits written, so a file saying 24, 25, 26, 27 rendered as 18, 19, 20, 21
and nobody reading GitHub saw the numbers this repo cites. They are plain
bullets with literal `#N` labels now, which render the same everywhere.

**Next up:** the corrections agreed on 1 November 2026 (#29–#32 and #34) are done,
#29, #35, #36 and most of #37 on 10 December; a standalone cycle page is
what is left of #37. #40 finishes #29's correction on the tower and the
light budget. The older items are
independent of each other, and **9** (two-dimensional contours) and **15**
(uncertainty propagation) are the two that would add most to the figures that
now exist.

### Completed

| # | Item | Where it lives |
|---|---|---|
| 3 | Syntrophy window figure | `figures/syntrophy.py`, `tests/test_syntrophy_figure.py`, notebook 02 |
| 5 | Underdetermined full-equation balancing | `balance_equation(..., fix=)`, `tests/test_ambiguity.py`, notebook 04 |
| 6 | Execute the notebooks in the test suite | `tests/test_notebooks.py` |
| 7 | Phase-ambiguous species names | `canonical:` in `species.yaml`, `registry.ambiguities()`, notebook 04 |
| 10 | Interactive redox tower | `tower.tower_grid`, `figures/interactive_tower.py`, notebook 02 |
| 11 | Per-atom oxidation states on the half-reaction figure | `oxidation.format_per_atom_states`, `per_atom=True`, notebook 04 |
| 1 | Ionic-strength reference state | `Conditions.biochemical()`, `Reaction.activity_correction()`, `tests/test_reference_state.py` |
| 4 | Provenance export | `microbial_thermo/provenance.py`, `Reaction.provenance()`, `tests/test_provenance.py` |
| 18 | `resolve()` covering every route | `backends/pygcc_backend.py`, `tests/test_provenance.py` |
| 19 | Reproducible HTML exports | `EXPLORER_DIV_ID` in `figures/explorer.py`, `tests/test_provenance.py` |
| 2 (part) | Glucose and pyruvate traced and verified | `data/supplemental_gibbs.yaml`, `tests/test_provenance.py` |
| 21 | Minimal-integer balancing as an opt-in | `balance_equation(..., choose="minimal")`, `tests/test_ambiguity.py` |
| 20 | Compatible datasets | `speq23` base, `supcrtbl` supplement, OBIGT import; `tests/test_datasets.py` |
| 22 | External data, imported and provenance-tagged | `microbial_thermo/external.py`, `data/external/`, `tests/test_external.py` |
| 27 | Oxidation states cross-checked independently | `tests/test_oxidation_crosscheck.py` (pymatgen, test-only) |
| 14 | Wider mineral and trace-metal support | `data/species.yaml`, `tests/test_minerals.py` |
| 13 | Eh–pH (Pourbaix) diagrams | `figures/pourbaix.py`, `tests/test_pourbaix.py` |
| 24 | Latimer diagrams | `figures/latimer.py`, `tests/test_latimer.py` |
| 25 | Frost–Ebsworth diagrams | `figures/frost.py`, `tests/test_frost.py` |
| 26 | Interactive Latimer, Frost and Eh–pH | `figures/interactive_element.py`, `tests/test_interactive_element.py` |
| 28 | Per-element notebooks | `notebooks/05`–`12`, executed by `tests/test_notebooks.py` |
| 33 (part) | Stalled-kernel watchdog for the notebook runs | `StallWatchdog` in `tests/test_notebooks.py` |
| 30 | Methyl disproportionations count the electrons the methyls move | `reactions.yaml`, `tests/test_methanogenesis.py`, notebooks 03 and 13 |
| 34 | Frost footnotes share one block; the key says "other species at the same state" | `figures/frost.py`, `figures/interactive_element.py`, `tests/test_frost.py`, notebook 13 |
| 32 | Attributions checked: the S organism is not *Syntrophus*; notebook 13's sources verified | `reactions.yaml`, notebook 13 |
| 31 | Methylammonium, and the di- and trimethylamines, from OBIGT's joule rows | `data/external/obigt_organic_aq_joule.csv`, `external.py`, `acid_base.yaml`, `tests/test_external.py`, `tests/test_methanogenesis.py`, notebooks 03 and 13 |
| 35 | Standalone pages and SVG/PNG files for C, N, S, Fe and Mn | `figures/element_pages.py`, `mthermo elements`, `figures_out/elements/`, `index.html`, `tests/test_element_pages.py` |
| 36 | Bjerrum plots | `figures/bjerrum.py`, `figures_out/elements/*_bjerrum.*`, `tests/test_bjerrum.py` |
| 37 (part) | Redox-cycle diagrams, static and with live-kernel sliders | `figures/cycle.py`, `data/redox_cycles.yaml`, `figures_out/elements/*_cycle.*`, `tests/test_redox_cycle.py` |
| 29 | Per-ion energy floors: a `turnover:` species per metabolism, floors on the syntrophy window, explorer and ladder; notebook claims recomputed | `reactions.yaml`, `library.py`, `figures/floors.py`, `tests/test_energy_floors.py`, notebooks 02, 03, 07 and 13 |

### Tier 1 — small, and builds directly on what exists

> **A standing note on the transformed (Legendre) standard state.** It was
> evaluated and deliberately declined; the reasoning is kept here so it does
> not get relitigated.
>
> - There are two conventions, not one. The *microbial bioenergetics*
>   literature — Thauer, Jungermann & Decker; Amend & Shock; LaRowe & Amend —
>   writes reactions with explicit species and explicit protons. **That is
>   already what this library computes**, and our −152.2 kJ/mol for
>   hydrogenotrophic sulfate reduction sits on the ≈−152 kJ/mol tabulated
>   there. The *biochemical* convention (Alberty, IUBMB, eQuilibrator) is the
>   one we do not match.
> - The two agree more than expected. For a reaction whose every reactant is a
>   single species, hydrogen conservation forces the transformed result to
>   equal our species-level ΔG°′ *exactly*; the transform is pure rebookkeeping
>   there. They diverge only through pseudoisomer grouping, bounded by the
>   mixing entropy $RT\ln(\text{populated forms})$ — at most ≈1.7 kJ/mol, for a
>   diprotic reactant sitting exactly on its p$K_a$.
> - **Ionic strength does not close the gap.** This was the original plan for
>   item 1, and measuring it killed the idea: an ionic strength scales activity
>   *coefficients*, and ΔG°′ is defined at unit activity, so the shift there is
>   not small but exactly **zero**. `Conditions.biochemical()` now exists and is
>   the right reference state for concentration-dependent work, but it does not
>   reconcile anything with an Alberty table.
> - The cost is not small: a second balancing path (dropping both the hydrogen
>   and charge rows from the conservation matrix), a transformed analogue of
>   the two-path cross-check, group identities throughout the reaction layer,
>   and figures that lose their H⁺ terms — which for a biogeochemistry course
>   is a regression, since proton stoichiometry is precisely what teaches why
>   pH moves the energetics.
>
> Revisit only to interoperate with eQuilibrator values or to do
> metabolic-pathway thermodynamics, where everything upstream is in Alberty's
> convention and mixing conventions silently corrupts a pathway sum.

- **#2 · Verify the supplemental values** — *partly done*. Glucose and pyruvate
   are now traced and verified (see the Completed table). **Hydroxylamine is
   still outstanding**: it is in none of the fifteen databases bundled with
   pyGCC and not in CHNOSZ's OBIGT either, in either its inorganic or organic
   tables. The likely primary source is the NBS tables — Wagman *et al.*
   (1982), *J. Phys. Chem. Ref. Data* **11**, Suppl. 2 — which NIST has since
   digitised; that should settle it. `Biomass(aq)` is on the unverified list
   **permanently** and correctly: ⟨CH₂O⟩ is a modelling placeholder, not a
   compound.
- **#33 · Notebook-run watchdog and faster notebook tests** — *partly done*.
   The watchdog is in (see the Completed table). A kernel that is running a
   cell but has used under 5 % of a CPU for 30 s is killed and retried, so a
   hang now costs about 30 s instead of 240. The hangs themselves had a
   cause, fixed on 10 December 2026: a widget that captured its figure with
   `with output:` (see "Slider widgets of your own" above, and `NOTES.md`).
   The watchdog stays as a backstop. **Still open:** run the 13
   notebooks in parallel, which would cut their wall time to about that of
   the slowest one.
- **#40 · Per-ion verdicts on the tower and the light budget.** #29 left
   two places that still compare a reaction *as written* with −20 kJ/mol:
   the redox tower's side panel and scale bar ("above/below the biological
   energy quantum", 0.104 V at 2 e⁻), and `light_budget` /
   `photons_required`, which count photons down to −20 per reaction. Both take
   a bare `Reaction`, which does not know its organism's turnover, so each
   needs a `turnover=` argument like the explorer's.

### Tier 2 — moderate, mostly new figures over existing machinery

- **#8 · Environmental gradient profiles**: read a CSV of depth, T, pH and
   concentrations and plot the affinity of many metabolisms against depth — the
   figure that makes redox zonation fall out of thermodynamics.
- **#9 · Two-dimensional contours** over pairs of variables ($p\mathrm{H_2}$ × pH,
   T × pH) with the $\Delta G = 0$ and energy-quantum contours drawn.
- **#12 · Problem generator and grader**: randomised conditions with worked
    solutions, built on show-your-work.
- **#37 (rest) · A standalone redox-cycle page.** The static cycle figures
    and the live-kernel sliders are done (see "Redox-cycle diagrams"). A
    page that runs with no kernel, like the element pages, would need the
    potentials rebuilt in JavaScript or precomputed over a pH × T grid.
- **#38 · Gas–headspace partitioning in a closed vessel.** The volume ratio
    alone is not enough. For a gas whose dissolved neutral form follows
    Henry's law, $c_\mathrm{aq} = K_H\,p$, the fraction of the gas that is
    dissolved at equilibrium is

    $$f_\mathrm{dissolved} = \frac{1}{1 + \dfrac{V_\mathrm{gas}}{\alpha\,K_H\,R\,T\,m_\mathrm{water}}}$$

    with $K_H$ in mol kg⁻¹ bar⁻¹, $V_\mathrm{gas}$ in L,
    $R$ in L bar mol⁻¹ K⁻¹ and $m_\mathrm{water}$ in kg. Here $\alpha$ is
    total dissolved over neutral dissolved, which is
    $1 + 10^{\,\mathrm{pH}-\mathrm{p}K_{a1}}$ for CO₂ below about pH 9, and 1
    for CH₄ or H₂. (At pH 9, carbonate, with p$K_{a2}$ 10.33, is 4.7 % of the
    bicarbonate; above that, add its term.) So the calculation needs the temperature, the headspace volume,
    the mass of water and the total amount of each gas, plus $K_H$ and the
    p$K_a$, both of which this library can already compute from pyGCC. $K_H$
    is $\exp(-\Delta G^\circ_\mathrm{solv}/RT)$, from the gas and aqueous
    formation energies. At 25 °C, with equal volumes of gas and water, that
    gives 3.4 % of CH₄ dissolved. For CO₂ (p$K_{a1}$ 6.34 here) it gives
    47 % at pH 5, 82 % at pH 7 and 97.5 % at pH 8. pH is held fixed in those
    numbers. Equivalently, the total amount of gas, the headspace-to-water
    ratio, $T$ and pH fix the partial pressure,
    $p = n_\mathrm{total} / (V_\mathrm{gas}/RT + \alpha K_H m_\mathrm{water})$,
    and with it the dissolved activity $K_H\,p$, which is what ΔG needs. At a
    fixed pH that is the whole calculation, and nothing beyond this library is
    needed. Once pH, alkalinity and several gases interact, for example when
    the CO₂ itself sets the pH, a charge balance is needed. That is speciation
    modelling, which is PHREEQC's job (its fixed-volume `GAS_PHASE`); see #16. Neutral species are ideal here, so
    there is no salting out, and N₂O(g) is in none of the databases. As a
    reaction runs, its gases accumulate in the headspace and shift ΔG through
    $Q$, so the natural figure is a sweep over the extent of reaction.

### Tier 3 — larger, or needing data the current backend lacks

- **#15 · Uncertainty propagation** through formation-energy uncertainties, with a
    tornado plot showing which variable dominates. Note that SUPCRT-lineage
    databases mostly do not carry uncertainties, so this likely needs
    user-supplied values.
- **#16 · PHREEQC export**, emitting a reaction set as PHREEQC input so students can
    move from hand calculation to full speciation modelling. *Not started.*
    `RESEARCH.md` concluded that generating input is safe but importing
    results is not, because PHREEQC's own databases are a second dataset that
    disagrees invisibly with ours. One thing could change that: pyGCC has a
    `write_database` class that can write PHREEQC format, with log K values
    computed from the same direct-access data this library uses. A PHREEQC
    run on such a database should then rest on the same numbers. This is
    untested here. James has a separate PHREEQC speciation project
    (1 November 2026), which is the natural place to try it.
- **#17 · Pressure beyond near-surface**, opening up the hydrothermal and deep
    subsurface range pyGCC is actually built for.
- **#41 · The rest of the reverse N–S coupling (notebook 14's class
    project).** Done on 10 December 2026: DMSO, S₈(aq), COS, CO, the
    polysulfides S₂²⁻–S₅²⁻, mackinawite, FeS(am), greigite and marcasite;
    sulfammox, S⁰, S₈(aq), DMSO and COS-producing ammonium oxidation, the
    FeS and FeS₂ sinks against Fe²⁺, pyrite formation with the Thiel et al.
    (2019) checks, nitrate-dependent pyrite oxidation, reductive pyrite
    dissolution and FeS₂ as an acceptor; the species table and the Fe²⁺ and
    S₈(aq) inputs in the app; DMSO/DMS on the redox tower. Left:
    - **HSₙ⁻.** pyGCC has Sₙ²⁻ but not the protonated forms; the acid
      constants (Schwarzenbach & Fischer 1960, and later work by Kamyshny)
      were not reachable. No value for biogenic or colloidal S⁰ was sought.
    - **Frost overlays** for the C- and Fe-bearing sulfur species, drawn so
      they do not change the sulfur hull.
    - **Reading the sources** that were seen only second-hand: Wood (1981)
      for DMSO (+0.160 V, and its standard state for DMS), Kamyshny (2009)
      beyond the abstract, Thiel et al. (2019) to see why its −41 kJ is
      5–8 kJ more negative than this library's, and the JANAF tables
      against their printed text. Each can then become `verified: true`.
- **#42 · A "Species and terms" table in the app.** Done on 10 December
    2026: `mt.species_table()` and the app's fourth tab.
- **#39 · Global element pools and fluxes as Sankey diagrams** — *parked*
    (1 November 2026). This needs a sourced dataset of pools and fluxes, with
    a citation for every number, and this library has none. Thermodynamic
    sliders do not apply to a global budget, so it is a data project rather
    than a figure over existing machinery.

---

## Examples

Runnable scripts that go beyond a single call. Each is library-first — import
the functions from a notebook, or run the file for a CLI.

### Arsenite-driven carbon fixation

`examples/arsenite_carbon_fixation.py` builds the **anabolic** half of
chemolithoautotrophy — As(III) → As(V) driving CO₂ into biomass — and plots it
against pH beside the catabolism that pays for it.

```bash
python examples/arsenite_carbon_fixation.py --save figures/as_fixation
python examples/arsenite_carbon_fixation.py --biomass-dgf -130 --no-catabolic
```

```python
from arsenite_carbon_fixation import fixation_vs_ph, plot_fixation_vs_ph

result = fixation_vs_ph(temperature_c=25.0)
figure, _ = plot_fixation_vs_ph(result=result)
```

The reaction is **endergonic** — about **+80 kJ/mol** per electron pair at
pH 7 — and that is the point: fixing carbon costs energy, and an autotroph has
to earn it back from catabolism. Three things the figure makes visible:

- The cost falls by **11.4 kJ/mol per pH unit**, which is exactly
  2 × RT·ln10. Two protons leave per electron pair, so the slope is
  predictable before you plot it — the script prints the observed slope beside
  the prediction as a self-check.
- The catabolism moves at the *same* rate and the same direction, so the net
  improves twice as fast, about 23 kJ/mol per pH unit. Alkaline water is
  thermodynamically kinder to these organisms, which is one reason the best
  studied arsenite oxidisers come out of soda lakes.
- At pH 4 a one-to-one budget nets only −14 kJ/mol — **inside** the biological
  energy quantum. The margin is real, not a rounding detail.

`--biomass-dgf` re-runs with a different placeholder energy. Across any
plausible value the sign does not change, which is the honest way to use a
placeholder: show that the conclusion does not rest on it.

```
$ python examples/arsenite_carbon_fixation.py --help
Usage: arsenite_carbon_fixation.py [OPTIONS]

  Plot arsenite-driven CO2 fixation against pH.

Options:
  --ph-low FLOAT                Lowest pH.  [default: 4.0]
  --ph-high FLOAT               Highest pH.  [default: 10.0]
  --points INTEGER              Grid points.  [default: 25]
  --temperature FLOAT           Temperature in °C.  [default: 25.0]
  --biomass-dgf FLOAT           Override ΔGf of the ⟨CH2O⟩ placeholder,
                                kJ/mol, for a sensitivity run.
  --catabolic / --no-catabolic  Also draw the arsenite/O2 catabolism that pays
                                for the fixation.  [default: catabolic]
  --save TEXT                   Write SVG and PNG to this path stem.
  --show / --no-show            Open an interactive window.
  --version                     Show the library and dependency versions, then
                                exit.
  --help                        Show this message and exit.
```

## Files

| path | purpose |
|---|---|
| `NOTES.md` | operational knowledge for anyone picking this up: pyGCC's quirks, the conventions that must not drift, and the traps |
| `RESEARCH.md` | survey of other libraries and databases — balancing, lookups, gas solubility, speciation, and where to get more minerals and organics |
| `SPEC.md` | design specification, including verified backend findings |
| `PROMPT.md` | the original project brief |
| `AGENTS.md` | repository conventions for AI agents |
| `microbial_thermo/` | the library |
| `tests/` | unittest suite |
| `notebooks/` | jupytext-paired teaching notebooks, committed with outputs and executed by the suite |
| `examples/` | runnable analysis scripts, library-first with a CLI |

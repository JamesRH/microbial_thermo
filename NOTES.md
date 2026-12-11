# Notes for whoever works on this next

`RESEARCH.md` surveys the outside world — other libraries, and where to get
more minerals and organic compounds. `AGENTS.md` sets the rules; `SPEC.md` describes the design and §15 records where
the implementation departed from it; `README.md` is the user-facing guide. This
file is the accumulated operational knowledge — the things that cost time to
discover and are not obvious from reading the code.

---

## Getting going

```bash
source setup.sh          # builds the env if missing, activates, installs, registers the kernel
```

It must be **sourced**. `pygcc` comes from PyPI (not conda-forge) and is the one
sanctioned `pip` in the project.

```bash
python -m unittest discover -s tests     # full suite, 850 tests, ~220 s plugged in
MT_SKIP_NOTEBOOKS=1 python -m unittest discover -s tests   # ~95 s
python tests/test_balance.py             # one file, seconds — use this while iterating
ruff format microbial_thermo tests && ruff check microbial_thermo tests
```

The suite now executes the numbered teaching notebooks, which is the slowest
part (about two minutes plugged in) and the part most likely to catch a rename you did not expect.

**Notebook 02 is re-run before every commit** (James's standing request), so
`notebooks/tower_interactive.html` always matches the committed tower. A
Claude Code `PreToolUse` hook does it: `.claude/hooks/rerun-notebook-02.sh`,
wired in the git-ignored `.claude/settings.local.json`. On any `git commit` it
syncs the jupytext pair, executes 02 in place, drops the notebook's saved
widget state (fresh random IDs every run), and stages the `.ipynb`, the `.py`
and the page. A failed run blocks the commit. The hook adds ~25 s per commit.
Until 10 December, `store_widget_state=False` to nbconvert was no
alternative: 02's Output widget, which then captured its figure, made
nbclient raise `KeyError`. Since `show_in_output` it runs (3 of 3 on
10 December). The hook still drops the state itself; that was not changed.

**Stage in one command, commit in another.** The hook blocks the *whole*
Bash command, so in `git add ... && git commit` a blocked commit means the
add never ran either. Retrying just `git commit` then commits only what the
hook staged, which is notebook 02, under your message. This happened on
1 November and needed an amend. The hook has no stall watchdog. Its 600 s
waits on 1 November were the Output-widget hang, fixed on 10 December (see
"nbclient kernels hung because an Output widget captured a figure").

---

## What pyGCC will and will not do

These were all established by probing the installed package, not by reading its
docs, and several contradict what the docs imply.

**There is no arbitrary-reaction API.** `calcRxnlogK` only evaluates a species'
*database-defined* formation reaction. Every reaction energy in this library is
assembled as `sum(nu_i * dGf_i)` from per-species `supcrtaq` calls. That is the
core numerical path and there is no shortcut around it.

**Water is not a species.** `H2O` is absent from `dbaccessdic` because HKF
parameterises solutes, not the solvent. It comes from `iapws95(T=celsius, P=P).G`.

**Water needed a datum correction.** IAPWS-95 gives −237.140 kJ/mol; the rest of
the data assumes the SUPCRT convention of −237.18. A reference-state difference,
not an error, but it left a systematic 0.041 kJ/mol error *per mole of water*,
and water appears with coefficients of four or more in common half reactions.
`SUPCRT_WATER_GIBBS_CAL_25C` shifts it onto the right datum, preserving the
temperature dependence. `water_convention="iapws"` opts out.

**Gases and minerals are not HKF solutes.** They carry Maier–Kelley coefficients
and must go through `heatcap`, not `supcrtaq`. The discriminator is entry length:
13 parameters means aqueous HKF, anything else means `heatcap`.

**There is a cliff at exactly 100 °C.** At 1 bar water would be steam and
`supcrtaq` returns `NaN`. Only pyGCC's `P='T'` saturation sentinel works there —
a literal 1.013 also fails. Pressure follows the saturation curve at and above
99 °C. 0 °C exactly crashes IAPWS-95; the floor is 0.01.

**Vectorising over temperature is slower than looping** (507 ms for 10 points
against 284 ms). There is no vectorisation win. Use scalar calls behind the
cache, and precompute grids for anything interactive.

**Species names are legacy SUPCRT/GWB**: `Fe++`, `SO4--`, `S2--`, `Methane(aq)`,
`Sulfur(s)`, `Acetate`. Not `CH4(aq)`, not `Fe+2`. That is what `species.yaml`
exists to hide.

**`resolve()` only sees `species_dict`, not minerals.** `delta_Gf` handles all
three routes (HKF, GWB minerals, supplemental) but `backend.resolve()` checks
only the HKF dictionary, so it raises for Goethite, Pyrolusite and
`As(OH)3(aq)` while those species work perfectly well in reactions. The error
message then suggests the name you just passed, which looks like a bug and is
really this. Nothing downstream depends on `resolve` for those, so it has been
left alone -- but do not use `resolve` as an existence check.

**Arsenic has two As(III) representations differing by one water.**
`As(OH)3` / `H2AsO3-` (arsenous) and `HAsO2` / `AsO2-` (metarsenous) are the
same chemistry, and they agree to 0.21 kJ/mol over 0-100 C. They arrive by
*different routes* -- `As(OH)3(aq)` through GWB log K, `HAsO2(aq)` as direct
HKF -- so that agreement is real evidence. `HAsO2(aq)` is the single arsenic
species the two databases disagree on (0.26 kJ/mol, declared in
`KNOWN_DISAGREEMENTS`), which is why a bare `As(III)` resolves to
`As(OH)3(aq)`.

**Manganese oxides are in no direct-access database.** They come from GWB log K
values combined with HKF basis species — see `backends/gwb.py`. That mixing of
sources is justified in `tests/test_database_consistency.py`, which should be run
if the databases ever change. Three known inter-database disagreements are
declared there with their magnitudes.

---

## Conventions that must not drift

Breaking any of these silently produces plausible wrong numbers.

- **Couples are always `(reduced, oxidized)`.** Everywhere, without exception.
- **Half reactions are stored as reductions**, whatever direction they display
  in. That is what makes potentials comparable.
- **ΔE = E_acceptor − E_donor**, and ΔG = −nFΔE.
- **ΔGf(H⁺) = 0 and ΔGf(e⁻) = 0**, which puts everything on the SHE.
- **Stoichiometry is `Fraction`, never float.** Normalising to an electron pair
  must give exact quarters.
- **Figures normalise to an electron pair by default**, whatever the reaction was
  built with.
- **The two-path cross-check runs on every `Reaction` construction**, not only in
  tests. Do not make it optional to "speed things up"; redox sign errors are the
  characteristic failure here and this is what catches them.

---

## Traps

**`ruff format` reflows code between edits.** A string-replacement patch written
against what you last read will silently match nothing. Always confirm a patch
applied — several of mine reported success while changing nothing.

**Appending test classes after `if __name__ == "__main__"`** leaves them
unreachable when the file is run directly. `unittest discover` still finds them,
so it hides for a long time. One file had 28 tests and exposed 0 that way.

**`pkill -f <pattern>`** matches its own command line and will kill the shell
running it. It has already killed one session mid-command and lost an unwritten
file.

**A bare `+` is a charge, not a separator.** `Fe+3` is one species; only a `+`
with whitespace on both sides separates two. A `+` followed by a letter is a
missing-space error.

**Negative `n_electrons` means the couple was written backwards.** The potential
survives it — E = −ΔG/(nF) flips numerator and denominator together — so the
number looks right while the half reaction formats as an oxidation. That sign is
the only tell.

**A bare `H2` resolves to `H2(aq)`, not the gas.** The gas is 91 mV away at
pH 7. This is now *declared* rather than accidental: `canonical: true` in
`species.yaml` picks the winner for each contested name, and
`tests/test_ambiguity.py` fails if a new aqueous/gas pair is added without
declaring one. It used to depend on file ordering.

**Couple order does not set reaction direction.** `Couple.make(a, b)` is
always `(reduced, oxidized)`, but writing one backwards does *not* flip the
reaction: direction comes from which couple is passed as `donor=` and which as
`acceptor=`. A backwards couple gives identical n, E and dG, and only swaps
the `reduced`/`oxidized` labels and the oxidation-state annotations. So the
symptom is a mislabelled figure or a wrong `couple.reduced.backend`, never a
wrong energy. Confirmed by building both ways.

**`Couple` has no `.backend`.** The backend name lives on the `Species`, at
`couple.oxidized.backend` / `couple.reduced.backend`. For a multi-species side
use `couple.oxidized_side`, a tuple of `(Species, coefficient)` pairs -- note
a simple couple's side has length 1, so indexing `[1]` raises.

**An E°' is meaningless without naming the species.** The arsenate case makes
this unmissable: As(V)/As(III) at pH 7 reads +0.160 V written against H3AsO4,
+0.020 V against H2AsO4-, and +0.013 V against HAsO4--, purely because the
three differ in proton count. When checking a couple against a published
number, check the *standard-state* form first -- that convention is
unambiguous -- and only then argue about pH 7.

**A predominance diagram must account for every element in a species.**
The first Pourbaix implementation formed species from element + H2O + H+ + e-
only. Siderite's carbon and pyrite's sulfur were unaccounted, their energies
came out spuriously low, and the iron diagram was made entirely of those two.
Auxiliary basis species at fixed activity fix it, and an unaccounted element is
now refused. The corollary is worth knowing: a pyrite field on an iron diagram
exists only because sulfide is present at some stated concentration, so that
concentration is an input, not a detail.

**Dilution shrinks the solid fields on a Pourbaix diagram, not grows them.**
Lower dissolved activity means further from saturation, so the dissolved form
wins over more of the space. "The solid is at unit activity so dilution favours
it" is tempting and wrong; I asserted it backwards first.

**The water stability lines want O2(g) and H2(g) at 1 bar.** Against O2(aq) at
unit activity the upper line sits 43 mV above the published 1.229 V -- a
different reference state, not an error, but the wrong one to draw.

**A Pourbaix element reference cancels.** Every species picks up the same
-G(reference)/atoms per mole of element, so the choice does not move any
boundary. That is lucky, because monatomic N is in no database and neither
uranium nor chromium metal is in ours.

**`mean_oxidation_state` works only when every OTHER element is conventional.**
Not "oxides are fine": carbon in calcite resolves, calcium in the same mineral
does not, because carbon has no conventional state. Metal sulfides are refused
outright -- sulfur is -2 in sulfide and +6 in sulfate. It refuses rather than
guessing, which is correct; pymatgen is the cross-check for exactly these.

**pymatgen's `oxi_state_guesses` returns ranked candidates, not an answer**,
and rounds to four decimals. For pyrite its first guess is Fe(III)/S(-1.5) and
the correct Fe(II)/S(-I) is second. Assert membership in the candidate list,
never equality with the first, and compare with a 1e-3 tolerance or an exact
Fraction(8, 3) will not match 2.6667.

**Elemental Mn evaluates to -2.5 kJ/mol, not zero.** Every other elemental form
lands within 0.004 of zero through the GWB route. It is a database problem, and
any manganese Frost or Latimer diagram inherits the offset.

**Measure matplotlib text extents with the Agg renderer**, even when exporting
SVG; the SVG backend's metrics differ. And size equations by the *laid-out
extent*, not the sum of token widths — the latter omits inter-token gaps and lets
long equations overrun.

**pyGCC has two database doors and they are not interchangeable.**
`dbaccess=` takes SUPCRT sequential files (`speq21`, `speq23`, `supcrtbl`,
`berman`); `sourcedb=` + `sourceformat=` takes GWB, EQ3/6 and PHREEQC files
(`thermo.com.dat`, `thermo.2021.dat`, `data0.dat`, `phreeqc.dat`). Handing a
GWB file to `dbaccess=` dies inside pyGCC's float parser with
`could not convert string to float: '*'`, which looks like a corrupt file and
is not. I reported that as a pyGCC bug once; it was my mistake. This library
reads the GWB ones with its own parser in `backends/gwb.py`. pyGCC lives on
**Bitbucket**, not GitHub.

**`R` and `FARADAY` have magnitude 1.** They are defined as
`1 * ureg.molar_gas_constant` and `1 * ureg.faraday_constant`, so `R.magnitude`
is 1, not 8.314. Convert first: `R.to("J/(mol*K)")`. Likewise a bare float
temperature will not cancel against R — it needs `kelvin * ureg.kelvin`.

**nbclient kernels hung because an Output widget captured a figure. Fill
widgets from the kernel with `show_in_output`.** The hangs looked random:
three in the notebook tests, and twice in the commit hook on 1 November, both
times on the cell after notebook 02's interactive tower. Found on
10 December 2026 by recording every shell and iopub message of repeated
nbclient runs. The probe was a throwaway script, not committed. It wrapped
the client's `shell_channel.send` and both channels' `get_msg`, and on a
stall it sampled the kernel's CPU and dumped its stacks with faulthandler on
SIGUSR1. The sequence:

1. A widget redraws with `with output: clear_output(wait=True); plt.show()`
   (or `display(figure)` inside the `with`, or `widgets.interact`, which
   does the same thing internally). The kernel tells the client to redirect
   the next outputs into the widget.
2. nbclient's `OutputWidget` captures the figure and calls `sync_state()`.
   That sends the widget's new `outputs` (the whole PNG, about 213 KB for
   the tower) back to the kernel as a `comm_msg` on the **shell** channel,
   while the cell is still running.
3. Usually the kernel handles that message once the cell finishes, then the
   next cell's `execute_request`. Sometimes it never does. No `status: busy`
   arrives for the `comm_msg` or for the next request. The kernel sits idle
   (0 % CPU, main thread waiting in asyncio `select`) until nbclient times
   out. Sometimes it is only a long delay and the run then completes.

Rates, 30 widget cells per notebook: a bare ipywidgets Output plus matplotlib
notebook, with no library code, hung 3 times in 100 runs. The same notebook
with the tower's figure hung 18 times in 40 (14 in 40 in a second batch).
Notebook 02 itself hung about 1 run in 24 under the probe and 2 in 24 through the hook's
own command. The bigger message hangs more often, which fits the tower being
where it showed. The message is lost somewhere in ipykernel 7.3's shell
routing (shell-channel thread to main thread); that was not pinned further.

The fix is `figures/widget_output.py`. `show_in_output(output, *figures)`
formats in the kernel, exactly as `display()` would, and assigns
`output.outputs`. The state then travels from kernel to client only, and the
client never writes back. `interactive_tower`, `interactive_element` and the
hand-wired widgets in notebooks 06 and 07 use it. Side by side on the tower
notebook, 40 runs each (1,200 redraws): the capture pattern hung in 14 runs
and stalled a cell for over 20 s in 18; `show_in_output` did neither, in any
run. **Never use `with output:` or `widgets.interact` in a notebook or in
library code.** `tests/test_widget_output.py` fails if the library widgets go
back to capturing: run headless, captured output never reaches the widget.

`interactive_tower` also used to `display()` its box *and* return it, so
notebook 02's cell carried two outputs of the one widget and a live notebook
drew the tower twice. It now only returns the box, like
`interactive_element`.

`tests/test_notebooks.py` still retries once on `CellTimeoutError` or
`DeadKernelError`, as a backstop; laptop suspend caused one hang too. A
`CellExecutionError` is a real notebook bug and is never retried. A
`StallWatchdog` (since 1 November 2026) catches a hang itself. A thread
samples the kernel tree's CPU time, and a cell that has used under 5 % of a
CPU for 30 s gets its kernel killed, which nbclient reports as
`DeadKernelError` within a second. The final error then says "Kernel
stalled", not "Kernel died". An idle kernel was measured at about 1 ms of CPU
per second, so the margin is wide. The 240 s cell timeout stays as the
backstop for a kernel that is busy forever.

Two nbclient 0.11 traps the watchdog depends on. `on_cell_complete` fires
right after the execute request is *sent*, not when the cell finishes
(`client.py` ~line 987), so "a cell is running" is `on_cell_execute` ->
`on_cell_executed`. And a hung client may never reach `on_cell_executed`,
so the stall clock starts at `on_cell_execute` rather than waiting on any
reply.
The kernel pid is `client.km.provisioner.process.pid`.

**Plotly's native sliders cannot express independent dimensions.** A slider's
steps cannot read the other sliders' positions, so two sliders cannot select a
cell of a 2-D grid. The interactive tower's exported HTML builds its own
sliders in JavaScript instead. If you add another interactive figure with more
than one control, do not spend time trying to make `updatemenus` do it.

**The user runs JupyterLab against `notebooks/`.** Do not kill it. Their edits
arrive as working-tree changes; read a diff before assuming it is yours, and
never commit `-Copy1` duplicates (gitignored).

---

## Verify before asserting

The most useful discipline on this project, learned the hard way. Three claims I
wrote into prose or commit messages turned out to be wrong, each of which would
have read as plausible:

- proton counts in the notebook's pH commentary (said four; were two and ⅔),
- an acceptor-strength ordering that the printed numbers contradicted, and which
  was confounded anyway because the rows used different donors and pH,
- an equality check reported as failing when I had rounded the Faraday constant
  in the checking script.

Run the number before writing it down. For anything appearing in a notebook or a
figure, compute it independently rather than reusing the value under test.

Tests that parse rendered output back out — `tests/test_showwork.py` — exist for
this reason: they catch the narrative drifting from the arithmetic, which
recomputing the formula inside the test would not.

---

## Where the planned work is recorded

`README.md`, *Future work*, in three tiers by effort and dependency, with a
*Completed* table above them. **Item numbers are stable** — completed items keep
their number rather than being renumbered, because this file and the commit
messages refer to them by number. They are written as plain bullets with
literal `#N` labels for a reason: as an ordered list, Markdown renumbered them
from the first item and the rendered README showed different numbers than the
file, so a request for "#19" meant one thing to the reader and another to the
repo. Do not turn them back into an ordered list. Items 3, 5, 6, 7, 10 and 11 are done.

Two of the remaining entries deserve reading before touching anything nearby:

- **Item 1** records the argument *against* the Legendre-transformed standard
  state, with the reasoning, so it does not get relitigated. The short version:
  this library already matches the microbial bioenergetics convention, the two
  agree exactly for single-species reactants, and ionic strength is the larger
  discrepancy.
- **Item 2** was the one real correctness debt. Glucose and pyruvate are now
  traced through CHNOSZ's OBIGT to Amend & Plyasunov (2001) and Canovas &
  Shock (2016); glucose moved 4.7 kJ/mol in the process, which is what an
  untraced "commonly cited" value is worth. **Hydroxylamine is still
  outstanding** and is in neither pyGCC nor OBIGT; its provenance records
  where it was looked for. `Biomass(aq)` is unverified permanently by design.
  **OBIGT is now imported**, in `data/external/`, and is the place to look
  first for anything pyGCC lacks. But note what the import turned up: OBIGT and
  speq23 agree to the last digit on acetate and to better than 0.01 kJ/mol on
  78 of 103 shared species -- and disagree badly on the rest, methionine by
  181 kJ/mol. Convention-matched does not mean number-matched. Imports are
  consulted LAST for exactly this reason; do not promote one.

**The volt-equivalent convention for negative oxidation states is not a
convention.** This was written down as the blocker on Frost diagrams and it
dissolved on contact. Write each species' formation from the element,
`E + b H2O + c H+ + (-z) e- -> S`, take that reaction's free energy per mole
of the element with electrons at the SHE zero, and divide by the Faraday. A
hydride has a *positive* electron count in that reaction and comes out
negative on its own. Ammonium lands at -0.823 V against a textbook -0.82 and
sulfide at -0.289 against -0.288. No sign rule anywhere. The AsH3 number that
"looked wrong" was a data question: arsine is in none of our databases.

**The element reference cancels on Eh-pH and does not on Frost.** Every
species picks up the same -G(ref)/atoms per mole of element, so a predominance
boundary cannot move; a Frost diagram plots that value, so the reference *is*
the y-axis zero. `ELEMENT_REFERENCE` therefore uses standard states -- N2(g),
not N2(aq). Using dissolved N2 put every nitrogen point 0.094 V low, which is
how this was found. `reference_is_element` is False where no elemental form
exists (chromium and uranium metal are in none of our databases) and the
figure then says the heights are meaningless and the slopes are not.

**The basis electron count is an oxidation state only when no auxiliary
element is involved.** Pyrite's count against a sulfate basis is -12 per iron,
a real number about a real reaction and not iron's oxidation state -- it ran
`Fe(0) --+0.462 V--> pyrite` on the first iron ladder. `ladder_entries` now
refuses any species carrying an auxiliary. Siderite goes with it although its
carbonate carbon really is C(+IV) in both, because telling the two apart needs
an independent oxidation-state assignment and ours refuses metal sulfides,
which is the case in question. Nothing is lost: siderite is Fe(II) and Fe(2+)
holds that rung; the Eh-pH diagram keeps both.

**`resolve("Graphite")` raised, so `pourbaix_field("C")` had never worked.**
The comment in `species.yaml` asserting that "Sulfur(s) and Graphite already
cover" the elemental forms was half false -- graphite was in the backend and
never registered. Both graphite and diamond are registered now, graphite
canonical for a bare "C". Diamond comes out at +3.0 kJ/mol against a published
+2.9, which is a free check on the route.

**A species has to be available at every temperature or at none, on a grid.**
Manganite carries a single log K at 25 C, so `element_grid("Mn")` could not
build at all. A phase that appears and vanishes as a slider moves is a
different diagram each time, not the same diagram at new conditions, so it is
dropped from the whole grid and named on the figure. `element_series` grew
`skip_out_of_range` for this and it is OFF by default: losing a phase silently
is worse than the backend's error, which names the species and says what to do.

**A prepared series must set the conditions of any diagram built on it.**
Caught by a Latimer panel captioned "dissolved activity 1" while drawn at
1e-6. Temperature and activity are baked into the numbers and cannot be
restated by an argument; pH is the exception, being a coefficient applied on
lookup.

**Two implementations of the same equations will drift, so test them against
each other.** The exported interactive page rebuilds all three diagrams in
JavaScript from the decomposition. `tests/test_interactive_element.py` runs
the real exported script in node and compares: volt equivalents and Latimer
potentials to 1e-9, hulls identical, Eh-pH fields cell by cell. It skips where
node is absent rather than pretending to pass.

**A disproportionation needs no special support.** Donor and acceptor can name
the same element -- `donor: ["Sulfur(s)", "SO4--"]`, `acceptor: ["HS-",
"Sulfur(s)"]` -- and `Reaction.from_couples` balances it without knowing that
is what it is doing. It falls out of the couple algebra, which is the right
reason for it to work.

**The library and the Frost diagram agree on elemental sulfur, by different
routes.** The curated `sulfur_disproportionation` comes out at +6.7 kJ/mol e-
at pH 7 and unit activity, from balancing two half reactions and looking up
formation energies. The Frost diagram independently puts S(0) *on* the convex
hull at the same conditions, which is the same statement without a sign. Worth
keeping as a cross-check: they share the backend but nothing else.

**A zero activity means absent, and is handled by name rather than by
infinity.** `fixed={"S": ("SO4-2", 0)}` used to reach `rt * log(0)`, putting
every sulfide phase at `+inf`. The picture was right -- they lose everywhere --
but an infinity sitting in an energy array is a bug waiting for the first
caller who averages or interpolates one. Species needing an absent element are
now dropped with a reason, and the figure stops claiming to hold that element
fixed.

**Check which field actually replaces a removed one.** Taking the sulfide out
of the iron diagram, I wrote that "siderite has taken pyrite's place". Measured:
pyrite held 33% of the panel, and of that, 49% reverts to dissolved Fe(2+),
39% to iron metal below the water line, 10% to magnetite and **2% to siderite**.
The real result is better than the guess -- sulfide is a far stronger sink for
ferrous iron than carbonate is, which is why pyrite holds iron in marine
sediment and siderite is a freshwater mineral -- but only because it was
measured instead of asserted.

**Predominant is not stable, and a Frost hull must be built over the
predominant forms only.** With `predominant_only=False` the first version ran
the convex hull over every point, which put H3AsO4 on the hull at pH 7 and drew
a vertical hull segment down the As(V) column -- an acid dissociation rendered
as a redox step. Only one form of a state exists at a given pH, so the hull
compares one per state; the rest are minority forms, drawn as open grey markers
rather than red ones, and never reported as disproportionating. On the ordinary
one-form-per-state diagram nothing changes, which is why the bug survived until
someone asked to see every form at once.

**Nothing at the same oxidation state can have a potential between it and its
sibling.** No electrons move, so `E = dG/nF` divides by zero; `slope()` and
`potential()` both refuse. The gap is a free energy in kJ/mol -- for an acid
and its conjugate base, the protonation energy. Worth saying on a figure that
invites every gap to be read as a voltage.

**Check a claim about an ecosystem against the table before writing it.** The
nitrogen notebook first said DNRA was "the deeper fall" on the Frost curve. It
is not: at pH 7 N2 is the minimum, denitrification's slope is +0.729 V against
DNRA's +0.363, and denitrification pays -110 kJ/mol e- against -75. DNRA wins
in carbon-rich sediment because it consumes eight electrons per nitrate rather
than five -- a competition over what is limiting, not over yield. The ladder
ranks yield; organisms compete over the scarce thing.

**A disproportionation's per-electron energy depends on how it is written.**
Routed through CO2 (donor CH3OH -> CO2, acceptor CO2 -> CH4), methanol
disproportionation counts 24 e- for 4 CH3OH -> 3 CH4 + CO2. The CH3OH/CH4
couple counts the 6 the methyl chemistry actually moves. Same net reaction,
same energy per CH4 (-86.6 kJ/mol), per-electron values a factor of four
apart. Since 1 November 2026 (#30) the methanol, methylamine and DMS
entries use the methyl couple, so they count 2 e- per CH4, like methyl
reduction. On every ladder they moved up fourfold: in notebook 03's
porewater they left the energy-quantum band, and in 13's section 5 methanol
and methylamine top the ladder at every H2 level (DMS is behind methyl
reduction at 1e-3 bar). Neither notebook gives methylamine or DMS a
concentration, so both sit at 1 M; at methanol's 1 uM in 03, DMS would fall
back into the band. Whether to give them one is James's call. Formate stays through CO2, correctly, since
it is a two-electron donor. **Acetoclastic stays through CO2 (8 e- per
CH4), decided by James on 1 November.** It can be written at 2 e-
(donor acetate -> CO2 + CH3OH, acceptor CH3OH -> CH4; the methanol cancels
and the cross-check passes). But acetate feeds about a dozen curated
metabolisms, all counted at 8 per acetate, and at 2 it would outrank
acetotrophic sulfate reduction at 25 C, pH 7 (-5.57 against -5.08
kJ/mol e-), although sulfate reduction pays 3.6 times as much per acetate.
That would break `test_library`'s zonation test and the README's claim.
Instead its `ladder_note` puts a † and a footnote on every ladder, and
notebook 13 shows the 2 e- version as an aside. Compare methanogens per
CH4 when they are written differently.

**A multi-species side needs explicit proportions when they are not 1:1.**
`donor: [DMS, ["CO2(aq)", "HS-"]]` balances with one CO2 per HS- and fails
atom conservation on sulfur; DMS needs `[["CO2(aq)", 2], ["HS-", 1]]`.
`energy_table` reports it as a `problem` row rather than raising, so check
the table after adding an entry.

**The no-auxiliaries ladder rule now has one exception: a SMILES.**
`state_is_conventional` admits a species whose auxiliary atoms are, read off
its bonds by `atom_oxidation_states`, at the same state as in the basis
species. DMS and methanethiol against HS-, methylamine against NH4+. Against
the default sulfate basis DMS is still refused, and minerals have no SMILES,
so pyrite and siderite are refused exactly as before. Any failure in the
check refuses.

**Methylamine is written as methylammonium (#31, 1 November 2026).**
speq23 has only neutral `Methanamine(aq)`; CH3NH3+ and the di- and
trimethylamines with their cations come from OBIGT's joule rows (Robinson et
al. 2024), in `obigt_organic_aq_joule.csv`. Every HKF coefficient but z is
divided by 4.184 on import. The check that catches a missed one is the heat
capacity: -T d2G/dT2 at 25 C (h = 2 K) reproduces the `Cp_J` column to
0.5 J/mol/K, while G at 25 C would pass with c1, c2 or omega still in
joules. pKa from the database: methylamine 10.63 (it pairs Robinson's cation
with speq23's neutral amine, 0.07 kJ/mol off Robinson's own), dimethylamine
10.85, trimethylamine 9.78. Dimethylamine is 0.12 above the CRC's 10.73;
`test_speciation` allows 0.15 for it. Methylamine methanogenesis is now
-58.1 kJ/mol CH4 dissolved, -77.2 in the gas convention (Thauer: -75); the
neutral amine overstated it by 27.6. The cations needed SMILES (`C[NH3+]`
etc.) or the Frost diagram refuses them against NH4+. TMAO is still in no
database here.

**Graphite on a carbon Frost diagram puts the hull through C(0).** Every
organic substrate then "disproportionates to graphite", which is true and
biologically meaningless. Leaving graphite out of `species=` keeps it as the
zero of the y axis and makes the hull the CH4-HCO3- line, which is the one a
methanogen lives on. Notebook 13 does this, and checks the height of acetate
above that line against the balanced reaction (-14.8 vs -14.9 kJ/mol).

**A species the basis cannot decompose used to vanish from Frost and Latimer
diagrams.** `element_series` recorded it in `series.skipped`, but the
diagrams only reported `ladder_entries` exclusions, so methylamine without a
nitrogen basis simply was not there. Both now merge `series.skipped` into
`.excluded`, and both plots print every omission -- excluded species and,
on a Latimer diagram, the forms that lost their rung at this pH -- under the
axis with the reason. The note is an axis annotation rather than a
`figure.text` so `tight_layout` makes room for it; the Latimer half-reaction
block was moved the same way, since as a `figure.text` it ran into the
"overall" arc. On a Frost diagram the arbitrary-zero warning was the last
`figure.text`; since #34 (1 November 2026) it is a third paragraph of the
same annotation as the omissions and the unverified notice, so none of the
three can overlap another. When every species is skipped, `element_series`
now says why instead of "no usable species".

**The Frost key's grey squares are "other species at the same state", not
"other forms".** `predominant` is the lowest point at each oxidation state.
With acid-base pairs the rest are minority forms; with `species=` naming
distinct compounds (notebook 13's C(-II) column) they are not forms of one
another. Do not class them as "disproportionates" either: a higher polymorph
at the same state (ferrihydrite over goethite) converts to the lower one,
which is not a disproportionation.

**A slow suite may be the laptop, not the code.** On battery the CPU governor
drops to `powersave` and all cores sit near 0.8 GHz against a 5.2 GHz maximum;
the suite went from ~300 s to 713 s with no code change. Check
`grep MHz /proc/cpuinfo` and `/sys/class/power_supply/*/status` before
profiling anything. Profiling an otherwise idle, plugged-in machine found two
things worth all the rest: `test_shipped_species_agree_across_databases`
predicted all 900-odd GWB species and then kept the 76 shipped ones (now
filtered first, 259 s -> ~20 s), and notebook execution, of which 13 and 02
are the bulk.

**The energy quantum is per ion (#29, 10 December 2026, branch
`ai/claude/per-ion-floors`).** -20 kJ/mol is
Schink's cost of one H+ or Na+, so an organism's floor is one ion per
turnover of its own substrate. Every `reactions.yaml` entry now has
`turnover:` (rule in the file header: donor by default; acceptor when the
donor is H2; CH4 for every methanogen; acetate for acetogens). `library.turnovers`,
`ion_floor`, `energy_table` columns, `figures/floors.py`, ladder ticks,
`floors=` on the syntrophy figures, `turnover=` on the explorer; the band
is gone from all three. Recomputed: 02 propionate window (1.11 ions per CH4,
0.84 per propionate at the crossing; 0.95 each evenly; NO pressure pays both:
methanogen >1.76e-5, oxidiser <1.42e-5 bar); 02 sweep (exergonic >4.2e-6,
one ion >3.1e-5 bar); 07 (5.3e-6 STANDS per S0; per sulfate it would be
2.3e-3); 03 (sulfate reducers clear their ticks; only acetoclastic fails
among methanogens; DMS at 1 uM clears at 1.65); 13 (one-ion floors 7.5
decades apart, not 10.1; toy model charges the ion, 2.4 h not 3.4 h;
exercise supply 1e-5 -> 1e-4). The tower panel and light budget still use
-20 per reaction: README #40.

**"Not in the database" may mean "not in species.yaml".** Notebook 06
printed `N2H5+: SpeciesNotFoundError` for months; hydrazinium was in
`speq23.dat` (Shock et al. 1997) the whole time, and only the registry
lacked it. `N2H6++` is there too, still unregistered. Before calling a
species absent, grep pyGCC's `default_db/` and `data/external/`.

**Frost disproportionation is per mole of the element.** `Disproportionation`
was documented and printed as per mole of the *species*, which is the same
thing only when every form has one atom of the element. Hydrazinium printed
-84.5 "kJ/mol N2H5+" when it is -169; nitrite printed "0.4 N2" when it makes
0.2 (0.4 is the share of the nitrogen). The numbers were always per element,
like the diagram, and `sum(fractions) == 1` was already tested; the docs and
the string were wrong. Fixed in the label, not the numbers.

**A pH slider needs both forms of every acid-base pair.** Without NH3OH+
(pKa 5.96) and N2H4 (7.99), the nitrogen diagram drew the minority form at
each end of the scale and read it as the real one -- 0.35 V too high for
hydroxylamine at pH 0. Both are now in `supplemental_gibbs.yaml`, derived
from their partner plus 2.303RT pKa and marked unverified; their pKa tests in
`test_speciation.py` are circular by construction and say so. Being 25 C
only, any nitrogen figure carrying them has no temperature slider.

**Check a claim across the whole slider before writing it.** Notebook 06
said the three Frost results "hold at any pH". Two do. The third, "N2 is the
bottom of the curve", fails below pH 3.88, where ammonium is lowest -- the
textbook pH 0 diagram. Likewise the Dirammox first step is above O2/H2O at
every pH at unit activity, but by 114 mV in acid and only 17 mV (3 kJ/mol)
above pH 9.2, which is inside the hydroxylamine value's own uncertainty.

**The Latimer half-reaction strings had the Frost bug's twin.** The
docstring promised "a third of a magnetite per iron" and the code wrote
every species with coefficient one, so N2O -> N2, hematite -> magnetite and
Mn2O3 steps printed unbalanced while their potentials were right. Fixed, and
`test_latimer.py` now parses every printed step back and counts atoms and
charge -- the string is what a reader sees, so that is what gets checked.
Notebooks 08 and 09 were re-run for it, and their prose corrected: iron's
magnetite margin and manganese's hausmannite/bixbyite margins had been
quoted as "per mole" when they were per mole of metal (x3, x2 per mineral),
and 09 had compared them to the biological energy quantum, which is the
wrong ruler for an abiotic mineral; it now uses RT.

**NO and N2O come from OBIGT's inorganic table, two rows only.** Nothing
bundled with pyGCC carries either in solution; GWB has NO(g). The two SSW01
rows are in `data/external/obigt_inorganic_aq.csv`, renamed to `NO(aq)`,
`N2O(aq)`. NO(aq) minus NO(g) is 15.50 kJ/mol, the textbook solubility, and
that is tested. The rest of `inorganic_aq.csv` (686 rows, AsH3 among them)
is unaudited against speq23; do not import it wholesale without the
comparison the organic table got. Peroxide and the chlorine oxyanions are
registered (`H2O2(aq)`, `ClO4-` etc., all speq23) for later use; they are
not in notebook 06 by James's choice.

**The tower no longer has O2/H2O on top** (29 Oct 2026). ClO-/Cl-, NO/N2O,
N2O/N2 and NH2OH/NH4+ sit above it at pH 7; anything that assumed
`entries[-1]` is oxygen is wrong, and the potential axis is now sized from
the grid instead of fixed at -0.75 to +1.05 V. The two hydroxylamine
couples are refused off 25 C (no extrapolation is requested), so they drop
out of the 4 and 55 C frames; the page says so in a footnote. Thiosulfate
reductase (S2O3-2/HS- + SO3-2) is -0.456 V here against Thauer's -0.40,
which is his older thiosulfate formation energy, not a bug.
Three couples came from the course readings: SO3-2/S0 and SO4-2/S2O3-2
(Zhou et al. 2025, Table 1: reverse Dsr, Sox) and NO/NH2OH (Li et al.
2025, Fig. 2: hydroxylamine goes to NO, not straight to nitrite). Left out,
and why: polysulfide (SUPCRT has S2-2 to S5-2, but HSn- dominates near
pH 7 and the data are unaudited), APS (not in any database), DMSO (not in
any database; DMS is). Li's feammox and Mn-ammox also need Fe(OH)3/Fe2+
and MnO2/Mn2+, which are not S or N couples. (MnO2/Mn2+ was added later,
with Fe2+/Fe0, for the MicroDynamics list below.)

**The MicroDynamics half-reaction list** (a CSV James supplied, 29 Oct 2026)
is now covered: every row that is a half reaction maps to a tower couple,
except DMS/DMSO (DMSO is in no database). Its dG values track this library
at **pH 7.5** with aqueous gases (eQuilibrator's defaults), not pH 7. Five
rows disagree beyond that: H2S -> S0 (-270.8, should be about -58),
SO4-2 <-> S0 (sign reversed, magnitude off), CO2 <-> glucose (114.5 vs 84),
N2O -> N2 (-236 vs -247), and NO2- -> NO, which is the NO(g) value. NAD
came from OBIGT's organic table and phosphite from speq23; both needed only
registry lines. Glucose, like hydroxylamine, is 25 C only on the tower.

**+0.899 V for NH2OH/NH4+ is the NH4+ form.** With NH3 the same couple is
+0.832 V at pH 7. The arsenate trap again: name the species before quoting
the potential.

**An unrecognised `total_concentrations` key is silently ignored.** Only
acid-base families have totals (`speciation.default_families()`: sulfide,
sulfate, ammonia, nitrite, ...). Nitrate has none, so
`total_concentrations={"nitrate": 0.1}` matches nothing and nitrate stays
at unit activity, with no warning. Found on 10 December 2026 writing
notebook 14, when 25 uM and 100 mM nitrate gave identical energies. Use
`concentrations={"NO3-": ...}` for a species with no family.
`test_nitrate_sulfide_coupling.test_nitrate_concentration_is_applied`
guards the notebook; the library itself should probably warn (not done).

**Notebook 14 (nitrate-storing sulfur bacteria) compares DNRA with
denitrification per nitrate, not per electron.** With sulfide at the habitat
conditions (10 C, pH 7.5), denitrification pays 34 kJ/mol e- more per
electron, but the overall HS- -> SO4-- reactions tie per nitrate to 0.5 kJ
in 451, and within 3.2 % from pH 0 to 14. Stage 1 (HS- -> S0) separates
more: 11 to 22 kJ per nitrate in denitrification's favour at pH 7-8. The
vacuole's uptake cost, RT ln(100 mM / 25 uM) = 19.5 kJ at 10 C, comes back
exactly as extra drive; the notebook says the vacuole buys separation, not
energy. Its globule section: S0 keeps 77 % of the per-S energy (stage 2
-349 of -451 kJ); stopping at S0 costs 9 % per nitrate and stage 2 repays
3 %, summing exactly; a litre of S8 holds 387 mol e-, needing 97 L of
vacuole at 500 mM; S0 disproportionation is +10.1 kJ/mol S at standard
prime and -4 to -18 in the habitat (10 C, pH 7-8, 1 mM-10 uM sulfide).
Citations were checked on 10 December 2026 against abstracts and indexes
(web search, not full text). Corrections made then: McHatton's figure is
130-160 mM, not "over 100"; Thiomargarita's resuspension is Schulz's
*hypothesis*; Prokopenko's site is the Soledad basin, Mexico. Berg et al.
2014 (AEM 80:629) was confirmed by title, journal and pages only; the
author list was from memory. Prange 2002's S8 result was disputed on
method by George et al. 2002.

**`plot_half_reactions` prints standard values unless asked
(`at_conditions=True`, added 10 December 2026 for notebook 14's slides).**
Before that a reaction built for a sediment was drawn with E°′, E° and
ΔG°′ and nothing saying so. The tests in `TestHalfReactionsAtConditions`
parse the drawn numbers back out. Notebook 14's slide section writes eight
figures (a habitat ladder and three half-reaction slides, each standard and
in situ) to `figures_out/14_slides/`. Its sediment reaction,
ammonium oxidised by sulfate, is -47 kJ per 8 e- at standard conditions and
-1.2 in situ; water reducing nitrate is +349 / +323; the coupled reaction
-448 / -451. James and I agreed the slides pair what each habitat holds in
bulk: 1 nM sulfide with 25 uM nitrate in the bottom water is still -420 kJ,
so a dG cannot show scarcity, and the notebook says so.

**`figures_out/` is tracked since 10 December 2026** (James's call); it was
git-ignored before. It holds everything written there since September,
including older CLI and tower outputs and two 4.2 MB explorer pages, so a
file in it may predate the current code. Re-run the notebook or command
that made it before quoting one.

**DMSO is derived, and is the first anchored supplemental entry (10
December 2026, `ai/claude/dmso-ammonium`).** In no pyGCC database and not in
OBIGT; derived from Wood's (1981) +0.160 V on our DMS, so the E0' test is
circular and says so. A supplemental entry with `anchor:` is moved with its
anchor species away from its temperature (the reaction's free energy held)
and warns; entries without one are still refused, which
`test_unanchored_entries_are_still_refused` guards. The backend caches each
(species, T), so these warnings fire once per backend; tests that look for
them build a fresh `PygccBackend()`. Two more things it needed: a SMILES now
fixes a species' oxidation state where the formula rules refuse
(`balance._species_mean_state`), which is what lets `DMS`/`DMSO` and
`NH4+ + DMSO -> N2 + DMS` balance with no `key_element`; and NOSC, which
assumes S(-II), reads DMSO's carbons one unit high, declared in
`test_oxidation`. Notebook 14's new section compares the in-situ values with
James's estimates: the gap is mostly 1 mM ammonium, (2/3) RT ln 1000 =
10.8 kJ per 2 e-. One ion per NH4+ is -13.3 kJ per 2 e- (3 e- to N2). The
rest of that project is README #41.

**Most of #41 and all of #42 followed the same day.** Three things to know:

- *`anchor_dH_kJ_mol`.* Where the enthalpy of the anchoring reaction was
  measured (S8(s) -> S8(aq), Kamyshny 2009; COS dissolution, from Henry's
  law's 3500 K), the anchor follows van 't Hoff instead of holding dG fixed.
  The supplemental "dHf" alone is no use here: pyGCC's G is the apparent
  (Benson-Helgeson) one, so a formation enthalpy cannot be Gibbs-Helmholtzed
  onto it; a *reaction* enthalpy can. COS(aq)'s anchor has a negative
  coefficient (CO2 + H2S - H2O); that works.
- *Thermoddem is read for three phases only* (`backends/thermoddem.py`,
  `PHASES`): mackinawite, FeS(am), greigite, merged into `backend.minerals`
  without overriding GWB. It evaluates the `-analytic` fit on a fine grid
  and reuses `MineralEntry`, which gained a `source` field. Pyrite rebuilt
  this way is 0.75 kJ from speq23's: that is the route's error.
- *Sources that could not be read*: Wiley/FEBS (Wood 1981) and the Israeli
  CRIS pages (Kamyshny) sit behind Cloudflare bot checks, which must not be
  bypassed; the arXiv review with the polysulfide pKa values is a >10 MB PDF
  with no HTML. NIST-JANAF tables and henrys-law.org fetch fine. So HSn- is
  still missing, and DMSO, S8(aq), COS and marcasite stay `verified: false`.

`mt.species_table()` (`terms.py`) is the registry as a table; species.yaml
and supplemental entries take `oxidation_states:` by hand where there is no
SMILES (pyrite, thiosulfate, polysulfides, magnetite). The FeS sink's gain
over the HS- route is exactly minus the FeS dissolution dG, which a test pins.

**Per electron pair is the default basis (James, 11 December 2026;
`ai/claude/per-pair-default`).** Reactions were already built per 2 e-, but
the affinity ladder and the element-notebook tables (03, 05-12, 13's ladders,
14's DNRA table) showed per *electron*. Now:

- `plot_affinity_ladder` draws per `n_electrons` electrons, 2 by default;
  `n_electrons=1` is the per-electron ladder. The table still stores per
  electron and the ladder multiplies, so bar order never changes.
- `energy_table` gained `dG per 2 e- (kJ/mol)` and `floor per 2 e- (kJ/mol)`.
  The per-e- columns stay; tests and the ladder read them.
- The floor is still one ion per turnover (James chose this over a flat -20
  per 2 e-), converted to the axis: -5 per 2 e- for a methanogen, -40 for an
  iron oxidiser.
- Per substrate goes *beside* per 2 e- where the substrate is the point (05/06
  AOM per CH4, 06 DNRA per nitrate, 13 methane oxidation, 07 per S0).
  Per electron is added, not substituted, for near-equilibrium reactions (03's
  marginal-metabolism table, 07's disproportionations, 13's low-H2 ladders),
  iron (cytochromes, 08) and phototrophy (the photo notebooks print the
  per-electron gap as a fraction of one photon).
- 07's disproportionation sweep is now per 2 e- (x4/3 of per S0: 1.5 e- per
  S0) with a per-S0 right axis and both floors drawn: -26.7 per 2 e- for one
  ion per S0 (5.3e-6, the catalogue's choice, kept by James) and -6.7 for one
  per sulfate (2.3e-3).
- Correcting old claims on the way: 05 and 06 called sulfate-AOM "inside the
  biological energy quantum"; per CH4 it is -29.5 kJ/mol, about 1.5 ions. 13
  said the H2-consumer bars were "per 2 e-, which is per H2" while the ladder
  drew per e-; now true.

---

## Where this was left (10 December 2026)

**Branches.** On 10 December notebook 14 (`ai/claude/vacuolate-sulfur-bacteria`)
went to main and was pushed, and then the Output-widget hang fix
(`ai/claude/widget-output-hang`, worktree `.claude/worktrees/widget-output-hang`)
was merged. The fix was checked against main first; nothing there had
fixed the hang. Every local `ai/claude/*` branch is now merged. The branches and that
worktree are kept until James says to delete them. One branch name misleads:
`ai/claude/notebook-watchdog` holds notebook 13's interactive page and no
watchdog. Later on 10 December #29, #35, #36 and #37 were done on a chain
of branches cut from 7e6acc6 (`ai/claude/per-ion-floors`,
`element-figures`, `bjerrum`, `redox-cycles`), followed by the Bjerrum and
cycle sections in notebooks 05-12. At James's request ("check it in and
push") main was fast-forwarded to `ai/claude/redox-cycles` and pushed, and
then, at his request, the four feature branches were pushed too. His
notebook-14 re-run (timestamps and widget ids only) was reverted at his
request, so the working tree is clean.

**Working tree.** James re-ran notebook 14 in JupyterLab on 10 December
(09:18), which rewrote its `.ipynb` and the eight SVGs in
`figures_out/14_slides/`. Those changes are his and were left out of the #29
commit. #29 does not touch anything notebook 14 draws: its ladder slide is
its own plot, not `plot_affinity_ladder`.

**Open question for James:** neither notebook 03 nor 13 gives methylamine or
DMS a concentration, so both sit at 1 M on the ladders. At methanol's 1 uM
in 03, methylamine's bar matches methanol's (2.5 ions per CH4) and DMS
drops to 1.7 ions per CH4, still past its floor (this used to say "falls
into the band", which was the per-electron band). The prose says so;
whether to set real concentrations is his call.

**Open question for James (#29):** the turnover species for sulfur
disproportionation is S0, so notebook 07's 5.3e-6 stands. If he would rather
count one ion per *sulfate* made (where APS gives substrate-level ATP), the
threshold is 2.3e-3 and the `turnover:` line changes; 07 states both.

**Done on 1 November.** #33's watchdog, with `psutil` declared as a dev
dependency. **Done on 10 December.** Notebook 14 and `plot_half_reactions(...,
at_conditions=True)`; the cause of the notebook hangs (see the trap "nbclient
kernels hung because an Output widget captured a figure").

**Agreed order (1 November): corrections before new figures.**

1. **#30**, methyl electron accounting: **done 1 November**, see the trap
   "A disproportionation's per-electron energy depends on how it is
   written". Acetoclastic stays at 8 e- with a ladder footnote (James,
   1 November).
2. **#29**, per-ion floors: **done 10 December**, see the trap "The
   energy quantum is per ion". What the item asked for:
   The affinity ladder drew its band
   from 0 to -20 on a per-electron axis (`figures/ladder.py`), which is -40
   per 2 e-, so it is further off than the per-2 e- band elsewhere. Add a `turnover:` species to each curated
   metabolism in `reactions.yaml`, and move notebook 13's helpers
   (`turnovers`, `floors_for`, `draw_floors`, `draw_floors_plotly`, around
   line 680) into the library. Then **recompute, not reword**, these claims:
   - 02's propionate window ("neither partner is guaranteed one quantum").
     Per ion, the methanogen clears about 1.1 ions per CH4 and the
     propionate oxidiser gets only about 0.8 per propionate.
   - 02's H2 sweep.
   - 07's sulfur disproportionation ("inside the quantum until 5e-6"),
     which compares -20 against ΔG per mol S.
   - 13's section 5 floor plot and toy model.
   - The affinity ladders, as per-bar ticks.
3. **#31** (methylammonium): **done 1 November**, see "Methylamine is
   written as methylammonium". **#32** (attributions): **done 1 November**.
   The S organism was never named, so `syntrophic_ethanol_oxidation` now
   lists it and *Syntrophotalea* (formerly *Pelobacter*) *carbinolica*.
   Notebook 13 said neither partner could grow on ethanol alone; Reddy,
   Bryant & Wolin (1972) say the S organism grew poorly, inhibited by H2.
   Hoehler 2001 is about -10 kJ/mol CH4 for methanogens (and about -18 per
   sulfate for sulfate reducers). Jackson & McInerney 2002 is syntrophic
   cocultures stopping near dG' = 0 for the overall reaction, not a
   per-organism number. Feldewert 2020 (< 0.1 Pa H2), Cai 2018 and Leu 2020
   (both ISME J) checked out as cited. **#34** (figure-text collisions):
   **done 1 November**, see "The Frost key's grey squares".
4. Optionally, the other half of #33: run the notebooks in parallel.

**Then the figures from James's TODO**, with his answers of 1 November:

- **#35**: **done 10 December** on `ai/claude/element-figures` (cut from
  the #29 commit). `figures/element_pages.py` and `mthermo elements` write
  `figures_out/elements/<name>_{latimer,frost,pourbaix}.{svg,png}` and
  `<name>_interactive.html`, linked from `index.html`. Activities are each
  notebook's (C 1e-3, N and S 1e-5, Fe and Mn 1e-6). The nitrogen page
  drops hydroxylamine and hydrazine (25 C only); the static nitrogen files
  keep them. The Eh-pH fill is now rasterised (`rasterized=True`), which
  took those SVGs from 12 MB to under 100 kB. The pages bundle Plotly,
  4.5 MB each (22 MB for five), as every other page does; `webfrontend.md`
  7.1 suggests a CDN option first, which would break the offline promise
  on `index.html`. Left as is, James's call.
- **#36**: **done 10 December** on `ai/claude/bjerrum` (cut from #35).
  `figures/bjerrum.py`: `plot_bjerrum`, `bjerrum_families`,
  `bjerrum_curves`. A family is drawn when one member is on the element's
  Eh-pH species list (C: carbonate, acetate, formate; N: ammonia, nitrite,
  plus hydroxylamine and hydrazine with notebook 06's list; S: sulfide,
  sulfite, thiosulfate, sulfate; As: arsenate, arsenite). Fe and Mn have
  none and raise. Written into `figures_out/elements/` by
  `write_element_figures`. Later on 10 December, at James's request,
  every element notebook 05-12 got a "The acid-base forms" section after its
  Eh-pH diagram (Fe, Mn and U say why they have none) and 05-09 a "The
  cycle" section (static + `interactive_cycle`) before "Who lives on each
  step"; all eight were re-executed. Selenate, selenite and chromate
  families were added to `acid_base.yaml` for 11 and 12. **Selenite is a
  full pKa unit off the CRC Handbook** (7.29 against 8.32; 62 % vs 13 %
  SeO3-- at pH 7.5); recorded in notebook 11, README and
  `TestPkaValues.KNOWN_DISAGREEMENTS`, not corrected. Checked at James's request: his
  notebook-14 working-tree changes are only execution timestamps and widget
  ids (sources, text and all 12 images identical), so they stay unstaged.
- **#37**: **done 10 December** (static + ipywidgets) on
  `ai/claude/redox-cycles` (cut from #36). `figures/cycle.py`
  (`plot_redox_cycle`, `cycle_steps`, `interactive_cycle`), steps in
  `data/redox_cycles.yaml`. Layout: nodes on the centre line at their
  oxidation state (forms sharing a state stacked 0.42 apart about it);
  each step leaves its node sideways, runs a vertical lane (oxidative right
  and up, reductive left and down) and comes back; lanes packed shortest
  first. Labels: E (V, E0' by default, tower convention) and n e- of the
  half reaction as written. Checked against `reference_couples` to 1e-6 V.
  Hydroxylamine steps are skipped away from 25 C and named on the figure;
  NH2OH's unverified energy is footnoted. Not done: a standalone page (no
  kernel), left in README as "#37 (rest)". Arcs were tried first and
  dropped: labels sat on other arrows. Values at pH 7, 25 C: NO3-/NO2-
  +0.41, NO2-/NO +0.24, NO/N2O +1.29, N2O/N2 +1.31, N2/NH4+ -0.25 (3 e-
  per N), NO2-/NH4+ +0.35, NH2OH/NH4+ +0.90, NO/NH2OH +0.02; SO4/SO3
  -0.52, SO3/HS- -0.12, S0/HS- -0.27, SO3/S0 -0.04, SO4/S2O3 -0.23;
  CO2/CH4 -0.25, CO2/acetate -0.27, CO2/formate -0.39, CO2/methanol -0.37,
  methanol/CH4 +0.08; Fe3+/Fe2+ +0.77, goethite/Fe2+ -0.44; MnO2/Mn2+ +0.40.
- **#38**: gas-headspace partitioning, as future work. At fixed pH it needs
  nothing beyond this library: the total gas, headspace-to-water ratio, T
  and pH fix p in closed form. The formula and the worked CH4 and CO2
  numbers are in the README entry; recompute them if the data change. Once
  the gas sets the pH, it is PHREEQC's job.
- **#16 / PHREEQC**: not started. James has a separate PHREEQC speciation
  project. pyGCC's `write_database` can emit PHREEQC format from the same
  direct-access data (untested). If that works, PHREEQC results would no
  longer be a second dataset, which was `RESEARCH.md`'s objection to
  importing them.
- **#39**: the global Sankey diagram, parked because it needs sourced flux
  data.
- "Gas solubility" sliders mean partial-pressure sliders (James confirmed).

**Carried from the 29 October handoff, not re-checked:** the tower draws
each named species at every pH, so at the ends of the -1 to 14 slider some
couples are drawn for their minority form.

**README Future-work items still open from before:** #2, #8, #9, #12, #15,
#16 and #17, independent of each other. If asked to pick, #9
(two-dimensional contours) and #15 (uncertainty propagation) add the most;
#2 is blocked on hydroxylamine. Item numbers are literal `#N` bullets on
purpose; never make them an ordered list (see "Where the planned work is
recorded").

**Before timing anything, check the power state.** See the trap above:
on battery the suite runs 2.4x slower and it looks like a regression.

**Kernels:** James runs JupyterLab; never kill a kernel that is not yours.
Kill your own nbconvert and its kernel by PID only. The watchdog kills only
the kernel tree it started, by the pid nbclient gave it.

**Thiosulfate and its acid forms are on the default sulfur diagram** (3 Nov
2026, for notebook 07), with SO2(aq) for sulfite below pH 1.86. Adding them
moves no hull and no Eh-pH field anywhere the slider reaches; that is
tested, because the 1.7e-2 sulfur result lives on the hull. Notebook 07's
globule section compares step potentials at stated *totals* (sulfite and
thiosulfate families), and its claims are signs of differences pinned in
`TestSulfurOxidationSteps`. James's framing was "the step to S gains more
than later steps"; measured, it beats only the next step (S0 -> sulfite, by
38 mV at pH 7, and only below pH 7.8). Sulfite -> sulfate beats both, and
S0 -> sulfate as a whole beats HS- -> S0 above pH 4.6 -- the stored sulfur is
a reserve, not the poor remainder. Note also that sulfite
disproportionation's energy per S does not change with dilution once S0 is
off the hull: four dissolved sulfites make four dissolved products. HS2O3- is a declared
database disagreement (3.8 kJ/mol): speq23's pKa of 1.69 matches the
literature, GWB's implies 2.36.

**The best single demonstration in the notebooks** is still `07_sulfur`
(sulfur leaves the hull below ~1.7e-2 activity), now joined by 13's
toy competition: a methyl reducer pulls H2 below the hydrogenotroph's floor
in 2.4 h (one ion per turnover charged, #29) and the hydrogenotroph takes
nothing after that.

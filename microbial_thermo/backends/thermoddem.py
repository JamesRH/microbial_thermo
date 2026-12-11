"""Iron sulfides from the Thermoddem database bundled with pyGCC.

Neither the HKF database nor the GWB file carries the iron sulfides that
form first in sediments -- mackinawite, amorphous FeS and greigite.
Thermoddem (BRGM; Blanc et al. 2012, *Appl. Geochem.* 27, 2107-2116) does,
in PHREEQC format, as a dissolution reaction with a log K and an analytic
temperature function::

    Mackinawite
    FeS + 1.000H+ = 1.000Fe+2 + 1.000HS-
         log_k    -3.540
         -analytic -9.7649376E+2  -1.5351306E-1  5.3325155E+4  3.5339847E+2  -3.0749343E+6

with :math:`\\log K = A_1 + A_2 T + A_3/T + A_4 \\log_{10} T + A_5/T^2` (T in K).

The reader evaluates that function on a fine grid and returns the same
:class:`~.gwb.MineralEntry` the GWB reader does, so the formation energy is
derived the same way: from the log K and *this library's* basis species
(speq23), not Thermoddem's. The two databases' basis species differ by a kJ
or so, which is the error this route carries; the pyrite cross-check in the
tests measures it.

Only the phases named in :data:`PHASES` are read. A database holds thousands
of phases and every one added here becomes a name users can type.
"""

from __future__ import annotations

import os
import re

import numpy as np

from .gwb import MineralEntry

#: Thermoddem name -> the name this library uses for it.
PHASES = {"Mackinawite": "Mackinawite", "FeS(am)": "FeS(am)", "Greigite": "Greigite"}

#: Evaluation grid for the analytic function, inside its fitted range.
_GRID_C = np.array([0.01, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 40.0, 50.0, 60.0, 80.0, 100.0])

_CHARGE = re.compile(r"^(.*?)([+-])(\d*)$")


def default_thermoddem_path() -> str:
    """Path to the Thermoddem database bundled with pyGCC."""
    import pygcc

    return os.path.join(
        os.path.dirname(pygcc.__file__), "default_db", "PHREEQC_ThermoddemV1.10_15Dec2020.dat"
    )


def basis_name(phreeqc_name: str) -> str:
    """``Fe+2`` -> ``Fe++``, ``S2O3-2`` -> ``S2O3--``: the speq23 spelling."""
    match = _CHARGE.match(phreeqc_name)
    if not match or phreeqc_name in ("H2O",):
        return phreeqc_name
    body, sign, count = match.groups()
    return body + sign * int(count or 1)


def _side(text: str) -> list:
    """``1.000Fe+2 + 1.000HS-`` -> ``[(1.0, "Fe+2"), (1.0, "HS-")]``."""
    terms = []
    for term in re.split(r"\s\+\s", text.strip()):
        match = re.match(r"^\s*([0-9.]*)\s*(\S+)\s*$", term)
        coefficient = float(match.group(1)) if match.group(1) else 1.0
        terms.append((coefficient, match.group(2)))
    return terms


def analytic_log_k(coefficients, temperature_c):
    """PHREEQC's ``-analytic`` function, T in degrees Celsius."""
    a = list(coefficients) + [0.0] * (6 - len(coefficients))
    t = np.asarray(temperature_c, dtype=float) + 273.15
    return a[0] + a[1] * t + a[2] / t + a[3] * np.log10(t) + a[4] / t**2 + a[5] * t**2


def read_phase(lines, name: str) -> dict:
    """The reaction, log K and analytic coefficients of one phase."""
    starts = [i for i, line in enumerate(lines) if line.strip() == name and line[:1] not in " \t"]
    if not starts:
        raise KeyError(name)
    index = starts[0]
    left, right = lines[index + 1].split("=")
    phase = {"reactants": _side(left), "products": _side(right)}
    for line in lines[index + 2 : index + 8]:
        tokens = line.split("#")[0].split()
        if not tokens:
            break
        if tokens[0] == "log_k":
            phase["log_k"] = float(tokens[1])
        elif tokens[0] == "-analytic":
            phase["analytic"] = [float(v) for v in tokens[1:]]
    return phase


def load_thermoddem_minerals(path: str | None = None, phases=None) -> dict:
    """Read the named phases into :class:`MineralEntry` records."""
    path = path or default_thermoddem_path()
    with open(path, errors="ignore") as handle:
        lines = handle.read().splitlines()
    entries = {}
    for thermoddem_name, our_name in (phases or PHASES).items():
        phase = read_phase(lines, thermoddem_name)
        (_, formula), *other_reactants = phase["reactants"]
        stoichiometry = [(c, basis_name(s)) for c, s in phase["products"]]
        stoichiometry += [(-c, basis_name(s)) for c, s in other_reactants]
        entries[our_name] = MineralEntry(
            name=our_name,
            formula=formula,
            stoichiometry=tuple(stoichiometry),
            temperatures_c=_GRID_C,
            log_k=analytic_log_k(phase["analytic"], _GRID_C),
            source="Thermoddem V1.10 (log K route)",
        )
    return entries

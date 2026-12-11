"""The "species and terms" table: every registered species, where it comes from.

One row per species in the registry, with the names a user may type for it,
its phase, per-atom oxidation states, the source of its formation energy, the
temperatures it can be evaluated at, and whether that value is verified. The
web frontend shows it; it is also the quickest way to audit the registry.

Per-atom oxidation states come from, in order: states declared in
``species.yaml`` (minerals such as pyrite, where S is -I), the SMILES (by
electronegativity, see :func:`~microbial_thermo.oxidation.atom_oxidation_states`),
or the formula's conventional rules. Where none applies the cell is blank
rather than guessed.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction

import pandas as pd

from .exceptions import MicrobialThermoError
from .oxidation import (
    _SPECTATOR_STATES,
    format_oxidation_state,
    mean_oxidation_state,
    per_atom_states,
)
from .species import Species, default_registry

_LIBRARY_RANGE = "0.01–100 °C"


def _format_states(states) -> str:
    counts = Counter(states)
    return ", ".join(
        format_oxidation_state(Fraction(v)) + (f"(x{n})" if n > 1 else "")
        for v, n in sorted(counts.items())
    )


def _elements_to_show(species: Species) -> list[str]:
    elements = list(species.parsed.elements)
    shown = [e for e in elements if e not in ("H", "O")]
    return shown or elements


def oxidation_state_text(species: Species) -> str:
    """Per-atom states as ``"Fe +2; S -1(x2)"``, or "" when not determinable."""
    declared = dict(species.oxidation_states)
    parts = []
    for element in _elements_to_show(species):
        try:
            if element in declared:
                states = list(declared[element])
            elif species.smiles:
                states = per_atom_states(species.smiles, element)
            else:
                count = species.parsed.elements[element]
                mean = mean_oxidation_state(element, species.formula)
                if mean.denominator != 1:
                    parts.append(f"{element} {format_oxidation_state(mean)} (mean)")
                    continue
                states = [int(mean)] * int(count)
        except MicrobialThermoError:
            # Calcium in calcite: the formula rules cannot solve for it
            # (carbon has no conventional state), but its own is fixed.
            if element not in _SPECTATOR_STATES:
                return ""
            states = [_SPECTATOR_STATES[element]] * int(species.parsed.elements[element])
        parts.append(f"{element} {_format_states(states)}")
    return "; ".join(parts)


def _temperature_text(species: Species, backend) -> str:
    from .supplemental import supplemental_species

    name = species.backend
    entry = supplemental_species().get(name)
    if entry is not None:
        t0 = f"{entry.temperature_c:g} °C"
        if entry.anchor:
            partners = " + ".join(a for a, _ in entry.anchor)
            how = "van 't Hoff to" if entry.anchor_dH_kJ_mol is not None else "held to"
            return f"{t0} only; elsewhere {how} {partners} (warns)"
        if entry.delta_Hf_kJ_mol is not None:
            return f"{t0} only; van 't Hoff on request"
        return f"{t0} only"
    # Same dispatch order as the backend: an HKF entry wins over a GWB one
    # of the same name, and only a GWB-route value can be isothermal.
    in_hkf = name in getattr(backend, "species_dict", {})
    minerals = getattr(backend, "minerals", {})
    if not in_hkf and name in minerals and minerals[name].is_isothermal:
        return "25 °C only"
    return _LIBRARY_RANGE


def species_table(backend=None, registry=None) -> pd.DataFrame:
    """Every registered species, as a DataFrame indexed by backend name."""
    if backend is None:
        from . import get_backend

        backend = get_backend()
    from .supplemental import supplemental_species

    registry = registry or default_registry()
    rows = []
    for species in registry.all_species():
        try:
            record = backend.resolve(species.backend)
            source, verified = record.source, record.verified
        except MicrobialThermoError:
            source, verified = "not available from this backend", False
        hand_entered = supplemental_species().get(species.backend)
        if hand_entered is not None:
            # The one-sentence summary cuts "Amend, J. P." at "J."; the
            # table has room for the start of the real provenance.
            text = " ".join(hand_entered.provenance.split())
            source = "hand-entered: " + (text[:200] + "…" if len(text) > 200 else text)
        rows.append(
            {
                "name": species.backend,
                "formula": species.formula,
                "aliases": ", ".join(species.aliases),
                "phase": species.phase,
                "oxidation states": oxidation_state_text(species),
                "source": source,
                "temperatures": _temperature_text(species, backend),
                "verified": bool(verified),
            }
        )
    return pd.DataFrame(rows).set_index("name")

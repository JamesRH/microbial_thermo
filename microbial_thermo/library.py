r"""The curated library of microbial metabolisms.

A named catalogue of the reactions a course actually covers, so a student can
write ``library.reaction("anammox")`` instead of looking up which couples to
pair. It also gives the test suite a large corpus: every entry is balanced and
put through the two-path cross-check.

Nothing thermodynamic is stored here. Potentials and free energies are computed
from the backend at whatever conditions are asked for, so the catalogue stays
correct at any pH and temperature rather than being a table pinned to pH 7.

Each entry also names its **turnover** species, which sets its energy floor.
The biological energy quantum, about -20 kJ/mol, is Schink's (1997) cost of
pumping *one* ion, so an organism needs at least that much per turnover of
its own substrate, not per electron pair:

$$\Delta G_\text{floor} = \Delta G_\text{ion} \times \nu_\text{turnover}$$

where $\nu_\text{turnover}$ is the moles of the turnover species the reaction
moves as written. Per 2 e-, one ion per CH4 is -5 kJ/mol and one per ethanol
-10. :func:`turnovers` and :func:`ion_floor` compute it; ``reactions.yaml``
says how the turnover species was chosen.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import lru_cache
from importlib import resources

import yaml

from .conditions import Conditions
from .exceptions import MicrobialThermoError
from .units import DEFAULT_BIOLOGICAL_ENERGY_QUANTUM, KJ_PER_MOL_STR, as_magnitude

_DATA_FILE = "reactions.yaml"


@dataclass(frozen=True)
class Metabolism:
    """One named metabolism: a donor couple, an acceptor couple, and context."""

    name: str
    label: str
    group: str
    donor: tuple
    acceptor: tuple
    key_element: str | None = None
    organisms: str = ""
    note: str = ""
    #: Footnote for an affinity ladder that draws this entry; empty for none.
    ladder_note: str = ""
    #: The species one mole of which is one turnover of the organism's
    #: catabolism; one ion per turnover is the organism's energy floor.
    turnover: str = ""

    def build(
        self,
        conditions: Conditions | None = None,
        backend=None,
        n_electrons: int = 2,
        normalize_to=None,
    ):
        """Construct the :class:`~microbial_thermo.reaction.Reaction`."""
        from .reaction import Couple, Reaction

        donor = Couple.make(self.donor[0], self.donor[1], self._key_element_for(self.donor))
        acceptor = Couple.make(
            self.acceptor[0], self.acceptor[1], self._key_element_for(self.acceptor)
        )
        return Reaction.from_couples(
            donor=donor,
            acceptor=acceptor,
            conditions=conditions,
            backend=backend,
            n_electrons=n_electrons,
            normalize_to=normalize_to,
        )

    def turnovers(self, reaction) -> float:
        """Moles of this entry's turnover species ``reaction`` moves as written."""
        if not self.turnover:
            raise MicrobialThermoError(f"metabolism {self.name!r} names no turnover species")
        return turnovers(reaction, self.turnover)

    def ion_floor(self, reaction, energy_per_ion=None) -> float:
        """One ion per turnover, in kJ/mol of ``reaction`` as written."""
        return ion_floor(reaction, self.turnover, energy_per_ion)

    def _key_element_for(self, couple) -> str | None:
        """Apply ``key_element`` only to the couple it actually describes.

        A metabolism usually needs the hint for just one of its two couples --
        carbon, for an organic donor driving an inorganic acceptor. Passing it
        to the other couple would assert an element that is not in it.
        """
        if self.key_element is None:
            return None
        from .balance import normalize_side

        # A side may name several species, so normalise before asking whether
        # the element is present throughout.
        in_both = all(
            any(self.key_element in species.parsed.elements for species, _ in normalize_side(side))
            for side in couple
        )
        return self.key_element if in_both else None

    def __str__(self) -> str:
        return f"{self.name} ({self.label})"


@dataclass
class MetabolismLibrary:
    """Lookup over the curated metabolisms."""

    entries: tuple = field(default_factory=tuple)

    def __iter__(self):
        return iter(self.entries)

    def __len__(self) -> int:
        return len(self.entries)

    def __contains__(self, name: str) -> bool:
        return any(e.name == name for e in self.entries)

    def get(self, name: str) -> Metabolism:
        for entry in self.entries:
            if entry.name == name:
                return entry
        import difflib

        suggestions = difflib.get_close_matches(
            name, [e.name for e in self.entries], n=3, cutoff=0.4
        )
        message = f"no metabolism called {name!r}"
        if suggestions:
            message += f"; did you mean: {', '.join(suggestions)}?"
        raise MicrobialThermoError(message)

    def groups(self) -> list[str]:
        seen: list[str] = []
        for entry in self.entries:
            if entry.group not in seen:
                seen.append(entry.group)
        return seen

    def in_group(self, group: str) -> list[Metabolism]:
        return [e for e in self.entries if e.group == group]

    def names(self) -> list[str]:
        return [e.name for e in self.entries]


@lru_cache(maxsize=1)
def default_library() -> MetabolismLibrary:
    """The catalogue shipped with the package."""
    text = resources.files("microbial_thermo.data").joinpath(_DATA_FILE).read_text()
    document = yaml.safe_load(text)
    entries = tuple(
        Metabolism(
            name=item["name"],
            label=item.get("label", item["name"]),
            group=item.get("group", "other"),
            donor=tuple(item["donor"]),
            acceptor=tuple(item["acceptor"]),
            key_element=item.get("key_element"),
            organisms=item.get("organisms", ""),
            note=item.get("note", ""),
            ladder_note=item.get("ladder_note", ""),
            turnover=item.get("turnover", ""),
        )
        for item in document["metabolisms"]
    )
    return MetabolismLibrary(entries=entries)


def metabolism(name: str) -> Metabolism:
    """Look up one metabolism by name."""
    return default_library().get(name)


def reaction(
    name: str,
    conditions: Conditions | None = None,
    backend=None,
    n_electrons: int = 2,
    normalize_to=None,
):
    """Build a named metabolism straight into a reaction."""
    return (
        default_library()
        .get(name)
        .build(
            conditions=conditions,
            backend=backend,
            n_electrons=n_electrons,
            normalize_to=normalize_to,
        )
    )


def turnovers(reaction, species) -> float:
    """Moles of ``species`` that ``reaction`` moves, as written (always >= 0).

    ``species`` is any name the registry resolves ("methane", "Methane(aq)").
    Raises if the reaction does not contain it, rather than returning zero:
    a floor of zero would silently pass every reaction.
    """
    from .species import resolve

    backend = resolve(species).backend
    for participant, coefficient in reaction.coefficients.items():
        if participant.backend == backend:
            return abs(float(coefficient))
    raise MicrobialThermoError(f"{species!r} ({backend}) takes no part in {reaction.format()}")


def ion_floor(reaction, species, energy_per_ion=None) -> float:
    """The energy floor of one ion per turnover of ``species``, in kJ/mol of
    ``reaction`` as written.

    ``energy_per_ion`` defaults to the biological energy quantum, -20 kJ/mol
    (Schink 1997). A reaction moving a quarter of a CH4 per 2 e- gets a floor
    of -5: a quarter of a CH4 cannot pump a quarter of an ion, so the cell
    must turn over four of these to pump one.
    """
    per_ion = as_magnitude(energy_per_ion or DEFAULT_BIOLOGICAL_ENERGY_QUANTUM, KJ_PER_MOL_STR)
    return per_ion * turnovers(reaction, species)


def energy_table(
    conditions: Conditions | None = None,
    backend=None,
    n_electrons: int = 2,
    group: str | None = None,
    sort: bool = True,
):
    """Free energies of every curated metabolism, as a pandas DataFrame.

    Normalised per the given electron count so the rows are comparable. This is
    the data behind an affinity ladder: at one measured condition it shows which
    metabolisms pay and which do not.

    Entries that cannot be evaluated under these conditions -- an isothermal
    mineral away from 25 C, say -- are reported with NaN rather than dropped, so
    the omission is visible.

    Besides the energies, each row carries the entry's ``turnover`` species,
    ``dG per turnover (kJ/mol)``, ``ions per turnover`` (that energy over one
    ion's -20 kJ/mol, so 1.0 is exactly the floor and anything below it does
    not pay for one ion) and ``floor per e- (kJ/mol)``, the same floor per
    electron. ``dG per 2 e- (kJ/mol)`` and ``floor per 2 e- (kJ/mol)`` are the
    same two numbers per electron pair, the basis the notebooks and the
    affinity ladder use by default.
    """
    import pandas as pd

    library = default_library()
    entries = library.in_group(group) if group else list(library)

    rows = []
    for entry in entries:
        record = {
            "name": entry.name,
            "label": entry.label,
            "group": entry.group,
            "dG (kJ/mol)": float("nan"),
            "dG per e- (kJ/mol)": float("nan"),
            "dG per 2 e- (kJ/mol)": float("nan"),
            "dE (V)": float("nan"),
            "reaction": "",
            "problem": "",
            "ladder note": entry.ladder_note,
            "turnover": entry.turnover,
            "dG per turnover (kJ/mol)": float("nan"),
            "ions per turnover": float("nan"),
            "floor per e- (kJ/mol)": float("nan"),
            "floor per 2 e- (kJ/mol)": float("nan"),
        }
        try:
            built = entry.build(conditions, backend, n_electrons=n_electrons)
            record["dG (kJ/mol)"] = built.delta_G.magnitude
            record["dG per e- (kJ/mol)"] = built.delta_G_per_electron.magnitude
            record["dG per 2 e- (kJ/mol)"] = 2.0 * record["dG per e- (kJ/mol)"]
            record["dE (V)"] = built.delta_E.to("V").magnitude
            record["reaction"] = built.format()
            per_ion = as_magnitude(DEFAULT_BIOLOGICAL_ENERGY_QUANTUM, KJ_PER_MOL_STR)
            moved = entry.turnovers(built)
            record["dG per turnover (kJ/mol)"] = built.delta_G.magnitude / moved
            record["ions per turnover"] = record["dG per turnover (kJ/mol)"] / per_ion
            record["floor per e- (kJ/mol)"] = per_ion * moved / float(built.n_electrons)
            record["floor per 2 e- (kJ/mol)"] = 2.0 * record["floor per e- (kJ/mol)"]
        except Exception as exc:
            record["problem"] = f"{type(exc).__name__}: {exc}"
        rows.append(record)

    frame = pd.DataFrame(rows)
    if sort:
        frame = frame.sort_values("dG per e- (kJ/mol)", na_position="last")
    return frame.reset_index(drop=True)

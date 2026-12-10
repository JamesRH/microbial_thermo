"""Static files and a standalone page for each element of the redox cycles.

One call writes, for an element, the static diagrams as SVG and PNG
(Latimer, Frost, Eh-pH, the redox cycle and, where the element has acid-base
families, the Bjerrum plot) and the interactive page with sliders that keeps
working with no Python behind it. :data:`CYCLE_ELEMENTS` holds the settings
for carbon, nitrogen, sulfur, iron and manganese, taken from the element
notebooks (05-09) so the files show what those notebooks teach.

Nothing new is computed here: every figure is an existing call.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

#: Where the files go unless told otherwise. ``figures_out/`` is tracked in git.
DEFAULT_DIRECTORY = Path("figures_out") / "elements"


@dataclass(frozen=True)
class ElementPage:
    """How one element is drawn."""

    element: str
    name: str
    #: log10 of the dissolved activity for the static Frost and Latimer
    #: diagrams, and the page's starting slider position.
    log_activity: float
    #: Species for the interactive page, or None for the element's defaults.
    #: A species with data at 25 C only must be left out, or the page could
    #: not offer a temperature slider.
    page_species: tuple | None = None
    #: Species for the static 25 C diagrams, or None for the defaults.
    static_species: tuple | None = None


#: Notebook 06's nitrogen forms. The last four have data at 25 C only.
_NITROGEN = (
    "N2(aq)",
    "NO3-",
    "NO2-",
    "HNO2(aq)",
    "NO(aq)",
    "N2O(aq)",
    "NH4+",
    "NH3(aq)",
    "NH3OH+",
    "NH2OH(aq)",
    "N2H5+",
    "N2H4(aq)",
)

#: The five cycle elements, with the activities their notebooks use.
CYCLE_ELEMENTS = {
    "C": ElementPage("C", "carbon", -3.0),
    # Hydroxylamine and hydrazine exist at 25 C only, so the page uses the
    # temperature-capable part of notebook 06's list; the static files keep them.
    "N": ElementPage("N", "nitrogen", -5.0, page_species=_NITROGEN[:8], static_species=_NITROGEN),
    "S": ElementPage("S", "sulfur", -5.0),
    "Fe": ElementPage("Fe", "iron", -6.0),
    "Mn": ElementPage("Mn", "manganese", -6.0),
}


def write_element_figures(
    element: str,
    directory: str | Path = DEFAULT_DIRECTORY,
    pH: float = 7.0,
    log_activity: float | None = None,
    formats=("svg", "png"),
    dpi: int = 200,
    page: bool = True,
) -> list[Path]:
    """Write the static Latimer, Frost and Eh-pH diagrams and the page.

    The static diagrams are at 25 C and ``pH`` (the Eh-pH diagram spans pH
    0-14), at the dissolved activity ``10**log_activity``, which defaults to
    the element's entry in :data:`CYCLE_ELEMENTS`. Files are named
    ``<name>_latimer``, ``<name>_frost``, ``<name>_pourbaix``,
    ``<name>_bjerrum`` (C, N and S only), ``<name>_cycle`` and
    ``<name>_interactive.html``. Returns the paths written.
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from ..conditions import Conditions
    from .bjerrum import bjerrum_families, plot_bjerrum
    from .cycle import CYCLES, plot_redox_cycle
    from .frost import plot_frost
    from .interactive_element import plot_interactive_element
    from .latimer import plot_latimer
    from .pourbaix import plot_pourbaix

    settings = CYCLE_ELEMENTS.get(element) or ElementPage(element, element.lower(), -6.0)
    log_activity = settings.log_activity if log_activity is None else log_activity
    activity = 10.0**log_activity
    species = list(settings.static_species) if settings.static_species else None
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    base = directory / settings.name

    written = []
    drawers = (
        (
            "latimer",
            lambda save: plot_latimer(
                element,
                species=species,
                pH=pH,
                activity=activity,
                save=save,
                formats=formats,
                dpi=dpi,
            ),
        ),
        (
            "frost",
            lambda save: plot_frost(
                element,
                species=species,
                pH=pH,
                activity=activity,
                annotate_slopes=True,
                save=save,
                formats=formats,
                dpi=dpi,
            ),
        ),
        (
            "pourbaix",
            lambda save: plot_pourbaix(
                element,
                species=species,
                activity=activity,
                save=save,
                formats=formats,
                dpi=dpi,
            ),
        ),
    )
    # The Bjerrum plot (#36) only where the element has an acid-base family
    # on its Eh-pH diagram: carbon, nitrogen and sulfur, not iron or manganese.
    if bjerrum_families(element, species):
        drawers += (
            (
                "bjerrum",
                lambda save: plot_bjerrum(
                    element, species=species, save=save, formats=formats, dpi=dpi
                ),
            ),
        )
    # The redox-cycle diagram (#37), at 25 C and pH, E0' as on the tower.
    if settings.name in CYCLES:
        drawers += (
            (
                "cycle",
                lambda save: plot_redox_cycle(
                    settings.name, Conditions(pH=pH), save=save, formats=formats, dpi=dpi
                ),
            ),
        )
    for kind, draw in drawers:
        target = base.with_name(f"{settings.name}_{kind}")
        draw(target)
        plt.close("all")
        written += [target.with_suffix(f".{suffix}") for suffix in formats]

    if page:
        target = base.with_name(f"{settings.name}_interactive")
        plot_interactive_element(
            element,
            species=list(settings.page_species) if settings.page_species else None,
            initial_ph=pH,
            initial_log_activity=log_activity,
            save_html=target,
            title=f"{settings.name.capitalize()}: Latimer, Frost and Eh–pH diagrams",
        )
        written.append(target.with_suffix(".html"))
    return written


def write_cycle_figures(directory: str | Path = DEFAULT_DIRECTORY, elements=None, **kwargs):
    """:func:`write_element_figures` for each cycle element; returns every path."""
    written = []
    for element in elements or CYCLE_ELEMENTS:
        written += write_element_figures(element, directory, **kwargs)
    return written

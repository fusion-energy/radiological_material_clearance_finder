"""Getting an inventory out of OpenMC without depending on it.

OpenMC is never imported here: these functions only call methods on the OpenMC
objects they are handed, so installing this package pulls in nothing, and
everything else works with no OpenMC present.
"""
from __future__ import annotations

import operator

from .material import Material

__all__ = ["from_openmc_material", "from_depletion_results"]


def from_openmc_material(openmc_material, *, decay_data=None) -> Material:
    """Convert an ``openmc.Material`` into a `Material`.

    Reads the atom densities in atoms per barn-cm, which fixes the mass density
    too, so the result supports both the Bq/g and the Ci/m3 limit sets.

    Args:
        openmc_material: An ``openmc.Material``. Its nuclides must be expanded,
            which ``get_nuclide_atom_densities`` does.
        decay_data: Half-life and mass tables to use instead of the defaults.

    Returns:
        The equivalent `Material`, carrying the OpenMC material's name
        and volume where it has them.
    """
    densities = openmc_material.get_nuclide_atom_densities()
    return Material.from_atom_densities(
        {name: float(value) for name, value in densities.items()},
        volume=getattr(openmc_material, "volume", None),
        name=getattr(openmc_material, "name", "") or "",
        decay_data=decay_data,
    )


def _is_on(source_rate) -> bool:
    """Whether a step's source rate is anything other than zero."""
    if source_rate is None:
        return False
    try:
        return float(source_rate) != 0.0
    except TypeError:
        # Older results files hold one rate per stage of the integrator.
        return any(float(rate) != 0.0 for rate in source_rate)


def _first_cooling_step(results) -> int:
    """Index of the result at which the source is switched off for good.

    Each result records the source rate of the step that follows it, and the
    last result repeats the rate of the step before it, so it is not consulted.
    """
    count = len(results)
    start = 0
    for step in range(count - 1):
        if _is_on(results[step].source_rate):
            start = step + 1
    if count > 1 and start == count - 1:
        raise ValueError(
            "the depletion ends with the source still on, so the results hold no "
            "cooling steps to build a cooling series from. Add steps with a source "
            "rate of zero to the depletion, or pass cooling_start=0 to take the whole "
            "history as it is."
        )
    return start


def from_depletion_results(
    results, material_id, *, cooling_start=None, decay_data=None
) -> dict[float, Material]:
    """Build a cooling time series from an OpenMC depletion results file.

    The result is in the form
    `time_to_clear`
    expects, so a depletion can be taken straight through to a clearance date.

    A depletion normally irradiates before it cools, and the irradiation is not
    part of a cooling curve: the unirradiated material at the first step has an
    index of zero, which would read as clearing at once. So by default the
    series starts where the source is switched off for the last time, and that
    moment is its time zero.

    Every nuclide the depletion tracked is carried across, including those with
    no neutron cross sections, which ``Results.export_to_materials`` leaves out.
    Nothing is read from the working directory. Needs OpenMC 0.13.2 or newer.

    Args:
        results: An ``openmc.deplete.Results`` object.
        material_id: The depleted material's id, as a string or int.
        cooling_start: Index of the result that cooling starts from, which
            becomes time zero of the series. Defaults to the result after the
            last step with a non-zero source rate, or the first result if the
            source was never on. Pass 0 to take the whole history, timed from
            the start of the results.
        decay_data: Half-life and mass tables to use instead of the defaults.

    Returns:
        Cooling time in seconds, counted from ``cooling_start``, to the material
        at that time.

    Raises:
        KeyError: If the material is not in the results.
        ValueError: If the depletion ends with the source still on, so there is
            nothing after the irradiation, ``cooling_start`` is not the index
            of a result, or the results are empty.
    """
    count = len(results)
    if count == 0:
        raise ValueError("the depletion results are empty, so there is no result to start from")
    if cooling_start is None:
        cooling_start = _first_cooling_step(results)
    else:
        # Anything that is an index, such as a numpy integer, but not a bool,
        # which is an int to Python and never meant as one here.
        try:
            if isinstance(cooling_start, bool):
                raise TypeError
            cooling_start = operator.index(cooling_start)
        except TypeError:
            raise ValueError(
                f"cooling_start must be an integer index, got {cooling_start!r}"
            ) from None
    if not 0 <= cooling_start < count:
        raise ValueError(
            f"cooling_start {cooling_start} is not the index of one of the {count} results"
        )

    times = results.get_times(time_units="s")
    origin = float(times[cooling_start])
    series: dict[float, Material] = {}
    for step in range(cooling_start, count):
        try:
            found = results[step].get_material(str(material_id))
        except KeyError:
            raise KeyError(
                f"material {material_id!r} is not in the depletion results at step {step}"
            ) from None
        series[float(times[step]) - origin] = from_openmc_material(
            found, decay_data=decay_data
        )
    return series

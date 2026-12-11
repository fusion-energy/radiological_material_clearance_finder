"""The OpenMC entry points, against stand-ins that need no OpenMC.

`from_depletion_results` only calls ``len``, indexing, ``get_times`` and each
step's ``source_rate`` and ``get_material``, so the logic that decides where a
cooling series starts can be tested here on every run. The same function against
a real ``openmc.deplete.Results`` is in ``test_openmc_depletion.py``.
"""
import math
import warnings

import pytest

from radiological_material_clearance_finder import (
    DecayData,
    IngrowthError,
    index_series,
    time_to_clear,
)
from radiological_material_clearance_finder.decay import half_life
from radiological_material_clearance_finder.openmc_interop import (
    from_depletion_results,
    from_openmc_material,
)

YEAR = 365.25 * 86400
ROUTE = "UK_EPR16_out_of_scope"


class FakeMaterial:
    """What `from_openmc_material` reads from an ``openmc.Material``."""

    def __init__(self, densities, volume=None, name=""):
        self._densities = densities
        self.volume = volume
        self.name = name

    def get_nuclide_atom_densities(self):
        return dict(self._densities)


class FakeStep:
    """One ``openmc.deplete.StepResult``: a time, a source rate and materials."""

    def __init__(self, time, source_rate, materials):
        self.time = (time, time)
        self.source_rate = source_rate
        self._materials = materials

    def get_material(self, mat_id):
        assert isinstance(mat_id, str), "OpenMC keys materials by string id"
        try:
            return FakeMaterial(self._materials[mat_id], volume=10.0, name="steel")
        except KeyError:
            raise KeyError(f"mat_id {mat_id} not found in StepResult") from None


class FakeResults(list):
    def get_times(self, time_units="d"):
        assert time_units == "s"
        return [step.time[0] for step in self]

    def export_to_materials(self, *args, **kwargs):
        raise AssertionError(
            "export_to_materials drops nuclides without neutron data and reads "
            "materials.xml from the working directory"
        )


def depletion(cobalt_at_shutdown=1e-15, irradiation=(1.0, 1.0), cooling_years=(5, 15, 45)):
    """Two irradiation steps that build up Co-60, then cooling steps."""
    steps = []
    time = 0.0
    built = [0.0, cobalt_at_shutdown / 2][: len(irradiation)]
    for rate, cobalt in zip(irradiation, built):
        steps.append(FakeStep(time, rate, {"7": {"Fe56": 0.084, "Co60": cobalt}}))
        time += YEAR
    shutdown = time
    for years in (0, *cooling_years):
        time = shutdown + years * YEAR
        cobalt = cobalt_at_shutdown * 0.5 ** (years * YEAR / half_life("Co60"))
        steps.append(FakeStep(time, 0.0, {"7": {"Fe56": 0.084, "Co60": cobalt}}))
    return FakeResults(steps)


def test_from_openmc_material_carries_name_volume_and_density():
    material = from_openmc_material(FakeMaterial({"Fe56": 0.084, "Co60": 1e-12}, 3.0, "steel"))
    assert (material.name, material.volume) == ("steel", 3.0)
    assert material.nuclides == ("Co60", "Fe56")
    assert material.density == pytest.approx(7.8, rel=0.01)


def test_from_openmc_material_tolerates_no_name_or_volume():
    class Bare:
        def get_nuclide_atom_densities(self):
            return {"Fe56": 0.084, "Co60": 1e-12}

    material = from_openmc_material(Bare())
    assert (material.name, material.volume) == ("", None)


def test_the_series_starts_when_the_source_is_switched_off():
    series = from_depletion_results(depletion(), 7)
    assert list(series) == pytest.approx([0.0, 5 * YEAR, 15 * YEAR, 45 * YEAR])
    activities = [m.specific_activity() for m in series.values()]
    assert activities == sorted(activities, reverse=True)
    assert all(m.volume == 10.0 and m.name == "steel" for m in series.values())


def test_a_depletion_goes_straight_to_a_clearance_time():
    """The documented flow: no IngrowthError, and not "clears at time zero"."""
    series = from_depletion_results(depletion(), "7")
    indexes = index_series(series, ROUTE)
    start = indexes[0.0]
    assert start > 1
    expected = half_life("Co60") * math.log2(start)
    assert 0 < expected < 45 * YEAR
    assert time_to_clear(series, ROUTE) == pytest.approx(expected, rel=1e-6)


def test_the_whole_history_is_available_and_is_not_a_cooling_curve():
    results = depletion()
    series = from_depletion_results(results, 7, cooling_start=0)
    assert list(series) == pytest.approx(results.get_times("s"))
    # The unirradiated material clears, then the irradiation takes it back up,
    # which is exactly why the default leaves the irradiation out.
    with pytest.raises(IngrowthError):
        time_to_clear(series, ROUTE)


def test_cooling_start_picks_any_result():
    results = depletion()
    series = from_depletion_results(results, 7, cooling_start=3)
    assert list(series) == pytest.approx([0.0, 10 * YEAR, 40 * YEAR])
    last = from_depletion_results(results, 7, cooling_start=len(results) - 1)
    assert list(last) == [0.0]


def test_the_last_irradiation_decides_not_the_first_pause():
    """A shutdown between two irradiations is not where cooling starts."""
    steps = [
        FakeStep(0.0, 1.0, {"1": {"Fe56": 0.084}}),
        FakeStep(1 * YEAR, 0.0, {"1": {"Fe56": 0.084, "Co60": 1e-12}}),
        FakeStep(2 * YEAR, 2.0, {"1": {"Fe56": 0.084, "Co60": 9e-13}}),
        FakeStep(3 * YEAR, 0.0, {"1": {"Fe56": 0.084, "Co60": 2e-12}}),
        FakeStep(4 * YEAR, 0.0, {"1": {"Fe56": 0.084, "Co60": 1.7e-12}}),
        # The last result repeats the previous step's rate, whatever it was.
        FakeStep(9 * YEAR, 0.0, {"1": {"Fe56": 0.084, "Co60": 9e-13}}),
    ]
    series = from_depletion_results(FakeResults(steps), 1)
    assert list(series) == pytest.approx([0.0, 1 * YEAR, 6 * YEAR])


def test_a_decay_only_calculation_is_taken_whole():
    results = depletion(irradiation=())
    assert list(from_depletion_results(results, 7)) == pytest.approx(
        [0.0, 5 * YEAR, 15 * YEAR, 45 * YEAR]
    )


def test_per_stage_source_rates_are_read():
    """Older results files hold one rate per integrator stage."""
    steps = [
        FakeStep(0.0, [1.0, 1.0], {"1": {"Fe56": 0.084}}),
        FakeStep(YEAR, [0.0, 0.0], {"1": {"Fe56": 0.084, "Co60": 1e-12}}),
        FakeStep(2 * YEAR, [0.0, 0.0], {"1": {"Fe56": 0.084, "Co60": 9e-13}}),
    ]
    assert list(from_depletion_results(FakeResults(steps), 1)) == pytest.approx([0.0, YEAR])


def test_a_depletion_with_no_cooling_says_so():
    steps = [
        FakeStep(0.0, 1.0, {"1": {"Fe56": 0.084}}),
        FakeStep(YEAR, 1.0, {"1": {"Fe56": 0.084, "Co60": 1e-12}}),
        FakeStep(2 * YEAR, 1.0, {"1": {"Fe56": 0.084, "Co60": 2e-12}}),
    ]
    results = FakeResults(steps)
    with pytest.raises(ValueError, match="no\\s+cooling steps"):
        from_depletion_results(results, 1)
    assert len(from_depletion_results(results, 1, cooling_start=0)) == 3


@pytest.mark.parametrize("bad", [-1, 6, 99, 1.0, "1", True])
def test_cooling_start_must_be_the_index_of_a_result(bad):
    with pytest.raises(ValueError, match="cooling_start"):
        from_depletion_results(depletion(), 7, cooling_start=bad)


def test_a_missing_material_is_a_key_error_naming_it():
    with pytest.raises(KeyError, match="material 8 is not in the depletion results"):
        from_depletion_results(depletion(), 8)


def test_decay_data_is_passed_to_every_material():
    data = DecayData().with_overrides({"Co60": 1.0e6})
    series = from_depletion_results(depletion(), 7, decay_data=data)
    assert all(material.decay_data == data for material in series.values())


def test_nuclides_without_neutron_data_are_kept():
    """Isomers and short-lived products are in the chain but not the library."""
    inventory = {"Fe56": 0.084, "Nb93_m1": 1e-12, "Ag108_m1": 1e-13, "Co60": 1e-12}
    steps = [
        FakeStep(0.0, 1.0, {"1": {"Fe56": 0.084}}),
        FakeStep(YEAR, 0.0, {"1": inventory}),
        FakeStep(2 * YEAR, 0.0, {"1": inventory}),
    ]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        series = from_depletion_results(FakeResults(steps), 1)
    for material in series.values():
        assert {"Nb93_m1", "Ag108_m1"} <= set(material.nuclides)


def test_cooling_start_accepts_any_integer_index():
    """An index out of numpy is not an ``int``, but it is an index."""
    np = pytest.importorskip("numpy")
    results = depletion()
    expected = list(from_depletion_results(results, 7, cooling_start=2))
    assert list(from_depletion_results(results, 7, cooling_start=np.int64(2))) == expected

    class Index:
        def __index__(self):
            return 2

    assert list(from_depletion_results(results, 7, cooling_start=Index())) == expected


@pytest.mark.parametrize("bad", [True, False, 2.0, "2"])
def test_cooling_start_rejects_what_is_not_an_index(bad):
    with pytest.raises(ValueError, match="cooling_start must be an integer index"):
        from_depletion_results(depletion(), 7, cooling_start=bad)


@pytest.mark.parametrize("cooling_start", [None, 0])
def test_empty_results_are_a_value_error(cooling_start):
    with pytest.raises(ValueError, match="results are empty"):
        from_depletion_results(FakeResults([]), 7, cooling_start=cooling_start)

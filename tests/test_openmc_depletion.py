"""`from_depletion_results` against a real OpenMC depletion.

A small activation run through ``openmc.deplete.IndependentOperator`` with a
hand-written chain and hand-written cross sections, so it needs OpenMC but no
nuclear data library. Marked ``openmc`` and skipped when OpenMC is absent.

    pytest -m openmc
"""
import math
import warnings

import pytest

from radiological_material_clearance_finder import DecayData, index_series, time_to_clear
from radiological_material_clearance_finder.openmc_interop import from_depletion_results

openmc = pytest.importorskip("openmc", reason="OpenMC is not installed")
pytestmark = pytest.mark.openmc

YEAR = 365.25 * 86400
ROUTE = "UK_EPR16_out_of_scope"

#: Cobalt activating to Co-60 and niobium to Nb-94. None of these nuclides has
#: neutron data here, since no cross-section library is configured at all, which
#: is the case ``Results.export_to_materials`` cannot handle.
CHAIN = """<?xml version="1.0"?>
<depletion_chain>
  <nuclide name="Fe56" reactions="0"/>
  <nuclide name="Co59" reactions="1">
    <reaction type="(n,gamma)" Q="7491000.0" target="Co60"/>
  </nuclide>
  <nuclide name="Co60" half_life="166344192.0" decay_modes="1" decay_energy="2600000.0" reactions="0">
    <decay type="beta-" target="Ni60" branching_ratio="1.0"/>
  </nuclide>
  <nuclide name="Ni60" reactions="0"/>
  <nuclide name="Nb93" reactions="1">
    <reaction type="(n,gamma)" Q="7227000.0" target="Nb94"/>
  </nuclide>
  <nuclide name="Nb94" half_life="640000000000.0" decay_modes="1" decay_energy="2000000.0" reactions="0">
    <decay type="beta-" target="Mo94" branching_ratio="1.0"/>
  </nuclide>
  <nuclide name="Mo94" reactions="0"/>
</depletion_chain>
"""
CO60_HALF_LIFE = 166344192.0
MATERIAL_ID = 7
#: Two years of irradiation, then 5, 15 and 45 years after shutdown.
TIMESTEPS = [YEAR, YEAR, 5 * YEAR, 10 * YEAR, 30 * YEAR]
SOURCE_RATES = [1.0, 1.0, 0.0, 0.0, 0.0]


@pytest.fixture(scope="module")
def results(tmp_path_factory):
    """Deplete once, in a directory holding no materials.xml."""
    import numpy as np
    import openmc.deplete
    import openmc.deplete.pool

    work = tmp_path_factory.mktemp("depletion")
    chain = work / "chain.xml"
    chain.write_text(CHAIN)

    used_before = set(openmc.Material.used_ids)
    multiprocessing_before = openmc.deplete.pool.USE_MULTIPROCESSING
    openmc.deplete.pool.USE_MULTIPROCESSING = False
    try:
        steel = openmc.Material(material_id=MATERIAL_ID, name="steel")
        steel.add_nuclide("Fe56", 0.084)
        steel.add_nuclide("Co59", 1e-4)
        steel.add_nuclide("Nb93", 1e-5)
        steel.set_density("atom/b-cm", 0.084 + 1e-4 + 1e-5)
        steel.volume = 10.0
        steel.depletable = True

        micro_xs = openmc.deplete.MicroXS(
            np.array([[[20.0]], [[1.0]]]), ["Co59", "Nb93"], ["(n,gamma)"]
        )
        operator = openmc.deplete.IndependentOperator(
            openmc.Materials([steel]),
            [1.0e5],
            [micro_xs],
            chain_file=str(chain),
            normalization_mode="source-rate",
            reduce_chain_level=None,
        )
        integrator = openmc.deplete.PredictorIntegrator(
            operator, TIMESTEPS, source_rates=SOURCE_RATES, timestep_units="s"
        )
        path = work / "depletion_results.h5"
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            integrator.integrate(output=False, path=str(path))
        yield openmc.deplete.Results(str(path))
    finally:
        openmc.deplete.pool.USE_MULTIPROCESSING = multiprocessing_before
        openmc.Material.used_ids.clear()
        openmc.Material.used_ids.update(used_before)


@pytest.fixture
def elsewhere(tmp_path, monkeypatch):
    """An empty working directory: nothing may be read from it."""
    monkeypatch.chdir(tmp_path)
    return tmp_path


def test_the_series_starts_at_shutdown(results, elsewhere):
    series = from_depletion_results(results, MATERIAL_ID)
    assert list(series) == pytest.approx([0.0, 5 * YEAR, 15 * YEAR, 45 * YEAR])
    assert list(elsewhere.iterdir()) == []


def test_every_tracked_nuclide_is_carried_across(results, elsewhere):
    """None of them has neutron data, so export_to_materials would keep none."""
    series = from_depletion_results(results, str(MATERIAL_ID))
    for material in series.values():
        assert set(material.nuclides) == {"Fe56", "Co59", "Co60", "Ni60", "Nb93", "Nb94", "Mo94"}
        assert material.volume == 10.0
        assert material.name == "steel"


def test_the_inventory_matches_what_openmc_holds(results, elsewhere):
    series = from_depletion_results(results, MATERIAL_ID)
    times = results.get_times("s")
    for step, (cooling_time, material) in zip(range(2, len(results)), series.items()):
        assert cooling_time == pytest.approx(times[step] - times[2])
        _, cobalt = results.get_atoms(str(MATERIAL_ID), "Co60")
        # atoms per barn-cm times cm3 times 1e24 barn-cm per cm3
        ours = material.atoms["Co60"] * material.volume * 1e24
        assert ours == pytest.approx(cobalt[step], rel=1e-9)


def test_activity_agrees_with_openmc(results, elsewhere):
    chain_half_lives = DecayData().with_overrides({"Co60": CO60_HALF_LIFE, "Nb94": 6.4e11})
    series = from_depletion_results(results, MATERIAL_ID, decay_data=chain_half_lives)
    _, activity = results.get_activity(str(MATERIAL_ID), units="Bq/cm3")
    for step, material in zip(range(2, len(results)), series.values()):
        assert material.activity("Bq/cm3") == pytest.approx(activity[step], rel=1e-6)


def test_a_depletion_goes_straight_to_a_clearance_time(results, elsewhere):
    data = DecayData().with_overrides({"Co60": CO60_HALF_LIFE, "Nb94": 6.4e11})
    series = from_depletion_results(results, MATERIAL_ID, decay_data=data)
    indexes = index_series(series, ROUTE)
    at_shutdown = indexes[0.0]
    assert at_shutdown > 1 > min(indexes.values())
    # Co-60 dominates and Nb-94 is far below its limit, so the index halves
    # every Co-60 half-life.
    expected = CO60_HALF_LIFE * math.log2(at_shutdown)
    assert time_to_clear(series, ROUTE) == pytest.approx(expected, rel=1e-3)


def test_the_whole_history_is_still_available(results, elsewhere):
    series = from_depletion_results(results, MATERIAL_ID, cooling_start=0)
    assert list(series) == pytest.approx(list(results.get_times("s")))
    first = next(iter(series.values()))
    assert set(first.nuclides) == {"Fe56", "Co59", "Nb93"}


def test_a_missing_material_is_a_key_error(results, elsewhere):
    with pytest.raises(KeyError, match="material 99 is not in the depletion results"):
        from_depletion_results(results, 99)

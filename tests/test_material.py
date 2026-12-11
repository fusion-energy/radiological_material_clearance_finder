"""Material construction and the unit handling behind a specific activity."""
import pytest

from radiological_material_clearance_finder import decay
from radiological_material_clearance_finder.material import (
    InsufficientDataError,
    Material,
)


def test_specific_activity_is_scale_invariant():
    """Bq/g does not care whether the amounts are counts, densities or fractions."""
    small = Material({"Fe56": 1e22, "Co60": 1e12}).specific_activity()
    large = Material({"Fe56": 1e28, "Co60": 1e18}).specific_activity()
    assert small == pytest.approx(large, rel=1e-12)


def test_pure_cobalt_60_has_the_textbook_specific_activity():
    material = Material.from_masses({"Co60": 1.0})
    curies_per_gram = material.specific_activity() / decay.BECQUEREL_PER_CURIE
    assert curies_per_gram == pytest.approx(1131, rel=1e-3)


def test_atom_densities_determine_the_mass_density():
    """0.0849 atoms/barn-cm of Fe-56 is iron at about 7.9 g/cm3."""
    material = Material.from_atom_densities({"Fe56": 0.0849})
    assert material.density == pytest.approx(7.89, rel=1e-2)


def test_stable_nuclides_dilute_the_specific_activity():
    active_only = Material.from_masses({"Co60": 1.0}).specific_activity()
    diluted = Material.from_masses({"Co60": 1.0, "Fe56": 999.0}).specific_activity()
    assert diluted == pytest.approx(active_only / 1000.0, rel=1e-9)


def test_an_all_radioactive_inventory_warns_about_a_truncated_mass():
    with pytest.warns(UserWarning, match="every nuclide in this material is radioactive"):
        Material({"Co60": 1e12, "Cs137": 1e12})


def test_a_single_pure_source_does_not_warn():
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        Material({"Co60": 1e12})


def test_a_material_with_stable_nuclides_does_not_warn():
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        Material({"Fe56": 1e22, "Co60": 1e12})


def test_volumetric_activity_needs_a_density_and_says_so():
    material = Material({"Fe56": 1e22, "Co60": 1e12})
    with pytest.raises(InsufficientDataError, match="density"):
        material.activity("Ci/m3")


def test_specific_activities_can_be_given_directly():
    material = Material.from_specific_activities({"Co60": 5.0, "Cs137": 2.0})
    assert material.specific_activity() == pytest.approx(7.0)
    assert material.specific_activity(by_nuclide=True)["Co60"] == 5.0


def test_activity_units_convert_consistently():
    material = Material.from_atom_densities({"Fe56": 0.0849, "Co60": 1e-10}, volume=1000.0)
    per_gram = material.activity("Bq/g")
    assert material.activity("Bq/kg") == pytest.approx(per_gram * 1000.0)
    assert material.activity("Bq/cm3") == pytest.approx(per_gram * material.density)
    assert material.activity("Bq/m3") == pytest.approx(per_gram * material.density * 1e6)
    assert material.activity("Ci/m3") == pytest.approx(
        material.activity("Bq/m3") / decay.BECQUEREL_PER_CURIE
    )
    assert material.activity("Bq") == pytest.approx(per_gram * material.mass)


def test_unknown_units_are_rejected():
    with pytest.raises(ValueError, match="unknown activity units"):
        Material({"Co60": 1e12}).activity("banana")


def test_names_are_normalised_and_duplicates_combined():
    material = Material({"Co-60": 1e12, "co60": 1e12})
    assert material.nuclides == ("Co60",)
    assert material.atoms["Co60"] == 2e12


def test_negative_amounts_are_rejected():
    with pytest.raises(ValueError, match="negative"):
        Material({"Co60": -1.0})


def test_mass_fractions_and_masses_agree():
    by_mass = Material.from_masses({"Fe56": 980.0, "Co60": 20.0}).specific_activity()
    by_fraction = Material.from_mass_fractions({"Fe56": 0.98, "Co60": 0.02}).specific_activity()
    assert by_mass == pytest.approx(by_fraction, rel=1e-12)


def test_non_positive_density_is_rejected():
    """Zero density would zero every volumetric activity and report clearable."""
    with pytest.raises(ValueError, match="density must be greater than zero"):
        Material.from_specific_activities({"Cs137": 1e12}, density=0.0)
    with pytest.raises(ValueError, match="density must be greater than zero"):
        Material({"Co60": 1e12}, density=-1.0)


def test_non_positive_volume_is_rejected():
    with pytest.raises(ValueError, match="volume must be greater than zero"):
        Material({"Co60": 1e12}, volume=0.0)


def test_nan_amounts_are_rejected():
    """NaN fails every comparison, so it would flow through to a NaN index."""
    with pytest.raises(ValueError, match="NaN"):
        Material({"Co60": float("nan")})


def test_total_activity_in_curies():
    material = Material.from_masses({"Co60": 1.0}, density=8.9)
    assert material.activity("Ci") == pytest.approx(
        material.activity("Bq") / decay.BECQUEREL_PER_CURIE
    )
    assert material.activity("Ci") == pytest.approx(1131, rel=1e-3)


def test_an_over_determined_material_that_disagrees_is_rejected():
    """Atom counts and density times volume must describe the same material.

    Silently preferring one puts the total activity out by whatever the ratio
    happens to be, with nothing to show for it.
    """
    # 1 g of Co-60, declared as 1 g/cm3 over 1 cm3: consistent.
    consistent = Material.from_masses({"Co60": 1.0}, density=1.0)
    consistent.volume = 1.0
    assert consistent.mass == pytest.approx(1.0, rel=1e-6)

    inconsistent = Material.from_masses({"Co60": 1.0}, density=1.0)
    inconsistent.volume = 1000.0
    with pytest.raises(ValueError, match="over-determined and inconsistent"):
        inconsistent.mass


def test_an_over_determined_material_within_tolerance_is_accepted():
    material = Material.from_masses({"Co60": 1.0}, density=1.0)
    material.volume = 1.005
    assert material.mass == pytest.approx(1.0, rel=1e-3)


def test_from_atom_densities_rejects_a_density_keyword():
    """It derives the density, so a supplied one could only contradict it."""
    with pytest.raises(TypeError, match="derives the mass density"):
        Material.from_atom_densities({"Fe56": 0.0849}, density=7.87)


def test_a_contradictory_density_is_refused_for_volumetric_units_too():
    """`mass` refused it, but Bq/cm3 and Ci/m3 went ahead with the declared density."""
    # 1000 g in 1 cm3 is not 7.87 g/cm3.
    material = Material.from_masses(
        {"Fe56": 1000.0, "Co60": 1e-9}, density=7.87, volume=1.0
    )
    for units in ("Bq/cm3", "Bq/m3", "Ci/m3", "Bq", "Ci"):
        with pytest.raises(ValueError, match="over-determined and inconsistent"):
            material.activity(units)
    with pytest.raises(ValueError, match="over-determined and inconsistent"):
        material.density
    # Bq/g does not involve the density.
    assert material.activity("Bq/g") > 0.0

    consistent = Material.from_masses(
        {"Fe56": 787.0, "Co60": 1e-9}, density=7.87, volume=100.0
    )
    assert consistent.density == pytest.approx(7.87)


def test_an_unknown_mass_names_what_is_actually_missing():
    """A material that has a volume was told to "give it a volume"."""
    fractions = {"Fe56": 0.99, "Co60": 0.01}
    with pytest.raises(InsufficientDataError, match="give it a density"):
        Material.from_mass_fractions(fractions, volume=1.0).mass
    with pytest.raises(InsufficientDataError, match="give it a volume"):
        Material.from_mass_fractions(fractions, density=7.87).mass
    with pytest.raises(InsufficientDataError, match="a density and a volume"):
        Material.from_mass_fractions(fractions).mass
    with pytest.raises(InsufficientDataError, match="give it a volume"):
        Material.from_atom_densities({"Fe56": 0.0849}).mass


def test_amounts_that_sum_to_infinity_are_rejected():
    """Each is finite, so the per-entry check passes; the sum is not."""
    with pytest.raises(ValueError, match="sum to infinity"):
        Material.from_specific_activities({"Co60": 1e308, "Co-60": 1e308})


def test_a_mislabelled_isomer_is_not_given_zero_activity():
    """Co-60 has no third metastable state, and calling it stable hid the typo."""
    material = Material({"Fe56": 1e22, "Co60_m3": 1e20})
    with pytest.raises(decay.UnknownNuclideError):
        material.specific_activity()

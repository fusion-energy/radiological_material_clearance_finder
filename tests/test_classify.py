"""Waste classification against the US and UK category schemes."""
import pytest

from radiological_material_clearance_finder import (
    Material,
    alpha_activity,
    beta_gamma_activity,
    nrc_waste_class,
    uk_waste_category,
)
from radiological_material_clearance_finder.classify import (
    UK_HIGH_VOLUME_VLLW_BQ_PER_G,
    UK_LLW_ALPHA_BQ_PER_G,
    UK_LLW_BETA_GAMMA_BQ_PER_G,
)


def steel(activities, density=7.87):
    return Material.from_specific_activities(activities, density=density)


def test_a_clean_material_is_class_a():
    assert nrc_waste_class(steel({"Fe55": 1.0})) == "Class A"


#: Bq/g per Ci/m3 for a material of this density, so the NRC's volumetric
#: limits can be aimed at directly.
def bq_per_g(curies_per_cubic_metre, density=7.87):
    return curies_per_cubic_metre * 3.7e10 / (density * 1e6)


def test_class_rises_with_activity():
    """Cs-137 has Class A, B and C limits of 1, 44 and 4600 Ci/m3."""
    classes = [
        nrc_waste_class(steel({"Cs137": bq_per_g(target)}))
        for target in (0.5, 10.0, 1000.0, 1e5)
    ]
    assert classes == ["Class A", "Class B", "Class C", "GTCC"]


def test_the_class_boundaries_sit_at_the_tabulated_limits():
    """Cs-137 crosses out of Class A at exactly 1 Ci/m3."""
    assert nrc_waste_class(steel({"Cs137": bq_per_g(0.99)})) == "Class A"
    assert nrc_waste_class(steel({"Cs137": bq_per_g(1.01)})) == "Class B"
    assert nrc_waste_class(steel({"Cs137": bq_per_g(43.0)})) == "Class B"
    assert nrc_waste_class(steel({"Cs137": bq_per_g(45.0)})) == "Class C"


def test_alpha_and_beta_gamma_split_by_decay_mode():
    material = steel({"Am241": 10.0, "Cs137": 90.0})
    assert alpha_activity(material) == pytest.approx(10.0)
    assert beta_gamma_activity(material) == pytest.approx(90.0)


def test_a_branching_nuclide_contributes_to_both():
    """Bi-212 branches 35.94 percent alpha."""
    material = steel({"Bi212": 100.0})
    assert alpha_activity(material) == pytest.approx(35.94, abs=1e-2)
    assert beta_gamma_activity(material) == pytest.approx(64.06, abs=1e-2)
    assert alpha_activity(material) + beta_gamma_activity(material) == pytest.approx(100.0)


def test_uk_vllw_boundary():
    below = steel({"Cs137": UK_HIGH_VOLUME_VLLW_BQ_PER_G * 0.9})
    above = steel({"Cs137": UK_HIGH_VOLUME_VLLW_BQ_PER_G * 1.1})
    assert uk_waste_category(below).category == "VLLW"
    assert uk_waste_category(above).category == "LLW"


def test_uk_tritium_has_its_own_vllw_allowance():
    """Tritium is allowed to 40 MBq/te where everything else stops at 4."""
    assert uk_waste_category(steel({"H3": 30.0})).category == "VLLW"
    assert uk_waste_category(steel({"H3": 50.0})).category == "LLW"
    # The same activity of anything else is LLW.
    assert uk_waste_category(steel({"Cs137": 30.0})).category == "LLW"


def test_uk_llw_upper_bounds():
    assert uk_waste_category(
        steel({"Cs137": UK_LLW_BETA_GAMMA_BQ_PER_G * 0.9})
    ).category == "LLW"
    assert uk_waste_category(
        steel({"Cs137": UK_LLW_BETA_GAMMA_BQ_PER_G * 1.1})
    ).category == "ILW"
    assert uk_waste_category(
        steel({"Am241": UK_LLW_ALPHA_BQ_PER_G * 1.1})
    ).category == "ILW"


def test_the_alpha_limit_is_stricter_than_the_beta_gamma_one():
    """4 GBq/te alpha against 12 GBq/te beta and gamma."""
    activity = 6.0e3
    assert uk_waste_category(steel({"Am241": activity})).category == "ILW"
    assert uk_waste_category(steel({"Cs137": activity})).category == "LLW"


def test_the_category_explains_itself():
    result = uk_waste_category(steel({"Am241": 1e5}))
    assert result.category == "ILW"
    assert "alpha" in result.reason
    assert "4 GBq/te" in result.reason


# The 61.55 combination rules, which decide the class when Table 1 and Table 2
# nuclides are both present. C-14 is a Table 1 nuclide with an 8 Ci/m3 limit and
# Cs-137 is a Table 2 one, so the two ratios can be aimed independently.
def test_table1_only_uses_rule_a3():
    """61.55(a)(3): Class A below 0.1, Class C below 1.0, GTCC at or above."""
    assert nrc_waste_class(steel({"C14": bq_per_g(0.4)})) == "Class A"
    assert nrc_waste_class(steel({"C14": bq_per_g(4.0)})) == "Class C"
    assert nrc_waste_class(steel({"C14": bq_per_g(9.0)})) == "GTCC"


def test_both_tables_use_rule_a5():
    """61.55(a)(5): Table 1 below 0.1 defers to Table 2, otherwise it dominates."""
    # Table 1 ratio 0.05, so the Table 2 column decides.
    assert nrc_waste_class(
        steel({"C14": bq_per_g(0.4), "Cs137": bq_per_g(10.0)})
    ) == "Class B"
    # Table 1 ratio 0.5, which caps the answer at Class C.
    assert nrc_waste_class(
        steel({"C14": bq_per_g(4.0), "Cs137": bq_per_g(10.0)})
    ) == "Class C"
    # Table 1 ratio 0.5 with Table 2 above its Class C column gives GTCC.
    assert nrc_waste_class(
        steel({"C14": bq_per_g(4.0), "Cs137": bq_per_g(1e5)})
    ) == "GTCC"
    # Table 1 at or above 1.0 is GTCC whatever Table 2 says.
    assert nrc_waste_class(
        steel({"C14": bq_per_g(9.0), "Cs137": bq_per_g(0.1)})
    ) == "GTCC"


def test_neither_table_uses_rule_a6():
    """61.55(a)(6): nothing from either table present means Class A."""
    assert nrc_waste_class(steel({"Fe55": 1e6})) == "Class A"


def test_the_high_volume_vllw_allowance_is_for_tritium_alone():
    """The 40 MBq/te is tritium's. Carbon-14 counts towards the 4 MBq/te.

    The 2007 policy, paragraph 5: "Radioactive waste with maximum concentrations
    of four megabecquerels per tonne (MBq/te) of total activity ... For waste
    containing hydrogen-3 (tritium), the concentration limit for tritium is
    40MBq/te." The limit for "carbon-14 and hydrogen-3 (tritium) taken together"
    is in the definition of low volume VLLW, a different category. Carrying it
    over let carbon-14 through at ten times the limit.
    """
    # 30 Bq/g of tritium alone is within its 40 Bq/g limit.
    assert uk_waste_category(steel({"H3": 30.0})).category == "VLLW"
    # 30 Bq/g of carbon-14 is over the 4 Bq/g total, like any other nuclide.
    assert uk_waste_category(steel({"C14": 30.0})).category == "LLW"
    assert uk_waste_category(steel({"Cs137": 30.0})).category == "LLW"
    assert uk_waste_category(steel({"C14": 3.0})).category == "VLLW"
    # Carbon-14 does not draw on the tritium limit, nor tritium on the total.
    assert uk_waste_category(steel({"H3": 39.0, "C14": 3.0})).category == "VLLW"
    assert uk_waste_category(steel({"H3": 39.0, "C14": 5.0})).category == "LLW"
    assert uk_waste_category(steel({"H3": 41.0})).category == "LLW"


def test_the_tritium_activity_is_reported():
    result = uk_waste_category(steel({"H3": 10.0, "C14": 20.0}))
    assert result.tritium == pytest.approx(10.0)
    assert result.category == "LLW"
    assert "excluding tritium" in result.reason
    assert "carbon-14" not in result.reason


# ----------------------------------------------------------------------
# UK_LLW and UK_VLLW, the same categories as limit sets
# ----------------------------------------------------------------------

from radiological_material_clearance_finder import (  # noqa: E402
    LimitSet,
    clearance_index,
    clearance_indices,
    get_limit_set,
)
from radiological_material_clearance_finder.classify import (  # noqa: E402
    UK_HIGH_VOLUME_VLLW_TRITIUM_BQ_PER_G,
)


def test_the_waste_sets_hold_the_classification_thresholds():
    """The JSON and the classify constants are the same numbers, written twice."""
    llw = get_limit_set("UK_LLW").gross_limits
    assert llw["alpha"]["limit"] == UK_LLW_ALPHA_BQ_PER_G
    assert llw["alpha"]["emission"] == "alpha"
    assert llw["beta_gamma"]["limit"] == UK_LLW_BETA_GAMMA_BQ_PER_G
    assert llw["beta_gamma"]["emission"] == "beta_gamma"
    vllw = get_limit_set("UK_VLLW").gross_limits
    assert set(vllw) == {"total_excluding_H3", "H3"}
    assert vllw["total_excluding_H3"]["limit"] == UK_HIGH_VOLUME_VLLW_BQ_PER_G == 4.0
    assert vllw["total_excluding_H3"]["exclude"] == ("H3",)
    assert vllw["H3"]["limit"] == UK_HIGH_VOLUME_VLLW_TRITIUM_BQ_PER_G == 40.0
    assert vllw["H3"]["nuclides"] == ("H3",)


def test_uk_llw_index_is_the_larger_of_the_alpha_and_beta_gamma_ratios():
    material = steel({"Co60": 3000.0, "Am241": 1000.0, "Bi212": 500.0})
    result = clearance_index(material, "UK_LLW")
    alpha = alpha_activity(material, "Bq/g") / UK_LLW_ALPHA_BQ_PER_G
    beta_gamma = beta_gamma_activity(material, "Bq/g") / UK_LLW_BETA_GAMMA_BQ_PER_G
    assert result.gross == pytest.approx({"alpha": alpha, "beta_gamma": beta_gamma})
    assert result.index == pytest.approx(max(alpha, beta_gamma))
    # Two separate tests, so the ratios are not summed.
    assert result.index < alpha + beta_gamma
    assert list(result.gross)[0] == "alpha"


def test_uk_llw_by_nuclide_describes_the_governing_limit():
    material = steel({"Co60": 3000.0, "Am241": 1000.0, "Bi212": 500.0})
    result = clearance_index(material, "UK_LLW")
    # Alpha governs, so Co-60, a pure beta emitter, contributes nothing.
    assert set(result.by_nuclide) == {"Am241", "Bi212"}
    assert sum(result.by_nuclide.values()) == pytest.approx(result.index)
    # Bi-212 counts only its 35.94 percent alpha branch.
    assert result.by_nuclide["Bi212"] == pytest.approx(500.0 * 0.3594 / 4e3)
    for name, ratio in result.by_nuclide.items():
        assert result.activities[name] / result.limits_used[name] == pytest.approx(ratio)
    assert result.uncovered == {}


@pytest.mark.parametrize(
    "activities",
    [
        {"Cs137": 3.0},
        {"Cs137": 5.0},
        {"H3": 30.0},
        {"H3": 25.0, "C14": 25.0},
        {"C14": 30.0},
        {"C14": 3.0},
        {"H3": 39.0, "C14": 3.0},
        {"H3": 41.0},
        {"H3": 15.0, "C14": 15.0, "Co60": 3.9},
        {"Cs137": 1.1e4},
        {"Cs137": 1.3e4},
        {"Am241": 3.9e3},
        {"Am241": 4.1e3},
        {"Am241": 3e3, "Cs137": 1.1e4},
        {"Bi212": 1.1e4},
    ],
)
def test_the_sets_agree_with_uk_waste_category(activities):
    material = steel(activities)
    category = uk_waste_category(material).category
    assert clearance_index(material, "UK_VLLW").clearable == (category == "VLLW")
    assert clearance_index(material, "UK_LLW").clearable == (category != "ILW")


def test_every_set_assessment_includes_the_waste_sets():
    names = set(clearance_indices(steel({"Co60": 1.0})))
    assert {"UK_LLW", "UK_VLLW"} <= names


def test_a_gross_limit_reports_activity_it_does_not_count():
    only_tritium = LimitSet(
        "tritium_only", "toy", "Bq/g",
        gross_limits={"H3": {"limit": 10.0, "nuclides": ["H-3"]}},
    )
    result = clearance_index(steel({"H3": 5.0, "Co60": 1.0}), only_tritium)
    assert result.index == pytest.approx(0.5)
    assert result.uncovered == pytest.approx({"Co60": 1.0})


@pytest.mark.parametrize(
    "kwargs, message",
    [
        ({"limits": {"Co60": 1.0}}, "cannot be combined with limits"),
        ({"default_limit": 0.1}, "cannot be combined with default_limit"),
        ({"gross_limits": {"g": {"limit": 1.0, "nuclides": ["H3"], "exclude": ["C14"]}}}, "not both"),
        ({"gross_limits": {"g": {"limit": 0.0}}}, "positive"),
        ({"gross_limits": {"g": {"limit": 1.0, "emission": "gamma"}}}, "unknown emission"),
        ({"gross_limits": {"g": {"limit": 1.0, "nuclide": ["H3"]}}}, "unknown field"),
        ({"gross_limits": {"g": {"emission": "alpha"}}}, "no limit"),
    ],
)
def test_malformed_gross_limits_are_refused(kwargs, message):
    kwargs = {"gross_limits": {"alpha": {"limit": 1.0, "emission": "alpha"}}, **kwargs}
    with pytest.raises(ValueError, match=message):
        LimitSet("bad", "toy", "Bq/g", **kwargs)


@pytest.mark.parametrize(
    "activities, category",
    [
        # "Not exceeding": activity exactly at a limit is still inside it.
        ({"Cs137": UK_HIGH_VOLUME_VLLW_BQ_PER_G}, "VLLW"),
        ({"Am241": UK_LLW_ALPHA_BQ_PER_G}, "LLW"),
        ({"Co60": UK_LLW_BETA_GAMMA_BQ_PER_G}, "LLW"),
        ({"Am241": UK_LLW_ALPHA_BQ_PER_G, "Co60": UK_LLW_BETA_GAMMA_BQ_PER_G}, "LLW"),
        # And the next representable step above is outside.
        ({"Cs137": UK_HIGH_VOLUME_VLLW_BQ_PER_G * 1.0001}, "LLW"),
        ({"Am241": UK_LLW_ALPHA_BQ_PER_G * 1.0001}, "ILW"),
        ({"Co60": UK_LLW_BETA_GAMMA_BQ_PER_G * 1.0001}, "ILW"),
    ],
)
def test_the_sets_agree_with_uk_waste_category_on_the_boundary(activities, category):
    """The sets used to fail a material sitting exactly on a limit."""
    material = steel(activities)
    assert uk_waste_category(material).category == category
    assert clearance_index(material, "UK_VLLW").clearable == (category == "VLLW")
    assert clearance_index(material, "UK_LLW").clearable == (category != "ILW")


def unit_density(curies_per_cubic_metre):
    """At 1 g/cm3, 37000 Bq/g is exactly 1 Ci/m3, so a limit can be hit exactly."""
    return Material.from_specific_activities(
        {n: v * 3.7e4 for n, v in curies_per_cubic_metre.items()}, density=1.0
    )


@pytest.mark.parametrize(
    "curies_per_cubic_metre, expected",
    [
        # 61.55(a)(4): a concentration that "does not exceed" the value.
        ({"Cs137": 1.0}, "Class A"),
        ({"Cs137": 1.001}, "Class B"),
        ({"Cs137": 44.0}, "Class B"),
        ({"Cs137": 4600.0}, "Class C"),
        # 61.55(a)(7): a mixture's sum of fractions "must be less than 1.0".
        ({"Cs137": 0.5, "Sr90": 0.02}, "Class B"),
        ({"Cs137": 0.5, "Sr90": 0.0199}, "Class A"),
        # 61.55(a)(3): a tenth of the Table 1 value, and the value itself.
        ({"C14": 0.8}, "Class A"),
        ({"C14": 0.801}, "Class C"),
        ({"C14": 8.0}, "Class C"),
        ({"C14": 8.01}, "GTCC"),
    ],
)
def test_nrc_boundaries_follow_the_wording_of_the_regulation(
    curies_per_cubic_metre, expected
):
    assert nrc_waste_class(unit_density(curies_per_cubic_metre)) == expected


def test_an_inactive_material_is_said_to_have_no_activity():
    """There is no category below VLLW, so the reason has to say it."""
    result = uk_waste_category(Material({"Fe56": 1e22}))
    assert result.category == "VLLW"
    assert result.total == 0.0
    assert "no activity" in result.reason
    assert "not radioactive waste" in result.reason
    assert "within the" not in result.reason
    assert "within the high volume VLLW limit" in uk_waste_category(steel({"Co60": 0.5})).reason

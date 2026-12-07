"""Checks on the shipped regulatory tables.

These guard the failure mode that matters most: a table that parsed without
error but read the numbers wrongly. None of the sources raise when misread, so
the shape of the values has to be asserted instead.
"""
import math

import pytest

from radiological_material_clearance_finder import decay, nuclide
from radiological_material_clearance_finder.limits import get_limit_set, limit_sets

ALL_SETS = limit_sets()


def test_the_expected_sets_are_registered():
    for name in (
        "UK_EPR16_out_of_scope",
        "UK_IRR17_notification",
        "StrlSchV_unrestricted",
        "StrlSchV_metal_recycling",
        "Fetter",
        "NRC_long",
        "EU_BSS_clearance",
        "IAEA_GSR3_clearance",
    ):
        assert name in ALL_SETS


#: The sets parsed out of published markup, where a misread is silent. The US
#: sets are extracted from Python literals in OpenMC's source, so they carry no
#: markup to flatten, and 10 CFR 61.55 genuinely uses values like 3.5 and 4600.
MARKUP_SETS = tuple(
    name for name in ALL_SETS
    if get_limit_set(name).jurisdiction in {"UK", "Germany", "EU", "IAEA"}
)


@pytest.mark.parametrize("name", MARKUP_SETS)
def test_limits_are_one_significant_figure_times_a_power_of_ten(name):
    """The shape every one of these regulations uses, without exception.

    A value like 102 means superscript markup was flattened, turning 10^2 into
    the digits "102", which is the quiet failure this catches.
    """
    limit_set = get_limit_set(name)
    for nuclide_name, value in limit_set.limits.items():
        assert value > 0, f"{name}: {nuclide_name} has a non-positive limit"
        exponent = math.floor(math.log10(value))
        mantissa = value / 10.0**exponent
        assert abs(mantissa - round(mantissa)) < 1e-9 and 1 <= round(mantissa) <= 9, (
            f"{name}: {nuclide_name} = {value} is not one significant figure "
            f"times a power of ten"
        )


@pytest.mark.parametrize("name", ALL_SETS)
def test_every_key_is_a_valid_nuclide(name):
    limit_set = get_limit_set(name)
    for key in limit_set.limits:
        base = key[:-4] if key.endswith("_sec") else key
        assert nuclide.normalise(base) == base, f"{name}: {key} is not canonical"


@pytest.mark.parametrize("name", ALL_SETS)
def test_every_key_has_decay_data(name):
    """A limit for a nuclide we cannot compute an activity for is unusable."""
    data = decay.default_decay_data()
    for key in get_limit_set(name).limits:
        base = key[:-4] if key.endswith("_sec") else key
        assert data.knows(base), f"{name}: no decay data for {base}"


@pytest.mark.parametrize("name", ALL_SETS)
def test_secular_equilibrium_entries_are_valid_nuclides(name):
    limit_set = get_limit_set(name)
    for parent, daughters in limit_set.secular_equilibrium.items():
        assert nuclide.normalise(parent) == parent
        assert daughters, f"{name}: {parent} has an empty daughter list"
        for daughter in daughters:
            assert nuclide.normalise(daughter) == daughter


@pytest.mark.parametrize("name", ALL_SETS)
def test_provenance_is_recorded(name):
    limit_set = get_limit_set(name)
    assert limit_set.source, f"{name} has no source"
    assert limit_set.url, f"{name} has no url"
    assert limit_set.retrieved, f"{name} has no retrieval date"
    assert limit_set.units in {"Bq/g", "Ci/m3", "Bq"}


def test_table_sizes_are_what_the_sources_hold():
    """A short table means rows were skipped, which no other check would show."""
    expected = {
        "UK_EPR16_out_of_scope": 282,
        "UK_IRR17_notification": 300,
        "UK_IRR17_registration": 300,
        "StrlSchV_unrestricted": 763,
        "StrlSchV_metal_recycling": 283,
        "StrlSchV_soil": 113,
        # 257 artificial nuclides from Table A Part 1, plus 34 from expanding the
        # whole-series values of Table A Part 2 across their members.
        "EU_BSS_clearance": 291,
        "IAEA_GSR3_clearance": 257,
        "Fetter": 81,
    }
    for name, count in expected.items():
        assert len(get_limit_set(name).limits) == count, (
            f"{name} has {len(get_limit_set(name).limits)} limits, expected {count}"
        )


def test_iaea_and_eu_agree_everywhere_they_overlap():
    """Two independent sources and extraction methods, one PDF and one XHTML."""
    iaea = get_limit_set("IAEA_GSR3_clearance").limits
    european = get_limit_set("EU_BSS_clearance").limits
    shared = set(iaea) & set(european)
    assert len(shared) == 257
    for name in shared:
        assert iaea[name] == pytest.approx(european[name], rel=1e-12), name


def test_uk_irr17_matches_the_eu_directive_it_transcribes():
    """IRR 2017 Schedule 7 Part 1 carries the EU BSS Annex VII Table A Part 1 values.

    The comparison is restricted to the artificial nuclides, taken as the set
    IAEA Table I.2 covers. Outside that, EU Table A Part 2 gives whole natural
    series a flat 1 Bq/g for material in secular equilibrium with its progeny,
    while IRR 2017 Part 1 covers natural nuclides only where they have been
    processed for their radioactive properties, and gives those their own
    values. Comparing the two across the natural chains would be comparing
    different regulatory situations.

    Three nuclides differ, and pinning them here means a change to either table
    shows up as a failure rather than as silent drift. Na-24 and Pt-197 differ
    in the published UK text. U-240 differs because the two regulations publish
    different things: the directive gives only the secular equilibrium value
    while IRR 2017 gives both that and the value for the nuclide alone, and the
    two agree once compared like for like, which the next assertion checks.
    """
    artificial = set(get_limit_set("IAEA_GSR3_clearance").limits)
    uk_set = get_limit_set("UK_IRR17_notification")
    uk = uk_set.limits
    european = get_limit_set("EU_BSS_clearance").limits
    shared = (set(uk) & set(european)) & artificial
    differing = {n for n in shared if uk[n] != european[n]}
    assert differing == {"Na24", "Pt197", "U240"}
    # Like for like: the directive's U-240 row is the marked one.
    assert uk_set.limits_secular_equilibrium["U240"] == european["U240"]


def test_the_eu_natural_series_expansion_covers_the_chains():
    """A whole-series value has to reach the members or it reaches nothing.

    Table A Part 2 gives one value for the U-238 and Th-232 series, so without
    expansion a material of natural uranium matches nothing in this set and
    scores zero, which reads as clearable.
    """
    limits = get_limit_set("EU_BSS_clearance").limits
    for name in ("U238", "U234", "Th230", "Ra226", "Rn222", "Pb210", "Po210"):
        assert limits[name] == 1.0, f"{name} is missing from the U-238 series"
    for name in ("Th232", "Ra228", "Th228", "Ra224", "Rn220", "Pb212", "Tl208"):
        assert limits[name] == 1.0, f"{name} is missing from the Th-232 series"
    assert limits["K40"] == 10.0
    # Pa-234m is the branch Th-234 actually decays through, so the expansion has
    # to include isomers and not only ground states.
    assert limits["Pa234_m1"] == 1.0


def test_epr16_part6_uses_its_own_secular_equilibrium_table():
    """Schedule 23 paragraph 29 sends Part 6 markers to Table 8, not Table 3.

    The two tables really do differ: Table 3 gives U-235 twelve daughters where
    Table 8 gives it only Th-231, so attaching the wrong one deletes activity
    from the sum that nothing accounts for.
    """
    part3 = get_limit_set("UK_EPR16_out_of_scope").secular_equilibrium
    part6 = get_limit_set("UK_EPR16_exempt_material").secular_equilibrium
    assert part3 != part6
    assert len(part3) == 57 and len(part6) == 30
    # Ra-226 is the clearest case: Table 8 carries the chain four steps further,
    # down to Po-210, where Table 3 stops at Po-214.
    assert part3["Ra226"] == ("Rn222", "Po218", "Pb214", "Bi214", "Po214")
    assert part6["Ra226"] == (
        "Rn222", "Po218", "Pb214", "Bi214", "Pb210", "Bi210", "Po210", "Po214",
    )


def test_irr17_keeps_the_plain_and_marked_u240_limits_apart():
    """The notification column gives U-240 0.01 Bq/g plain and 100 Bq/g marked.

    Letting the marked row overwrite the plain one made the limit ten thousand
    times too lenient for U-240 on its own.
    """
    limit_set = get_limit_set("UK_IRR17_notification")
    assert limit_set.limits["U240"] == 0.01
    assert limit_set.limits_secular_equilibrium["U240"] == 100.0


def test_uk_epr16_has_its_catch_all_and_scope_rule():
    limit_set = get_limit_set("UK_EPR16_out_of_scope")
    assert limit_set.default_limit == 0.01
    assert limit_set.min_half_life_scope == 100.0


def test_known_clearance_values():
    """Spot values read directly from the published tables."""
    assert get_limit_set("StrlSchV_unrestricted").limits["Co60"] == 0.1
    assert get_limit_set("StrlSchV_unrestricted").limits["H3"] == 100.0
    assert get_limit_set("StrlSchV_metal_recycling").limits["Co60"] == 0.6
    assert get_limit_set("StrlSchV_rubble").limits["Co60"] == 0.09
    assert get_limit_set("UK_EPR16_out_of_scope").limits["Co60"] == 0.1
    assert get_limit_set("UK_IRR17_notification").limits["H3"] == 100.0
    assert get_limit_set("EU_BSS_clearance").limits["Co60"] == 0.1
    assert get_limit_set("NRC_long").limits["C14"] == 8.0
    assert get_limit_set("NRC_long").metal_overrides["Ni59"] == 220.0
    assert get_limit_set("Fetter").limits["C14"] == 600.0


def test_progeny_lists_differ_between_regulations():
    """They are not interchangeable, which is why each set carries its own."""
    epr = get_limit_set("UK_EPR16_out_of_scope").secular_equilibrium
    irr = get_limit_set("UK_IRR17_notification").secular_equilibrium
    assert epr["Zr95"] == ("Nb95_m1",)
    assert irr["Zr95"] == ("Nb95",)


def test_the_iaea_set_carries_its_own_progeny_table():
    """It is printed alongside Table I.2, so leaving it out double counted daughters.

    The footnote is set as two column pairs on shared lines, and U-232's chain
    wraps across three of them, so this pins the wrapped case specifically.
    """
    progeny = get_limit_set("IAEA_GSR3_clearance").secular_equilibrium
    assert progeny
    assert progeny["U232"] == (
        "Th228", "Ra224", "Rn220", "Po216", "Pb212", "Bi212", "Tl208",
    )
    assert progeny["Cs137"] == ("Ba137_m1",)
    assert progeny["Zr97"] == ("Nb97_m1", "Nb97")


def test_alpha_fractions_do_not_exceed_the_measured_branches():
    """An unmeasured alpha branch takes what is left, not a flat 100 percent.

    Giving it everything made nuclides that are almost entirely beta emitters
    look like pure alpha emitters, which puts their activity in the wrong half
    of the UK alpha and beta or gamma split.
    """
    data = decay.default_decay_data()
    # Bi-212 is 35.94 percent alpha and the rest beta, both measured.
    assert data.alpha_fraction("Bi212") == pytest.approx(0.3594, abs=1e-4)
    # A pure beta emitter must stay at zero however its branches are recorded.
    for name in ("Sr90", "Cs137", "Co60", "H3", "Ni63"):
        assert data.alpha_fraction(name) == 0.0, name
    # And a pure alpha emitter stays at one.
    for name in ("Am241", "Pu239", "Po210", "Ra226"):
        assert data.alpha_fraction(name) == pytest.approx(1.0), name


def test_the_plus_and_sec_daughter_lists_are_kept_apart():
    """They carry different limits, so merging them understates the index.

    EPR 2016 gives U-238 three short lived progeny under "U-238+" at 1 Bq/g and
    a fourteen member chain under "U-238sec" at 0.01 Bq/g. Excluding the long
    list while charging the parent against the short list's value made natural
    uranium in equilibrium clear at fifty times the set's own limit.
    """
    limit_set = get_limit_set("UK_EPR16_out_of_scope")
    assert limit_set.secular_equilibrium["U238"] == ("Th234", "Pa234_m1", "Pa234")
    assert len(limit_set.secular_equilibrium_sec["U238"]) == 14
    assert limit_set.limits["U238"] == 1.0
    assert limit_set.limits["U238_sec"] == 0.01


def test_natural_uranium_in_equilibrium_does_not_clear():
    """The whole chain value applies when the whole chain is present."""
    from radiological_material_clearance_finder import Material, clearance_index

    limit_set = get_limit_set("UK_EPR16_out_of_scope")
    activities = {"U238": 0.5}
    activities.update({d: 0.5 for d in limit_set.secular_equilibrium_sec["U238"]})
    result = clearance_index(
        Material.from_specific_activities(activities), "UK_EPR16_out_of_scope"
    )
    assert result.limits_used["U238"] == 0.01, "the sec row should apply"
    assert result.index == pytest.approx(50.0)
    assert not result.clearable


def test_the_plus_value_still_applies_without_the_wider_chain():
    """Only the short lived progeny present means only the "+" value is engaged."""
    from radiological_material_clearance_finder import Material, clearance_index

    result = clearance_index(
        Material.from_specific_activities(
            {"U238": 0.5, "Th234": 0.5, "Pa234": 0.5}
        ),
        "UK_EPR16_out_of_scope",
    )
    assert result.limits_used["U238"] == 1.0
    assert result.index == pytest.approx(0.5)
    assert sorted(result.excluded) == ["Pa234", "Th234"]


def test_prose_qualified_progeny_rows_keep_their_first_daughter():
    """Two Table 8 rows prefix their list with "Where Ra-224+ is referred to...".

    Splitting on commas without stripping that prefix glues it to the first
    daughter, which then fails to parse and is dropped, losing Rn-220 and Rn-222
    from chains where they are the dominant member.
    """
    part6 = get_limit_set("UK_EPR16_exempt_material").secular_equilibrium
    assert part6["Ra224"][0] == "Rn220"
    assert part6["Ra226"][0] == "Rn222"


def test_every_limit_set_has_at_least_one_pinned_value():
    """A column offset regression would otherwise pass the whole suite.

    Reading the registration column one cell to the right makes every limit ten
    times too lenient and nothing else notices, so each set pins a value read by
    hand from the published table.
    """
    # Read from the published tables, not from this implementation. The German
    # values are the Co-60 row of Anlage 4 Tabelle 1, whose cells run
    # 1 E+5, 1 E-1, 3 E-2, 1, 9 E-2, 3 E-2, 6, 7, 2, 2, 4 E-1, 3, 6 E-1 across
    # Spalten 2 to 14.
    pinned = {
        "UK_EPR16_out_of_scope": ("Co60", 0.1),
        "UK_EPR16_norm": ("U238", 5.0),
        "UK_EPR16_exempt_material": ("H3", 1e6),
        "UK_IRR17_notification": ("H3", 100.0),
        "UK_IRR17_registration": ("H3", 1e6),
        "UK_IRR17_natural": ("K40", 10.0),
        "StrlSchV_unrestricted": ("Co60", 0.1),
        "StrlSchV_rubble": ("Co60", 0.09),
        "StrlSchV_soil": ("Co60", 0.03),
        "StrlSchV_landfill_100": ("Co60", 6.0),
        "StrlSchV_landfill_1000": ("Co60", 2.0),
        "StrlSchV_incineration_100": ("Co60", 7.0),
        "StrlSchV_incineration_1000": ("Co60", 2.0),
        "StrlSchV_metal_recycling": ("Co60", 0.6),
        "StrlSchV_exemption_activity": ("Co60", 1e5),
        "EU_BSS_clearance": ("Co60", 0.1),
        "IAEA_GSR3_clearance": ("Co60", 0.1),
        "Fetter": ("C14", 600.0),
        "NRC_long": ("C14", 8.0),
        "NRC_short_A": ("Cs137", 1.0),
        "NRC_short_B": ("Cs137", 44.0),
        "NRC_short_C": ("Cs137", 4600.0),
    }
    # The waste categories limit gross activity, so they pin a gross limit:
    # 12 GBq/te and 4 MBq/te in Bq/g.
    pinned_gross = {
        "UK_LLW": ("beta_gamma", 12e3),
        "UK_VLLW": ("total_excluding_H3_C14", 4.0),
    }
    assert set(pinned) | set(pinned_gross) == set(ALL_SETS), (
        "every registered set needs a pinned value"
    )
    for name, (nuclide_name, expected) in pinned.items():
        assert get_limit_set(name).limits[nuclide_name] == expected, name
    for name, (group, expected) in pinned_gross.items():
        assert get_limit_set(name).gross_limits[group]["limit"] == expected, name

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
    # Every value the set can apply, not only the main column: the secular
    # equilibrium alternatives and the catch-all come out of the same markup.
    values = dict(limit_set.limits)
    values.update({f"{k} (+)": v for k, v in limit_set.limits_secular_equilibrium.items()})
    if limit_set.default_limit is not None:
        values["the catch-all"] = limit_set.default_limit
    for nuclide_name, value in values.items():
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


#: Listed by a regulation, and stable as far as the decay data is concerned.
#: StrlSchV gives Te-123 a half-life of more than 9.2e16 years and Ta-180m one
#: of 1.8e15 years; neither has a measured decay, so neither has a half-life
#: here, and a limit on them can never be reached.
LISTED_BUT_STABLE = {"Te123", "Ta180_m1"}


@pytest.mark.parametrize("name", ALL_SETS)
def test_every_key_has_a_half_life(name):
    """A limit keyed to a state with no half-life is keyed to the wrong state.

    `DecayData.knows` is not enough to ask. It is true for any isomer whose
    ground state has a mass, so a limit keyed to a level that does not exist,
    or to the wrong one of two isomers, still "has decay data" and would never
    be matched by a real inventory.
    """
    data = decay.default_decay_data()
    for key in get_limit_set(name).limits:
        base = key[:-4] if key.endswith("_sec") else key
        assert data.knows(base), f"{name}: no decay data for {base}"
        if base in LISTED_BUT_STABLE:
            assert data.half_life(base) is None, f"{base} is no longer stable here"
            continue
        assert data.half_life(base) is not None, f"{name}: {base} has no half-life"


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
        "UK_EPR16_norm": 15,
        "UK_EPR16_exempt_material": 298,
        "UK_IRR17_notification": 300,
        "UK_IRR17_registration": 300,
        "UK_IRR17_natural": 11,
        "StrlSchV_unrestricted": 763,
        "StrlSchV_rubble": 279,
        "StrlSchV_soil": 113,
        "StrlSchV_landfill_100": 157,
        "StrlSchV_landfill_1000": 157,
        "StrlSchV_incineration_100": 175,
        "StrlSchV_incineration_1000": 175,
        "StrlSchV_metal_recycling": 283,
        "StrlSchV_exemption_activity": 755,
        # 257 artificial nuclides from Table A Part 1, plus 30 from expanding the
        # whole-series values of Table A Part 2 across their members, plus the
        # two whole-series rows themselves.
        "EU_BSS_clearance": 289,
        # 257 from Table I.2, plus the same 30 from Table I.3, the 12 members of
        # the U-235 chain plus U-235 itself, and three whole-chain rows.
        "IAEA_GSR3_clearance": 303,
        "Fetter": 81,
        "NRC_long": 3,
        "NRC_short_A": 5,
        "NRC_short_B": 3,
        "NRC_short_C": 3,
        # Gross limits, no per-nuclide table.
        "UK_LLW": 0,
        "UK_VLLW": 0,
    }
    assert set(expected) == set(ALL_SETS), "every registered set needs its size pinned"
    for name, count in expected.items():
        assert len(get_limit_set(name).limits) == count, (
            f"{name} has {len(get_limit_set(name).limits)} limits, expected {count}"
        )


#: The nuclides IAEA Table I.3 and EU Table A Part 2 cover with a whole-chain
#: value: K-40 and the members of the uranium and thorium decay chains.
NATURAL = {
    "K40",
    "U238", "Th234", "Pa234_m1", "Pa234", "U234", "Th230", "Ra226", "Rn222",
    "Po218", "At218", "Rn218", "Pb214", "Bi214", "Po214", "Tl210", "Pb210",
    "Bi210", "Po210",
    "Th232", "Ra228", "Ac228", "Th228", "Ra224", "Rn220", "Po216", "Pb212",
    "Bi212", "Po212", "Tl208",
}


#: The U-235 chain, which IAEA Table I.3 covers as part of "the uranium decay
#: chain" and EU Table A Part 2, which names the U-238 series, does not.
ACTINIUM_SERIES = {
    "U235", "Th231", "Pa231", "Ac227", "Th227", "Fr223", "Ra223", "Rn219",
    "Po215", "Pb211", "Bi211", "Tl207", "Po211",
}

U238_SERIES = [
    "U238", "Th234", "Pa234_m1", "U234", "Th230", "Ra226", "Rn222", "Po218",
    "Pb214", "Bi214", "Po214", "Pb210", "Bi210", "Po210",
]
TH232_SERIES = [
    "Th232", "Ra228", "Ac228", "Th228", "Ra224", "Rn220", "Po216", "Pb212",
    "Bi212", "Po212", "Tl208",
]
NATURAL_SETS = ["EU_BSS_clearance", "IAEA_GSR3_clearance", "UK_IRR17_natural"]


@pytest.mark.parametrize("name", NATURAL_SETS)
@pytest.mark.parametrize("series", [U238_SERIES, TH232_SERIES], ids=["U238", "Th232"])
def test_a_natural_series_in_equilibrium_is_charged_once(name, series):
    """One value for a series is one test of it, not one per member.

    The value was once written as a separate limit on every member with
    nothing tying them together, so ore at half the value scored 7 against the
    EU and IAEA sets, fourteen members at 0.5 each. UK_IRR17_natural had the
    whole-series row but no list of what it covers, so Ra-226 was charged
    again on top of U-238 and U-234 and Th-230 fell outside the index.
    """
    from radiological_material_clearance_finder import Material, clearance_index

    result = clearance_index(
        Material.from_specific_activities({n: 0.5 for n in series}), name
    )
    assert result.index == pytest.approx(0.5)
    assert list(result.by_nuclide) == [series[0]]
    assert sorted(result.excluded) == sorted(series[1:])
    assert result.uncovered == {}
    assert result.clearable


@pytest.mark.parametrize("name", ["EU_BSS_clearance", "IAEA_GSR3_clearance"])
def test_radium_without_its_series_head_is_charged_per_long_lived_member(name):
    """Scale carries radium and its progeny with no uranium to account for them.

    Ra-226 accounts for its short lived progeny and Pb-210 for its own, so
    there are two tests and not nine.
    """
    from radiological_material_clearance_finder import Material, clearance_index

    radium = U238_SERIES[U238_SERIES.index("Ra226"):]
    result = clearance_index(
        Material.from_specific_activities({n: 0.5 for n in radium}), name
    )
    assert dict(result.by_nuclide) == pytest.approx({"Ra226": 0.5, "Pb210": 0.5})
    assert result.uncovered == {}


@pytest.mark.parametrize("name", ["EU_BSS_clearance", "IAEA_GSR3_clearance"])
def test_progeny_above_what_the_series_head_supports_stay_in_the_sum(name):
    """A trace of uranium must not account for radium far above it."""
    from radiological_material_clearance_finder import Material, clearance_index

    activities = {n: 5.0 for n in U238_SERIES}
    activities.update({"U238": 1e-6, "Th234": 1e-6, "Pa234_m1": 1e-6})
    result = clearance_index(Material.from_specific_activities(activities), name)
    assert result.index > 5.0
    assert not result.clearable


def test_the_iaea_set_covers_the_u235_chain_and_the_eu_set_says_it_does_not():
    from radiological_material_clearance_finder import Material, clearance_index

    chain = sorted(ACTINIUM_SERIES - {"Fr223", "Po211"})
    material = Material.from_specific_activities({n: 0.5 for n in chain})
    iaea = clearance_index(material, "IAEA_GSR3_clearance")
    assert iaea.index == pytest.approx(0.5)
    assert iaea.uncovered == {}
    european = clearance_index(material, "EU_BSS_clearance")
    assert sorted(european.uncovered) == chain
    assert "U-235 series has no value" in get_limit_set("EU_BSS_clearance").notes


def test_iaea_and_eu_agree_everywhere_they_overlap():
    """Two independent sources and extraction methods, one PDF and one XHTML."""
    iaea = get_limit_set("IAEA_GSR3_clearance").limits
    european = get_limit_set("EU_BSS_clearance").limits
    shared = set(iaea) & set(european)
    # 257 in Table I.2 and Table A Part 1, the 30 natural nuclides both give
    # one whole-chain value in Table I.3 and Table A Part 2, and the two
    # whole-chain rows for U-238 and Th-232.
    assert len(shared) == 289
    assert len(shared - NATURAL - {"U238_sec", "Th232_sec"}) == 257
    for name in shared:
        assert iaea[name] == pytest.approx(european[name], rel=1e-12), name
    # The IAEA set alone reads "the uranium decay chain" as both natural
    # uranium chains. The directive names the U-238 series.
    assert set(iaea) - set(european) == ACTINIUM_SERIES | {"U235_sec"}
    assert set(european) <= set(iaea)


def test_uk_irr17_matches_the_eu_directive_it_transcribes():
    """IRR 2017 Schedule 7 Part 1 carries the EU BSS Annex VII Table A Part 1 values.

    The comparison is restricted to the artificial nuclides, taken as the set
    IAEA Table I.2 covers, which is the IAEA set less the natural nuclides its
    Table I.3 adds. Outside that, EU Table A Part 2 gives whole natural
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
    artificial = set(get_limit_set("IAEA_GSR3_clearance").limits) - NATURAL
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
    # to include it and not only ground states.
    assert limits["Pa234_m1"] == 1.0
    assert set(limits) >= NATURAL


@pytest.mark.parametrize("name", ["EU_BSS_clearance", "IAEA_GSR3_clearance"])
def test_the_series_expansion_does_not_invent_limits_for_isomers(name):
    """A value the source does not give is not a limit.

    The expansion used to add every isomer of every chain member, which gave
    Bi-210m, a 3 million year alpha emitter made by activating bismuth and lead
    and no part of a natural series, 1 Bq/g. The directive gives it nothing and
    the German table gives it 0.1 Bq/g.
    """
    limits = get_limit_set(name).limits
    for invented in ("Bi210_m1", "Bi212_m1", "Bi212_m2", "Po212_m1"):
        assert invented not in limits, f"{name} gives {invented} a limit no source states"
    assert get_limit_set("StrlSchV_unrestricted").limits["Bi210_m1"] == 0.1


def test_the_iaea_set_carries_table_i3():
    """Without it natural uranium matches nothing and reads as clearable."""
    from radiological_material_clearance_finder import Material, clearance_index

    limits = get_limit_set("IAEA_GSR3_clearance").limits
    assert limits["K40"] == 10.0
    for name in ("U238", "Th232", "Ra226", "Pb210", "Po210", "Ra228", "Pa234_m1"):
        assert limits[name] == 1.0, name
    result = clearance_index(
        Material.from_specific_activities({"U238": 5.0}), "IAEA_GSR3_clearance"
    )
    assert result.index == pytest.approx(5.0)
    assert result.uncovered == {}


@pytest.mark.parametrize(
    "name",
    [
        "EU_BSS_clearance",
        "IAEA_GSR3_clearance",
        "UK_IRR17_notification",
        "UK_IRR17_registration",
        "UK_EPR16_out_of_scope",
        "UK_EPR16_exempt_material",
    ],
)
def test_the_row_printed_as_nb98_is_the_51_minute_state(name):
    """These tables carry the ICRP 38 nuclide list, where Nb-98 is 51 minutes.

    That state is Nb-98m today, and the name Nb-98 has passed to a 2.86 second
    ground state no regulation would list. The German table, which was re-keyed
    and prints half-lives, lists Nb-98m.
    """
    limits = get_limit_set(name).limits
    assert "Nb98" not in limits
    assert "Nb98_m1" in limits
    data = decay.default_decay_data()
    assert data.half_life("Nb98") < 5.0 < 3000.0 < data.half_life("Nb98_m1")
    assert "Nb98_m1" in get_limit_set("StrlSchV_unrestricted").limits


def test_the_german_rh102_rows_follow_the_half_life_the_table_prints():
    """Anlage 4 prints Rh-102 as 2.9 a and Rh-102m as 207 d, the reverse of today.

    The stricter 0.1 Bq/g belongs to the 2.9 year state.
    """
    data = decay.default_decay_data()
    year = 365.25 * 86400.0
    assert data.half_life("Rh102_m1") > 2.0 * year > data.half_life("Rh102")
    limits = get_limit_set("StrlSchV_unrestricted").limits
    assert limits["Rh102_m1"] == 0.1
    assert limits["Rh102"] == 1.0


def test_no_shipped_limit_is_keyed_to_a_state_shorter_than_ten_minutes_by_mistake():
    """The check the builders run, over what is actually shipped.

    A listed state that lasts under ten minutes while an unlisted isomer of the
    same nuclide lasts a hundred times longer is the signature of a name that
    has changed meaning. One case is known and deliberate: StrlSchV lists
    Ir-192m and prints its half-life as 1.45 minutes, so it does mean the short
    lived isomer.
    """
    data = decay.default_decay_data()
    deliberate = {("StrlSchV_unrestricted", "Ir192_m1"), ("StrlSchV_exemption_activity", "Ir192_m1")}
    suspicious = set()
    for name in ALL_SETS:
        limits = get_limit_set(name).limits
        for key in limits:
            if key.endswith("_sec"):
                continue
            own = data.half_life(key)
            if own is None or own >= 600.0:
                continue
            base = key.split("_m")[0]
            for sibling in (base, f"{base}_m1", f"{base}_m2"):
                if sibling == key or sibling in limits or not data.knows(sibling):
                    continue
                other = data.half_life(sibling)
                if other is not None and other >= 600.0 and other > 100.0 * own:
                    suspicious.add((name, key))
    assert suspicious == deliberate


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
    # Ra-226 is the clearest case: Table 8 carries the chain three steps further,
    # down to Po-210, where Table 3 stops at Po-214.
    assert part3["Ra226"] == ("Rn222", "Po218", "Pb214", "Bi214", "Po214")
    assert part6["Ra226"] == (
        "Rn222", "Po218", "Pb214", "Bi214", "Po214", "Pb210", "Bi210", "Po210",
    )


def test_epr16_is_the_table_in_force_and_not_the_2016_draft():
    """Table 2 was substituted on 2 May 2018 by S.I. 2018/428.

    The set was first built from the draft instrument, whose Table 2 differs
    from the law in force in 177 of 282 values. These are read from the revised
    text at legislation.gov.uk/uksi/2016/1154/schedule/23. The first four are
    the ones that tell the two vintages apart, with the draft's value in the
    comment, and the direction matters: the draft was ten times too lenient for
    I-129, Ru-106, Sb-125 and Zn-65.
    """
    limits = get_limit_set("UK_EPR16_out_of_scope").limits
    assert limits["I129"] == 0.01  # draft 0.1
    assert limits["Fe55"] == 1000.0  # draft 100
    assert limits["Ru106"] == 0.1  # draft 1
    assert limits["Sr89"] == 1000.0  # draft 10
    for name, value in {"Cs137": 1.0, "C14": 10.0, "H3": 100.0, "Co60": 0.1, "Sr90": 1.0}.items():
        assert limits[name] == value, name
    # Table 1 had four figures substituted by the same instrument.
    norm = get_limit_set("UK_EPR16_norm").limits
    assert norm["U238_sec"] == norm["Th232_sec"] == norm["Ra226"] == norm["Th228"] == 1.0
    assert "uksi/2016/1154" in get_limit_set("UK_EPR16_out_of_scope").url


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


YEAR = 365.25 * 86400.0


def test_every_fetter_limit_is_keyed_to_a_state_the_table_can_mean():
    """Fetter's Table 2 covers half-lives between 5 y and 1e12 y.

    OpenMC keys "Hf-178m", "Ir-192m" and "Eu-150m" to the first isomer, which
    is 4 s, 87 s and 12.8 h. The paper prints 31 y, 241 y and 36 y beside them,
    so it means Hf-178m2, Ir-192m2 and the Eu-150 ground state, and keyed
    OpenMC's way those long lived states matched no limit at all.
    """
    data = decay.default_decay_data()
    fetter = get_limit_set("Fetter")
    for key in list(fetter.limits) + list(fetter.unlimited):
        assert data.half_life(key) is not None, key
        assert data.half_life(key) >= 5.0 * YEAR, f"{key} is shorter lived than the table's floor"
    assert fetter.limits["Hf178_m2"] == 9000.0
    assert fetter.limits["Ir192_m2"] == 1.0
    assert fetter.limits["Eu150"] == 3000.0
    for wrong in ("Hf178_m1", "Ir192_m1", "Eu150_m1"):
        assert wrong not in fetter.limits


def test_the_long_lived_isomers_are_covered_by_fetter():
    from radiological_material_clearance_finder import Material, clearance_index

    material = Material.from_specific_activities({"Ir192_m2": 1e9}, density=7.87)
    result = clearance_index(material, "Fetter")
    assert result.uncovered == {}
    assert result.index > 1.0 and not result.clearable


def test_the_fetter_ranges_and_unlimited_rows_are_shipped():
    """They come from the paper, not from OpenMC, and nothing else pins them.

    Rebuilding the US table from OpenMC alone used to drop both without any
    test noticing, which turned twenty nuclides the paper says need no limit
    into activity the index reports as uncovered.
    """
    fetter = get_limit_set("Fetter")
    assert len(fetter.limits_upper) == 22
    assert fetter.limits["C14"] == 600.0 and fetter.limits_upper["C14"] == 6000.0
    assert fetter.limits["Si32"] == 600.0 and fetter.limits_upper["Si32"] == 4000.0
    assert set(fetter.limits_upper) <= set(fetter.limits)
    assert len(fetter.unlimited) == 20
    assert {"H3", "Kr85", "Zr93", "Nb93_m1", "U238"} <= set(fetter.unlimited)
    assert not set(fetter.unlimited) & set(fetter.limits)


def test_metastable_alpha_emitters_have_their_alpha_branch():
    """Isomers are not all beta emitters. Bi-210m decays entirely by alpha.

    The table used to hold ground states only, on the stated ground that
    isomers "decay by isomeric transition or beta", so every isomer was
    counted as beta and gamma. Values are the ENDF/B branching ratios.
    """
    data = decay.default_decay_data()
    assert data.alpha_fraction("Bi210_m1") == pytest.approx(1.0)
    assert data.alpha_fraction("Po211_m1") == pytest.approx(0.99984, abs=1e-5)
    assert data.alpha_fraction("Po212_m1") == pytest.approx(0.9993, abs=1e-4)
    assert data.alpha_fraction("Am242_m1") == pytest.approx(0.00459, abs=1e-5)
    # Ground states the IAEA table records no alpha intensity for.
    assert data.alpha_fraction("Bk248") == pytest.approx(1.0)
    # And isomers that really are beta or gamma stay at zero.
    for name in ("Ag108_m1", "Nb93_m1", "Tc99_m1", "Ba137_m1"):
        assert data.alpha_fraction(name) == 0.0, name


def test_bi210m_is_tested_against_the_alpha_limit():
    """5000 Bq/g of Bi-210m is over the 4 GBq/te alpha limit, so it is ILW.

    Counted as a beta emitter it sat at 0.42 of the 12 GBq/te limit and read as
    LLW.
    """
    from radiological_material_clearance_finder import Material, clearance_index
    from radiological_material_clearance_finder.classify import uk_waste_category

    material = Material.from_specific_activities({"Bi210_m1": 5000.0})
    result = clearance_index(material, "UK_LLW")
    assert result.gross == pytest.approx({"alpha": 1.25, "beta_gamma": 0.0})
    assert result.index == pytest.approx(1.25)
    assert not result.clearable
    assert uk_waste_category(material).category == "ILW"


def test_every_radioactive_nuclide_has_an_explicit_alpha_entry():
    """Absence from the table must mean "not covered", never "no alpha branch".

    With an entry for every nuclide that has a half-life, zero included, a
    nuclide missing from the table is one neither source says anything about,
    and the library counts it against both limits and says so.
    """
    import json
    from pathlib import Path

    data_dir = (
        Path(__file__).resolve().parents[1]
        / "crates" / "radiological-material-clearance-finder" / "data"
    )
    half_lives = json.loads((data_dir / "half_life.json").read_text())["values"]
    alpha = json.loads((data_dir / "alpha_fraction.json").read_text())
    missing = sorted(set(half_lives) - set(alpha["values"]))
    assert missing == []
    assert all(0.0 <= value <= 1.0 for value in alpha["values"].values())
    assert alpha["_chain"], "the table does not record which chain supplied the isomers"


def test_a_nuclide_with_no_alpha_entry_counts_against_both_limits():
    """Only a custom decay table can introduce one, and it must not read as beta.

    An alpha emitter taken for a beta emitter is tested against a limit three
    times more lenient. With no entry the nuclide counts in full on both sides
    and the result names it.
    """
    from radiological_material_clearance_finder import DecayData, Material, clearance_index
    from radiological_material_clearance_finder.classify import uk_waste_category

    custom = DecayData(half_lives={"Og296": 1.0e9}, atomic_masses={"Og296": 296.0})
    material = Material.from_specific_activities(
        {"Og296": 5000.0, "Co60": 100.0}, decay_data=custom
    )
    result = clearance_index(material, "UK_LLW")
    assert result.gross["alpha"] == pytest.approx(5000.0 / 4000.0)
    assert result.gross["beta_gamma"] == pytest.approx(5100.0 / 12000.0)
    assert result.defaulted == ("Og296",)
    assert not result.clearable
    category = uk_waste_category(material)
    assert category.category == "ILW"
    assert "Og296" in category.reason
    # A set that does not split by emission has nothing to default.
    assert clearance_index(material, "UK_VLLW").defaulted == ()
    # And a nuclide the table does cover is not named.
    assert clearance_index(
        Material.from_specific_activities({"Co60": 100.0}), "UK_LLW"
    ).defaulted == ()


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
    assert set(limit_set.secular_equilibrium_sec) == {"U238", "U235", "Th232"}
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
        # I-129 is what tells the table in force from the 2016 draft, which
        # gave 0.1; Co-60 is 0.1 in both.
        "UK_EPR16_out_of_scope": ("I129", 0.01),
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
        "UK_VLLW": ("total_excluding_H3", 4.0),
    }
    assert set(pinned) | set(pinned_gross) == set(ALL_SETS), (
        "every registered set needs a pinned value"
    )
    for name, (nuclide_name, expected) in pinned.items():
        assert get_limit_set(name).limits[nuclide_name] == expected, name
    for name, (group, expected) in pinned_gross.items():
        assert get_limit_set(name).gross_limits[group]["limit"] == expected, name

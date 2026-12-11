"""Tests of the table building tools themselves.

The builders are not part of the installed package, and for a long time nothing
ran them but a weekly job that failed for a reason unrelated to any source: each
script put the source tree at the front of ``sys.path``, which shadowed the
installed wheel with a package that has no compiled extension. Nothing here
touches the network. These check that the tools import against the installed
package, and pin the parsing helpers whose failures are silent.
"""
import importlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ROOT / "tools"

pytestmark = pytest.mark.skipif(
    not TOOLS.is_dir(), reason="the tools directory is not part of this installation"
)

BUILDERS = sorted(path.stem for path in TOOLS.glob("*.py") if path.stem != "set_version")


@pytest.fixture(scope="module")
def tables():
    sys.path.insert(0, str(TOOLS))
    try:
        yield importlib.import_module("_tables")
    finally:
        sys.path.remove(str(TOOLS))


def test_no_tool_puts_the_source_tree_ahead_of_the_installed_package():
    """The line that broke the weekly source check, in any spelling."""
    offenders = [
        path.name for path in TOOLS.glob("*.py")
        if '/ "python"' in path.read_text() and "sys.path.insert" in path.read_text()
    ]
    assert offenders == []


@pytest.mark.parametrize("name", BUILDERS)
def test_every_tool_imports_against_the_installed_package(name):
    """Run as the workflow runs them: a fresh interpreter, started in tools/.

    Importing executes everything above ``main``, which is where the imports of
    this package are, without building or downloading anything.
    """
    result = subprocess.run(
        [sys.executable, "-c", f"import {name}"],
        cwd=TOOLS, capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr[-600:]


@pytest.fixture(scope="module")
def tool():
    """Import a builder by name, with tools/ on the path as when it is run."""
    sys.path.insert(0, str(TOOLS))
    try:
        yield importlib.import_module
    finally:
        sys.path.remove(str(TOOLS))


def test_the_iaea_value_pattern_reads_a_number_whole(tool):
    """With nothing to end it, "1000" matched as 100 and the last digit was lost."""
    pair = tool("build_iaea")._PAIR
    read = lambda line: [(name, value) for name, _note, value in pair.findall(line)]
    assert read("Fe-55   1000") == [("Fe-55", "1000")]
    assert read("Fe-55   1 000") == [("Fe-55", "1 000")]
    assert read("Fe-55   10 000    Co-60b   0.1") == [("Fe-55", "10 000"), ("Co-60", "0.1")]
    assert read("Tc-99m  100   Sr-90  1") == [("Tc-99m", "100"), ("Sr-90", "1")]
    assert read("I-129  0.01") == [("I-129", "0.01")]
    # A name is not found in the tail of a longer word.
    assert read("XFe-55   1000") == []


def test_the_iaea_cross_check_stops_the_build_on_a_difference(tool, tmp_path, monkeypatch, capsys):
    """A sentence in the notes of a table that still shipped was all it did."""
    iaea = tool("build_iaea")
    (tmp_path / "eu_bss.json").write_text(json.dumps(
        {"sets": [{"name": "EU_BSS_clearance", "limits": {"Co60": 0.1, "Fe55": 1000.0}}]}
    ))
    monkeypatch.setattr(iaea, "DATA", tmp_path)
    assert "Verified identical" in iaea.cross_check({"Co60": 0.1, "Fe55": 1000.0, "H3": 100.0})
    with pytest.raises(SystemExit, match="differs from EU_BSS_clearance for 1 of 2"):
        iaea.cross_check({"Co60": 0.1, "Fe55": 100.0})
    capsys.readouterr()


LIVECHART_HEADER = (
    "z,n,symbol,abundance,half_life,operator_hl,half_life_sec,"
    "decay_1,decay_1_%,decay_2,decay_2_%,decay_3,decay_3_%"
)


def test_a_bound_on_a_half_life_is_not_a_measured_half_life(tool):
    """GT 300 ns says a nuclide reached the detector, not how long it lives."""
    data = tool("build_decay_data")
    rows = [
        LIVECHART_HEADER,
        "26,30,Fe,91.754,STABLE,,,,,,,,",
        "76,121,Os,,2.8,,168,B-,100,,,,",
        "82,134,Pb,,300,GT,3e-07,B-,,,,,",
        "74,119,W,,,,,B-,100,,,,",
        "54,82,Xe,8.857,2.165E21,,6.83e28,2B-,100,,,,",
        "52,78,Te,34.08,0.79E+21,GT,2.49e28,2B-,,,,,",
    ]
    livechart = data.parse_livechart("\n".join(rows))
    assert {name: entry["kind"] for name, entry in livechart.items()} == {
        "Fe56": "stable", "Os197": "measured", "Pb216": "limit", "W193": "none",
        "Xe136": "measured", "Te130": "limit",
    }
    masses = dict.fromkeys([*livechart, "Am228", "Co60"], 1.0)
    filled, unmeasured, stable, observationally_stable = data.close_gap(
        masses, {"Co60": 1.0}, livechart
    )
    assert filled == {"Os197": 168.0}
    # Am-228 has a mass and is not in the Livechart table at all.
    assert unmeasured == ["Am228", "Pb216", "W193"]
    assert stable == ["Fe56"]
    assert observationally_stable == ["Te130", "Xe136"]


def test_a_half_life_override_must_agree_with_the_livechart_table(tool):
    data = tool("build_decay_data")
    value = data.OVERRIDES["Fe60"]["half_life_s"]
    half_lives = {"Fe60": 4.73364e13}
    record = data.apply_overrides(half_lives, {"Fe60": {"kind": "measured", "seconds": value}})
    assert half_lives["Fe60"] == value
    assert record["Fe60"]["endf_b8_0_half_life_s"] == 4.73364e13
    with pytest.raises(SystemExit, match="override for Fe60"):
        data.apply_overrides(
            {"Fe60": 4.73364e13}, {"Fe60": {"kind": "measured", "seconds": 4.73364e13}}
        )


def test_an_alpha_branch_with_no_intensity_defers_to_the_chain(tool):
    """Tl-186 is listed as the bare letter A, which was read as 100 percent."""
    modes = tool("build_decay_modes")
    rows = [
        LIVECHART_HEADER,
        "81,105,Tl,,3.4,,3.4,A,,,,,",
        "83,129,Bi,,60.55,,3633,B-,64.06,A,35.94,,",
        "105,154,Db,,0.51,,0.51,A,,,,,",
        "97,136,Bk,,21,,21,EC+B+,,A,,,",
        "38,52,Sr,,28.9,,9.1e8,B-,100,,,,",
        "82,120,Pb,,52.5E+3,,1.66e12,EC,100,A,1,,",
        "84,138,Po,,550,,550,,,,,,",
    ]
    quantified, inferred, no_alpha = modes.parse("\n".join(rows))
    assert quantified == {"Bi212": pytest.approx(0.3594), "Pb202": pytest.approx(0.01)}
    assert inferred == {"Tl186": 1.0, "Db259": 1.0}
    assert no_alpha == {"Sr90"}
    half_lives = dict.fromkeys(
        ["Tl186", "Bi212", "Db259", "Bk233", "Sr90", "Pb202", "Po222", "Cs137"], 1.0
    )
    chain = {"Tl186": 6e-5, "Bi212": 0.36, "Cs137": 0.0, "Pb202": 0.0}
    values, from_livechart, from_chain, uncovered = modes.combine(
        quantified, inferred, no_alpha, chain, half_lives
    )
    assert values == {
        "Bi212": pytest.approx(0.3594),  # a stated intensity comes first
        "Tl186": 6e-5,                   # no intensity, so the chain decides
        "Db259": 1.0,                    # and the remainder where it cannot
        "Sr90": 0.0, "Cs137": 0.0,
        "Pb202": 0.0,                    # an upper limit, set by OVERRIDES
    }
    assert from_livechart == ["Bi212", "Db259", "Sr90"]
    assert from_chain == ["Tl186"]
    assert uncovered == ["Bk233", "Po222"]
    assert set(uncovered) <= set(modes.UNQUANTIFIED)


def test_the_us_builder_additions_are_what_the_shipped_table_holds(tool):
    us = tool("build_us")
    shipped = {
        s["name"]: s for s in json.loads(
            (ROOT / "crates" / "radiological-material-clearance-finder" / "data"
             / "limits" / "us.json").read_text()
        )["sets"]
    }
    for name, value in us.NRC_LONG_PER_GRAM_ADDITIONS.items():
        assert shipped["NRC_long"]["limits_per_gram"][name] == value
    assert "Am-242m" in shipped["NRC_long"]["notes"]
    for name in ("NRC_short_B", "NRC_short_C"):
        assert shipped[name]["unlimited"] == us.NRC_SHORT_BC_UNLIMITED == ["Co60", "H3"]
        assert shipped[name]["dynamic_rule"] == "nrc_short_lived_unlimited"
        assert "no limits" in shipped[name]["notes"]
    assert "unlimited" not in shipped["NRC_short_A"]


def test_superscripts_become_exponents_whatever_tag_marks_them(tables):
    """Flattening the tag turns 10^2 into 102, a plausible and wrong limit."""
    assert tables.clean("10<Superior>2</Superior>") == "10^2"
    assert tables.clean("10<sup>2</sup>") == "10^2"
    # The revised legislation.gov.uk XML namespaces the same element.
    assert tables.clean('10<leg:Superior xmlns:leg="x">-2</leg:Superior>') == "10^-2"
    assert tables.parse_value("10^2") == 100.0


def test_a_footnote_superscript_on_a_value_is_refused_not_absorbed(tables):
    """"1 E+3" with a footnote 1 must not parse as 1e31."""
    cell = tables.clean("1 E+3<sup>1</sup>")
    assert cell == "1 E+3^1"
    with pytest.raises(ValueError):
        tables.parse_value(cell)


def test_rows_are_found_in_namespaced_and_plain_markup(tables):
    plain = "<tr><td>Co-60</td><td>10<Superior>-1</Superior></td></tr>"
    namespaced = (
        '<xhtml:tr><xhtml:td rowspan="1">Co-60</xhtml:td>'
        "<xhtml:td>10<Superior>-1</Superior></xhtml:td></xhtml:tr>"
    )
    assert tables.rows(plain) == tables.rows(namespaced) == [["Co-60", "10^-1"]]
    document = f"<Tabular><Number>Table 2</Number><Title>T</Title>{namespaced}</Tabular>"
    assert [(n, t) for n, t, _ in tables.tabulars(document)] == [("Table 2", "T")]


def test_a_skipped_row_that_reads_like_a_nuclide_fails_the_build(tables):
    skipped = tables.Skipped("test table", known=("Monoxid",))
    for cell in ("Radionuklid", "1", "C-14 Monoxid, Dioxid"):
        skipped.add(cell)
    skipped.report()  # headers, numbers and known forms are fine
    skipped.add("Tb-156m (24,4 h)")
    assert skipped.suspicious() == ["Tb-156m (24,4 h)"]
    with pytest.raises(SystemExit, match="Tb-156m"):
        skipped.report()


def test_read_nuclide_records_what_it_could_not_read(tables):
    from radiological_material_clearance_finder import nuclide

    skipped = tables.Skipped("test table")
    assert tables.read_nuclide("Co-60", skipped) == ("Co60", None)
    assert tables.read_nuclide("Sr-90+", skipped) == ("Sr90", "+")
    with pytest.raises(nuclide.NuclideNameError):
        tables.read_nuclide("Radionuclide", skipped)
    assert skipped.cells == ["Radionuclide"]


def test_the_nb98_alias_is_applied_when_reading_a_regulatory_name(tables):
    assert tables.REGULATORY_ALIASES == {"Nb98": "Nb98_m1"}
    assert tables.read_nuclide("Nb-98") == ("Nb98_m1", None)
    assert tables.read_nuclide("Nb-98m") == ("Nb98_m1", None)
    assert tables.read_nuclide("Nb-97") == ("Nb97", None)


def test_the_isomer_check_flags_a_short_lived_state_with_a_long_lived_sibling(tables, capsys):
    assert tables.check_isomer_states({"Nb98": 1.0}, "t")
    assert tables.check_isomer_states({"Hf178_m1": 1.0}, "t")
    # Both listed, or the listed one long enough lived to be meant.
    assert tables.check_isomer_states({"Nb98": 1.0, "Nb98_m1": 1.0}, "t") == []
    assert tables.check_isomer_states({"Ir192": 1.0, "Co60": 1.0, "U238_sec": 1.0}, "t") == []
    capsys.readouterr()


def test_a_heading_that_has_moved_fails_the_build(tables):
    heading = ["Radionuclide", "Concentration in becquerels per gram (Bq/g)"]
    tables.check_heading(heading, 1, ("concentration", "bq/g"), "t")
    with pytest.raises(SystemExit, match="layout has changed"):
        tables.check_heading(heading, 1, ("quantity",), "t")
    with pytest.raises(SystemExit):
        tables.check_heading(heading, 2, ("concentration",), "t")


def test_only_a_download_changes_the_retrieved_date(tables, tmp_path):
    from datetime import date

    path = tmp_path / "t.json"
    path.write_text(json.dumps({"sets": [{"name": "A", "retrieved": "2020-01-02"}]}))
    assert tables.retrieved_date(path, "A", downloaded=False) == "2020-01-02"
    today = date.today().isoformat()
    assert tables.retrieved_date(path, "A", downloaded=True) == today
    assert tables.retrieved_date(path, "B", downloaded=False) == today
    assert tables.retrieved_date(tmp_path / "missing.json", "A", downloaded=False) == today


def test_the_series_walk_adds_only_the_isomer_the_regulations_name():
    """Reached through the built tables, since the walk needs the IAEA CSV."""
    sys.path.insert(0, str(TOOLS))
    try:
        series = importlib.import_module("_series")
    finally:
        sys.path.remove(str(TOOLS))
    assert series.SERIES_ISOMERS == {"U238": ("Pa234_m1",), "U235": (), "Th232": ()}


#: A cut-down decay mode table: one series with two long lived members, short
#: lived progeny after each, a minor branch below the cutoff and a stable end.
_SERIES_CSV = """z,n,symbol,half_life_sec,decay_1,decay_1_%,decay_2,decay_2_%,decay_3,decay_3_%
92,146,U,1.4e17,A,100,,,,
90,144,Th,2.1e6,B-,100,,,,
91,143,Pa,2.4e4,B-,100,,,,
92,142,U,7.7e12,A,100,,,,
90,140,Th,2.4e12,A,100,,,,
88,138,Ra,5.0e10,A,100,,,,
86,136,Rn,3.3e5,A,100,,,,
84,134,Po,186,A,99.98,B-,0.001,,
82,132,Pb,STABLE,,,,,,
85,133,At,1.5,A,100,,,,
"""


def _series_module():
    sys.path.insert(0, str(TOOLS))
    try:
        return importlib.import_module("_series")
    finally:
        sys.path.remove(str(TOOLS))


def test_series_progeny_is_the_series_less_its_head():
    series = _series_module()
    members = series.series_members(_SERIES_CSV, "U238")
    # The branch to At-218 is below the cutoff and Pb-214 here is stable.
    assert members == [
        "Pa234", "Pa234_m1", "Po218", "Ra226", "Rn222", "Th230", "Th234", "U234", "U238",
    ]
    assert series.series_progeny(_SERIES_CSV, "U-238") == [m for m in members if m != "U238"]


def test_short_lived_progeny_stop_at_the_next_long_lived_member():
    """Each long lived member accounts for what follows it within months.

    U-238 reaches Th-234 and both Pa-234 states and stops at U-234. Ra-226
    reaches Rn-222 and Po-218. U-234 and Th-230 decay straight to another long
    lived member, so they have no list.
    """
    series = _series_module()
    assert series.series_short_lived_progeny(_SERIES_CSV, "U238") == {
        "Ra226": ["Po218", "Rn222"],
        "U238": ["Pa234", "Pa234_m1", "Th234"],
    }


# ----------------------------------------------------------------------
# verify_tables
# ----------------------------------------------------------------------

@pytest.fixture(scope="module")
def verify():
    sys.path.insert(0, str(TOOLS))
    try:
        yield importlib.import_module("verify_tables")
    finally:
        sys.path.remove(str(TOOLS))


def test_every_shipped_table_is_either_rebuilt_or_accounted_for(verify):
    """A table nothing regenerates has to say so, not vanish from the report."""
    shipped = {p.relative_to(verify.DATA).as_posix() for p in verify.DATA.rglob("*.json")}
    rebuilt = {name for name, _, _ in verify.BUILDERS}
    assert rebuilt | set(verify.NOT_REBUILT) == shipped
    assert "limits/uk_waste.json" in rebuilt
    for _, script, _ in verify.BUILDERS:
        assert (TOOLS / script).exists(), script


@pytest.mark.parametrize(
    "field, old, new",
    [
        ("limits", {"Co60": 0.1}, {"Co60": 1.0}),
        ("secular_equilibrium_sec", {"U238": ["Th234"]}, {"U238": ["Th234", "U234"]}),
        ("limits_upper", {"C14": 6000.0}, {}),
        ("unlimited", ["H3"], []),
        ("metal_overrides", {}, {"C14": 80.0}),
        ("gross_limits", {"H3": {"limit": 40.0}}, {"H3": {"limit": 4.0}}),
        ("min_half_life_scope", 100.0, None),
        ("threshold", 1.0, 2.0),
        ("units", "Bq/g", "Bq"),
        ("default_limit", 0.01, 0.1),
    ],
)
def test_a_change_to_any_limiting_field_is_reported(verify, field, old, new):
    """The comparison used to cover four fields and let the rest drift."""
    before = {"S": {"limits": {}, field: old}}
    after = {"S": {"limits": {}, field: new}}
    problems = verify.compare("t.json", before, after)
    assert problems and all(field in p for p in problems), problems


def test_prose_and_dates_are_not_differences(verify, tmp_path):
    a = tmp_path / "a.json"
    b = tmp_path / "b.json"
    entry = {"name": "S", "limits": {"Co60": 0.1}, "units": "Bq/g"}
    a.write_text(json.dumps({"sets": [{**entry, "retrieved": "2020-01-01", "notes": "x"}]}))
    b.write_text(json.dumps({"sets": [{**entry, "retrieved": "2026-01-01", "notes": "y",
                                       "limits_upper": {}}]}))
    assert verify.compare("t.json", verify.content_of(a), verify.content_of(b)) == []


def test_a_set_that_appears_or_disappears_is_reported(verify):
    assert verify.compare("t.json", {"S": {}}, {}) == ["t.json: S disappeared from the source"]
    assert verify.compare("t.json", {}, {"S": {}}) == ["t.json: S is new in the source"]


def test_the_uk_waste_builder_reproduces_the_shipped_table(tmp_path):
    """It downloads nothing, so it can be held to the shipped file offline."""
    shipped = TOOLS.parent / "crates" / "radiological-material-clearance-finder" / "data" / "limits" / "uk_waste.json"
    before = shipped.read_text()
    try:
        result = subprocess.run(
            [sys.executable, str(TOOLS / "build_uk_waste.py")], capture_output=True, text=True
        )
        assert result.returncode == 0, result.stderr[-600:]
        assert shipped.read_text() == before
    finally:
        shipped.write_text(before)

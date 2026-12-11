"""Behaviour that belongs to the Python bindings rather than the calculation.

Argument conversion, exception types, equality, copying and pickling: the parts
a Rust test cannot reach, because they only exist on the Python side.
"""
import copy
import errno
import pickle
import subprocess
import sys
import types
import warnings
from collections.abc import Mapping

import pytest

import radiological_material_clearance_finder as rmcf
from radiological_material_clearance_finder import (
    DecayData,
    LimitSet,
    Material,
    NuclideNameError,
    UnknownLimitSetError,
    UnknownNuclideError,
    clearable_routes,
    clearance_index,
    clearance_indices,
    get_limit_set,
    limit_sets,
    register_limit_set,
    uk_waste_category,
)
from radiological_material_clearance_finder import decay

STEEL = {"Fe56": 8.4e22, "Co60": 2.1e12, "Cs137": 3.1e11, "Sr90": 4.0e10, "Y90": 1.0e7}


@pytest.fixture
def steel():
    return Material(STEEL, name="steel", volume=12.5)


class ReadOnly(Mapping):
    """A mapping that is not a dict, to hold the stubs to their word."""

    def __init__(self, data):
        self._data = dict(data)

    def __getitem__(self, key):
        return self._data[key]

    def __iter__(self):
        return iter(self._data)

    def __len__(self):
        return len(self._data)


# ----------------------------------------------------------------------
# mappings
# ----------------------------------------------------------------------


@pytest.mark.parametrize("wrap", [dict, types.MappingProxyType, ReadOnly])
def test_material_accepts_any_mapping(wrap):
    assert Material(wrap(STEEL)).atoms == Material(STEEL).atoms


@pytest.mark.parametrize(
    "build",
    [
        Material.from_atom_counts,
        Material.from_atom_densities,
        Material.from_masses,
        Material.from_mass_fractions,
        Material.from_specific_activities,
    ],
)
def test_every_constructor_accepts_any_mapping(build):
    amounts = {"Fe56": 1.0, "Co60": 1e-12}
    assert build(ReadOnly(amounts)).nuclides == build(amounts).nuclides


def test_decay_data_accepts_any_mapping():
    half_lives = ReadOnly({"Co60": 10.0})
    masses = types.MappingProxyType({"Co60": 59.93})
    data = DecayData(half_lives, masses)
    assert data.half_life("Co60") == 10.0
    assert data.with_overrides(ReadOnly({"Co60": None})).half_life("Co60") is None


def test_limit_set_accepts_any_mapping():
    built = LimitSet(
        "MAPPINGS",
        "label",
        "Bq/g",
        ReadOnly({"Sr90": 1.0}),
        secular_equilibrium=types.MappingProxyType({"Sr90": ("Y90",)}),
        metal_overrides=ReadOnly({"Co60": 2.0}),
        gross_limits=None,
    )
    assert built.limits == {"Sr90": 1.0}
    assert built.daughters_of("Sr90") == ("Y90",)
    gross = LimitSet(
        "GROSS", "label", "Bq/g", gross_limits=ReadOnly({"all": ReadOnly({"limit": 4.0})})
    )
    assert gross.gross_limits["all"]["limit"] == 4.0


@pytest.mark.parametrize("not_a_mapping", ["Co60", ["Co60"], 3.0, [("Co60", 1.0)]])
def test_a_non_mapping_is_a_type_error(not_a_mapping):
    with pytest.raises(TypeError, match="must be a mapping"):
        Material(not_a_mapping)


def test_a_non_numeric_amount_is_a_type_error_naming_the_nuclide():
    with pytest.raises(TypeError, match="Co60"):
        Material({"Fe56": 1.0, "Co60": "lots"})


# ----------------------------------------------------------------------
# nuclide names
# ----------------------------------------------------------------------


@pytest.mark.parametrize("bad", [42, None, 6.0, ("Co60",)])
@pytest.mark.parametrize(
    "lookup",
    [
        decay.half_life,
        decay.decay_constant,
        decay.atomic_mass,
        decay.is_radioactive,
        decay.alpha_fraction,
        decay.default_decay_data().half_life,
        decay.default_decay_data().knows,
        decay.default_decay_data().atomic_mass,
    ],
)
def test_a_non_string_nuclide_is_a_nuclide_name_error(lookup, bad):
    with pytest.raises(NuclideNameError, match="must be a string"):
        lookup(bad)


def test_a_non_string_key_is_a_nuclide_name_error():
    with pytest.raises(NuclideNameError, match="must be a string"):
        Material({42: 1.0})
    with pytest.raises(NuclideNameError, match="must be a string"):
        LimitSet("BAD", "label", "Bq/g", {60: 1.0})


def test_daughters_of_reads_any_spelling():
    limit_set = get_limit_set("IAEA_GSR3_clearance")
    canonical = limit_set.daughters_of("Cs137")
    assert canonical == ("Ba137_m1",)
    assert limit_set.daughters_of("Cs-137") == canonical
    assert limit_set.daughters_of("cs 137") == canonical
    assert limit_set.daughters_of("Co60") == ()
    with pytest.raises(NuclideNameError):
        limit_set.daughters_of("junk")


def test_assessed_activity_reads_any_spelling(steel):
    result = clearance_index(steel, "UK_EPR16_out_of_scope")
    canonical = result.assessed_activity("Co60")
    assert canonical > 0
    assert result.assessed_activity("Co-60") == canonical
    assert result.assessed_activity("U238") == 0.0
    with pytest.raises(NuclideNameError):
        result.assessed_activity("junk")
    with pytest.raises(NuclideNameError):
        result.assessed_activity(60)


# ----------------------------------------------------------------------
# exceptions
# ----------------------------------------------------------------------


def test_unknown_nuclide_error_names_the_nuclide_and_reads_plainly():
    with pytest.raises(UnknownNuclideError) as caught:
        decay.half_life("Og-296")
    assert caught.value.name == "Og296"
    assert isinstance(caught.value, KeyError)
    message = str(caught.value)
    # KeyError's own __str__ would wrap the message in quotes and escape the
    # ones inside it.
    assert message.startswith("no decay data for 'Og296'")
    assert "\\'" not in message


def test_unknown_limit_set_error_is_a_key_error_that_reads_plainly():
    with pytest.raises(KeyError) as caught:
        get_limit_set("no_such_set")
    assert isinstance(caught.value, UnknownLimitSetError)
    assert str(caught.value).startswith("unknown limit set 'no_such_set'. Available: ")
    with pytest.raises(UnknownLimitSetError):
        clearance_index(Material(STEEL), "no_such_set")


# ----------------------------------------------------------------------
# LimitSet
# ----------------------------------------------------------------------


def test_limit_set_positional_order_is_the_original_one():
    """gross_limits was added last, so older positional calls still mean the same."""
    built = LimitSet("SITE", "a site table", "Bq/g", {"Co60": 1.0}, "UK", 0.01, ["H3"])
    assert built.jurisdiction == "UK"
    assert built.default_limit == 0.01
    assert built.unlimited == ("H3",)
    assert built.gross_limits == {}


def test_gross_limits_is_the_last_parameter():
    arguments = ["G", "label", "Bq/g", None, "UK", None, [], None, None, None, None, None, None]
    arguments += [None, None, 1.0, "", "", "", "", {"all": {"limit": 4.0}}]
    built = LimitSet(*arguments)
    assert built.gross_limits["all"]["limit"] == 4.0
    assert built.jurisdiction == "UK"


@pytest.mark.parametrize("name", ["UK_LLW", "UK_VLLW", "UK_EPR16_out_of_scope", "Fetter"])
def test_every_limit_set_is_truthy_and_counts_its_limits(name):
    limit_set = get_limit_set(name)
    assert bool(limit_set) is True
    per_nuclide = sum(1 for key in limit_set.limits if not key.endswith("_sec"))
    assert len(limit_set) == per_nuclide + len(limit_set.gross_limits)
    assert len(limit_set) > 0


def test_a_gross_limit_set_is_not_falsy():
    """`if limit_set:` must not skip a set whose only limits are gross ones."""
    llw = get_limit_set("UK_LLW")
    assert llw.limits == {}
    assert llw
    assert len(llw) == 2


def test_limit_set_equality_and_hash():
    first = LimitSet("EQ", "label", "Bq/g", {"Co-60": 1.0})
    same = LimitSet("EQ", "label", "Bq/g", {"Co60": 1.0})
    other = LimitSet("EQ", "label", "Bq/g", {"Co60": 2.0})
    assert first == same
    assert hash(first) == hash(same)
    assert first != other
    assert first != "EQ"
    assert len({first, same, other}) == 2


def test_get_limit_set_returns_a_limit_set_as_is():
    built = LimitSet("AS_IS", "label", "Bq/g", {"Co60": 1.0})
    assert get_limit_set(built) is built


def test_limit_sets_filters_by_jurisdiction():
    everything = limit_sets()
    uk = limit_sets("UK")
    assert uk and set(uk) < set(everything)
    assert all(get_limit_set(name).jurisdiction == "UK" for name in uk)
    assert limit_sets("uk") == uk
    assert limit_sets("Atlantis") == ()
    assert list(everything) == sorted(everything)


# ----------------------------------------------------------------------
# the registry
# ----------------------------------------------------------------------


@pytest.fixture
def shipped_llw():
    """The shipped UK_LLW set, put back however the test leaves the registry."""
    original = get_limit_set("UK_LLW")
    yield original
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        register_limit_set(original)
    assert get_limit_set("UK_LLW") == original


def test_shadowing_a_shipped_set_warns(shipped_llw):
    mine = LimitSet("UK_LLW", "mine", "Bq/g", {"Co60": 1.0})
    with pytest.warns(UserWarning, match="replacing the limit set 'UK_LLW'"):
        register_limit_set(mine)
    assert get_limit_set("UK_LLW").label == "mine"


def test_a_shadow_warning_raised_as_an_error_leaves_the_shipped_set(shipped_llw):
    """With warnings as errors the call fails, so it must not have taken effect."""
    mine = LimitSet("UK_LLW", "mine", "Bq/g", {"Co60": 1.0})
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        with pytest.raises(UserWarning):
            register_limit_set(mine)
    assert get_limit_set("UK_LLW") == shipped_llw
    assert get_limit_set("UK_LLW").label != "mine"


def test_registering_a_new_name_does_not_warn():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        register_limit_set(LimitSet("BINDINGS_TEST_SITE", "site", "Bq/g", {"Co60": 1.0}))
    assert "BINDINGS_TEST_SITE" in limit_sets()


# ----------------------------------------------------------------------
# results over several sets
# ----------------------------------------------------------------------


def test_clearance_indices_takes_names(steel):
    names = ["UK_EPR16_out_of_scope", "IAEA_GSR3_clearance"]
    results = clearance_indices(steel, names)
    assert sorted(results) == sorted(names)
    for name in names:
        assert results[name].index == clearance_index(steel, name).index
    assert clearance_indices(steel, names=tuple(names)).keys() == results.keys()
    with pytest.raises(TypeError):
        clearance_indices(steel, "UK_EPR16_out_of_scope")


def test_clearable_routes_takes_names():
    clean = Material({"Fe56": 8.4e22, "Co60": 1.0})
    names = ["UK_EPR16_out_of_scope", "IAEA_GSR3_clearance"]
    assert sorted(clearable_routes(clean, names)) == sorted(names)
    assert clearable_routes(clean, names=names[:1]) == names[:1]
    hot = Material({"Fe56": 8.4e22, "Co60": 1e15})
    assert clearable_routes(hot, names) == []


def test_to_dict_keys(steel):
    as_dict = clearance_index(steel, "UK_EPR16_out_of_scope").to_dict()
    assert set(as_dict) == {
        "limit_set",
        "material",
        "index",
        "threshold",
        "units",
        "clearable",
        "out_of_scope",
        "by_nuclide",
        "activities",
        "limits_used",
        "defaulted",
        "excluded",
        "credited",
        "uncovered",
        "unlimited",
        "gross",
        "uncovered_fraction",
    }
    assert as_dict["material"] == "steel"


def test_the_per_nuclide_options_do_not_change_a_gross_index(steel):
    """A gross limit sums activity, so there are no per-nuclide rows to adjust."""
    plain = clearance_index(steel, "UK_LLW").index
    assert plain > 0
    for options in (
        {"metal": True},
        {"apply_default_limit": False},
        {"exclude_daughters": False},
    ):
        assert clearance_index(steel, "UK_LLW", **options).index == plain


# ----------------------------------------------------------------------
# Material
# ----------------------------------------------------------------------


def test_volume_can_be_cleared(steel):
    assert steel.volume == 12.5
    assert steel.activity("Bq") > 0
    steel.volume = None
    assert steel.volume is None
    steel.volume = 3.0
    assert steel.volume == 3.0
    with pytest.raises(ValueError):
        steel.volume = 0.0
    assert steel.volume == 3.0


def test_activity_by_nuclide_needs_no_units(steel):
    by_nuclide = steel.activity(by_nuclide=True)
    assert by_nuclide == steel.specific_activity(by_nuclide=True)
    assert by_nuclide == steel.activity("Bq/g", True)
    assert sum(by_nuclide.values()) == pytest.approx(steel.activity())


# ----------------------------------------------------------------------
# DecayData
# ----------------------------------------------------------------------


def test_decay_data_equality():
    default = decay.default_decay_data()
    assert default == decay.default_decay_data()
    assert default == DecayData()
    assert hash(default) == hash(DecayData())
    changed = default.with_overrides({"Co60": 1.0})
    assert changed != default
    assert changed == default.with_overrides({"Co-60": 1.0})
    assert default != "default"


def test_a_material_reports_the_decay_data_it_was_given():
    data = DecayData().with_overrides({"Co60": 1.0})
    material = Material(STEEL, decay_data=data)
    assert material.decay_data == data
    assert Material(STEEL).decay_data == decay.default_decay_data()


# ----------------------------------------------------------------------
# copying and pickling
# ----------------------------------------------------------------------


def _roundtrips(value):
    yield "copy", copy.copy(value)
    yield "deepcopy", copy.deepcopy(value)
    for protocol in range(pickle.HIGHEST_PROTOCOL + 1):
        yield f"pickle {protocol}", pickle.loads(pickle.dumps(value, protocol))


BUILDERS = {
    "atom_counts": lambda: Material(STEEL, name="steel", density=7.9),
    "atom_densities": lambda: Material.from_atom_densities(
        {"Fe56": 0.084, "Co-60": 1e-9, "Co60": 1e-9}, volume=2.0, name="d"
    ),
    "masses": lambda: Material.from_masses({"Fe56": 1000.0, "Co60": 1e-9}, density=7.9),
    "mass_fractions": lambda: Material.from_mass_fractions({"Fe56": 99.0, "Co60": 1e-10}),
    "specific_activities": lambda: Material.from_specific_activities(
        {"Co60": 5.0, "Cs137": 2.0}, density=2.3, name="assay"
    ),
}


@pytest.mark.parametrize("basis", BUILDERS)
def test_a_material_survives_copy_and_pickle(basis):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        original = BUILDERS[basis]()
    with warnings.catch_warnings():
        # Rebuilding must not repeat the truncated-inventory warning.
        warnings.simplefilter("error")
        copies = list(_roundtrips(original))
    for how, clone in copies:
        assert clone is not original, how
        assert clone.name == original.name, how
        assert clone.volume == original.volume, how
        assert clone.nuclides == original.nuclides, how
        assert clone.specific_activity(by_nuclide=True) == original.specific_activity(
            by_nuclide=True
        ), how
        assert clone.decay_data == original.decay_data, how
        if basis in ("atom_counts", "atom_densities", "masses", "specific_activities"):
            assert clone.density == original.density, how
        result = clearance_index(clone, "UK_EPR16_out_of_scope")
        assert result == clearance_index(original, "UK_EPR16_out_of_scope"), how


def test_a_copied_material_is_independent(steel):
    clone = copy.copy(steel)
    clone.name = "other"
    clone.volume = 1.0
    assert (steel.name, steel.volume) == ("steel", 12.5)


def test_a_material_keeps_custom_decay_data_through_pickle():
    data = DecayData().with_overrides({"Co60": 1.0e6})
    original = Material(STEEL, decay_data=data)
    clone = pickle.loads(pickle.dumps(original))
    assert clone.decay_data == data
    assert clone.specific_activity() == original.specific_activity()
    assert clone.specific_activity() != Material(STEEL).specific_activity()


@pytest.mark.parametrize("name", limit_sets())
def test_every_shipped_limit_set_survives_copy_and_pickle(name):
    original = get_limit_set(name)
    for how, clone in _roundtrips(original):
        assert clone == original, how
        assert hash(clone) == hash(original), how
        assert repr(clone) == repr(original), how


def test_a_custom_limit_set_survives_pickle():
    original = LimitSet(
        "PICKLED",
        "label",
        "Ci/m3",
        {"Sr-90": 1.0, "U238": 5.0, "U238_sec": 0.5},
        "UK",
        0.01,
        ["H-3"],
        {"Sr90": ["Y90"]},
        {"U238": ["Th234", "Pa234_m1", "U234"]},
        {"Sr90": 0.5},
        {"Co60": 2.0},
        {"Pu239": 100.0},
        {"U238": 50.0},
        "nrc_short_lived_class_a",
        100.0,
        2.0,
        "source",
        "https://example.org",
        "2026-01-01",
        "notes",
    )
    clone = pickle.loads(pickle.dumps(original))
    assert clone == original
    assert clone.notes == "notes"
    assert clone.dynamic_rule == "nrc_short_lived_class_a"
    assert clone.secular_equilibrium_sec == original.secular_equilibrium_sec


def test_decay_data_survives_copy_and_pickle():
    default = decay.default_decay_data()
    custom = default.with_overrides({"Co60": 12.0, "Cs137": None})
    for original in (default, custom):
        for how, clone in _roundtrips(original):
            assert clone == original, how
    clone = pickle.loads(pickle.dumps(custom))
    assert clone.half_life("Co60") == 12.0
    assert clone.half_life("Cs137") is None
    # The shared default is pickled by reference, not as two 3000-entry tables.
    assert len(pickle.dumps(default)) < 200


def test_results_survive_copy_and_pickle(steel):
    for name in ("UK_EPR16_out_of_scope", "UK_LLW", "IAEA_GSR3_clearance"):
        original = clearance_index(steel, name)
        for how, clone in _roundtrips(original):
            assert clone == original, how
            assert clone.to_dict() == original.to_dict(), how
            assert list(clone.by_nuclide) == list(original.by_nuclide), how
            assert str(clone) == str(original), how
    assert clearance_index(steel, "UK_LLW") != clearance_index(steel, "UK_VLLW")


def test_uk_waste_category_survives_copy_and_pickle(steel):
    original = uk_waste_category(steel)
    for how, clone in _roundtrips(original):
        assert clone == original, how
        assert clone.category == original.category, how
        assert clone.reason == original.reason, how
        assert clone.total == original.total, how


def test_results_cross_a_process_boundary(steel):
    """What pickling is for: a worker process sending its answer back."""
    import multiprocessing

    context = multiprocessing.get_context("spawn")
    with context.Pool(1) as pool:
        result = pool.apply(clearance_index, (steel, "UK_EPR16_out_of_scope"))
    assert result == clearance_index(steel, "UK_EPR16_out_of_scope")


# ----------------------------------------------------------------------
# the package
# ----------------------------------------------------------------------


def test_everything_in_all_is_importable():
    for name in rmcf.__all__:
        assert hasattr(rmcf, name), name
    for module in (rmcf.limits, rmcf.decay, rmcf.nuclide, rmcf.index, rmcf.material):
        for name in module.__all__:
            assert hasattr(module, name), f"{module.__name__}.{name}"


def test_the_openmc_entry_points_are_top_level():
    from radiological_material_clearance_finder import openmc_interop

    assert rmcf.from_openmc_material is openmc_interop.from_openmc_material
    assert rmcf.from_depletion_results is openmc_interop.from_depletion_results
    assert "from_openmc_material" in rmcf.__all__
    assert rmcf.default_decay_data is decay.default_decay_data
    assert rmcf.is_radioactive("Co60") and not rmcf.is_radioactive("Fe56")


def test_version_is_a_string():
    assert isinstance(rmcf.__version__, str) and rmcf.__version__


def test_exception_text_does_not_depend_on_the_callers_globals(tmp_path):
    """A script that rebinds builtins at top level can still print the errors."""
    script = tmp_path / "shadow.py"
    script.write_text(
        "import radiological_material_clearance_finder as rmcf\n"
        "str = 'x'\n"
        "len = 3\n"
        "isinstance = None\n"
        "KeyError = None\n"
        "for call in (lambda: rmcf.get_limit_set('nope'), lambda: rmcf.half_life('Fe100')):\n"
        "    try:\n"
        "        call()\n"
        "    except LookupError as error:\n"
        "        text = format(error)\n"
        "        assert text and not text.startswith((\"'\", '\"')), text\n"
        "        print(text)\n"
        "    else:\n"
        "        raise SystemExit('no error raised')\n"
    )
    done = subprocess.run(
        [sys.executable, str(script)], capture_output=True, text=True, check=False
    )
    assert done.returncode == 0, done.stderr
    assert len(done.stdout.splitlines()) >= 2


def test_len_counts_per_gram_limits_as_the_repr_does():
    nrc = get_limit_set("NRC_long")
    assert nrc.limits_per_gram
    assert len(nrc) == len(set(nrc.limits) | set(nrc.limits_per_gram))
    assert f"{len(nrc)} nuclides" in repr(nrc)
    assert bool(nrc) is True


def test_a_missing_chain_file_is_file_not_found(tmp_path):
    missing = tmp_path / "no_such_chain.xml"
    with pytest.raises(FileNotFoundError) as caught:
        DecayData.from_chain_xml(missing)
    assert caught.value.errno == errno.ENOENT
    assert caught.value.filename == str(missing)
    # A directory is another OSError subclass, picked from the errno.
    with pytest.raises(OSError) as caught:
        DecayData.from_chain_xml(tmp_path)
    assert caught.value.errno is not None
    # Unreadable content is still the documented ValueError.
    garbage = tmp_path / "garbage.xml"
    garbage.write_bytes(b"\xff\xfe\x00not text")
    with pytest.raises(ValueError):
        DecayData.from_chain_xml(garbage)


def test_nothing_to_assess_is_an_error_for_many_sets_as_it_is_for_one():
    for material in (Material.from_specific_activities({}), Material({"Fe56": 0.0})):
        with pytest.raises(rmcf.InsufficientDataError):
            clearance_index(material, "IAEA_GSR3_clearance")
        with pytest.raises(rmcf.InsufficientDataError):
            clearance_indices(material)
        with pytest.raises(rmcf.InsufficientDataError):
            clearable_routes(material)
    # A set needing a density the material lacks is still only skipped.
    no_density = Material.from_specific_activities({"Co60": 0.001})
    assert list(clearance_indices(no_density, ["IAEA_GSR3_clearance", "NRC_long"])) == [
        "IAEA_GSR3_clearance"
    ]


def test_a_zero_amount_entry_does_not_change_the_scope_test():
    short = {"Fe56": 1e22, "N16": 1e3}
    assert clearance_index(Material(short), "UK_EPR16_out_of_scope").out_of_scope
    listed = Material({**short, "Co60": 0.0})
    assert clearance_index(listed, "UK_EPR16_out_of_scope").out_of_scope
    absent = Material({"Fe56": 1e22, "N16": 0.0})
    assert not clearance_index(absent, "UK_EPR16_out_of_scope").out_of_scope

"""The type stubs describe the extension that is actually built.

The stubs are hand written, so a function added to or renamed in the bindings
would otherwise leave them silently stale: type checkers would reject working
code, and the API reference, which takes its signatures from the stubs, would
document something that does not exist.

Module-level functions, constructors and methods are all compared, by parameter
name, by kind (positional or keyword-only) and by default, so moving a parameter
or the ``*`` in a signature fails here rather than in a caller's code. A class
is stubbed with an ``__init__`` exactly when it can be constructed, and every
class, the exceptions included, with the bases it really has.
"""
import ast
import inspect
from pathlib import Path

import pytest

from radiological_material_clearance_finder import _core

#: Next to the extension, so this checks the stub a wheel actually ships.
STUB = Path(_core.__file__).with_name("_core.pyi")
TREE = ast.parse(STUB.read_text())

#: A default the other side does not spell out: ``...`` in the stub, or a value
#: the extension cannot show in its text signature.
UNSTATED = object()


def _stub_names():
    names = set()
    for node in TREE.body:
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
            names.add(node.name)
        elif isinstance(node, ast.AnnAssign):
            names.add(node.target.id)
    return names


def _runtime_names():
    return {name for name in vars(_core) if not name.startswith("_") or name == "__version__"}


def _is_overload(node):
    return any(isinstance(d, ast.Name) and d.id == "overload" for d in node.decorator_list)


def _is_static(node):
    return any(isinstance(d, ast.Name) and d.id == "staticmethod" for d in node.decorator_list)


def _is_property(node):
    return any(isinstance(d, ast.Name) and d.id == "property" for d in node.decorator_list)


def _literal(node):
    if node is None:
        return inspect.Parameter.empty
    try:
        value = ast.literal_eval(node)
    except ValueError:
        return UNSTATED
    return UNSTATED if value is Ellipsis else value


def _stubbed(node, drop_self):
    """``(name, keyword_only, default)`` for each parameter of a stub function."""
    args = node.args
    positional = args.posonlyargs + args.args
    defaults = [None] * (len(positional) - len(args.defaults)) + list(args.defaults)
    out = [(a.arg, False, _literal(d)) for a, d in zip(positional, defaults)]
    out += [(a.arg, True, _literal(d)) for a, d in zip(args.kwonlyargs, args.kw_defaults)]
    return out[1:] if drop_self else out


def _actual(function, drop_self):
    """The same triples for a function of the extension."""
    out = []
    for parameter in inspect.signature(function).parameters.values():
        default = parameter.default
        if default is Ellipsis:
            default = UNSTATED
        out.append((parameter.name, parameter.kind is parameter.KEYWORD_ONLY, default))
    return out[1:] if drop_self else out


def _compare(stubbed, actual, where, names_only=False):
    assert [p[0] for p in stubbed] == [p[0] for p in actual], f"{where}: parameter names"
    if names_only:
        return
    for (name, stub_kw, stub_default), (_, real_kw, real_default) in zip(stubbed, actual):
        assert stub_kw == real_kw, f"{where}: {name} is keyword-only on one side only"
        empty = inspect.Parameter.empty
        assert (stub_default is empty) == (real_default is empty), (
            f"{where}: {name} has a default on one side only"
        )
        if UNSTATED in (stub_default, real_default):
            continue
        assert stub_default == real_default, f"{where}: default of {name}"


def _functions():
    return [node for node in TREE.body if isinstance(node, ast.FunctionDef)]


def _classes():
    """Stubbed classes other than the exceptions, which add no methods."""
    return [
        node
        for node in TREE.body
        if isinstance(node, ast.ClassDef)
        and not issubclass(getattr(_core, node.name), BaseException)
    ]


def _all_classes():
    return [node for node in TREE.body if isinstance(node, ast.ClassDef)]


def _constructible(cls):
    """Whether the extension gives the class a constructor of its own.

    A pyo3 class with a ``#[new]`` defines ``__new__``. One without inherits
    ``object``'s and raises ``TypeError: No constructor defined`` when called.
    """
    return "__new__" in vars(cls)


def _has_init(node):
    return any(isinstance(m, ast.FunctionDef) and m.name == "__init__" for m in node.body)


def test_the_stub_names_exactly_what_the_extension_exports():
    stub, runtime = _stub_names(), _runtime_names()
    assert stub - runtime == set(), "in the stub but not the extension"
    assert runtime - stub == set(), "in the extension but not the stub"


@pytest.mark.parametrize("node", _functions(), ids=lambda node: node.name)
def test_function_parameters_match(node):
    _compare(_stubbed(node, False), _actual(getattr(_core, node.name), False), node.name)


@pytest.mark.parametrize("node", _classes(), ids=lambda node: node.name)
def test_class_members_match(node):
    """Every public attribute and method is stubbed, and nothing extra is."""
    cls = getattr(_core, node.name)
    stubbed = set()
    for member in node.body:
        if isinstance(member, ast.FunctionDef):
            stubbed.add(member.name)
        elif isinstance(member, ast.AnnAssign):
            stubbed.add(member.target.id)
    runtime = {name for name in dir(cls) if not name.startswith("_")}
    public = {name for name in stubbed if not name.startswith("_")}
    assert public - runtime == set(), f"{node.name}: in the stub but not the class"
    assert runtime - public == set(), f"{node.name}: in the class but not the stub"
    for name in stubbed - public - {"__init__"}:
        assert name in vars(cls), f"{node.name}.{name} is stubbed but not defined"


@pytest.mark.parametrize("node", _classes(), ids=lambda node: node.name)
def test_a_class_has_a_stubbed_constructor_exactly_when_it_can_be_constructed(node):
    """test_method_parameters_match only compares an ``__init__`` that is there."""
    cls = getattr(_core, node.name)
    if _constructible(cls):
        assert _has_init(node), f"{node.name} can be constructed but the stub has no __init__"
    else:
        assert not _has_init(node), f"{node.name} is stubbed with an __init__ it does not have"
        with pytest.raises(TypeError):
            cls()


@pytest.mark.parametrize("node", _all_classes(), ids=lambda node: node.name)
def test_class_bases_match(node):
    """Above all the exceptions: ``except KeyError`` must catch what the stub says it does."""
    cls = getattr(_core, node.name)
    stubbed = [ast.unparse(base) for base in node.bases]
    actual = [base.__name__ for base in cls.__bases__ if base is not object]
    assert not node.keywords, f"{node.name}: the stub passes class keywords"
    assert stubbed == actual, f"{node.name}: bases"


@pytest.mark.parametrize("node", _classes(), ids=lambda node: node.name)
def test_method_parameters_match(node):
    cls = getattr(_core, node.name)
    for member in node.body:
        if not isinstance(member, ast.FunctionDef) or _is_property(member):
            continue
        where = f"{node.name}.{member.name}"
        if member.name == "__init__":
            # The class's own signature is the constructor's, without self.
            _compare(_stubbed(member, True), _actual(cls, False), where)
            continue
        if member.name.startswith("__"):
            # Slot wrappers, whose parameter names are CPython's own. That they
            # exist is checked by test_class_members_match.
            continue
        static = _is_static(member)
        _compare(
            _stubbed(member, not static),
            _actual(getattr(cls, member.name), not static),
            where,
            # Overloads split one signature into several narrower ones, so only
            # the names can be held against the single real signature.
            names_only=_is_overload(member),
        )


@pytest.mark.parametrize("node", _classes(), ids=lambda node: node.name)
def test_properties_are_properties(node):
    cls = getattr(_core, node.name)
    for member in node.body:
        if isinstance(member, ast.FunctionDef) and _is_property(member):
            assert not callable(vars(cls)[member.name]), f"{node.name}.{member.name}"


def test_the_comparison_notices_a_moved_parameter():
    """The check above has to be able to fail, or it protects nothing."""
    real = _actual(_core.LimitSet, False)
    moved = [real[0], real[1], real[2], real[-1], *real[3:-1]]
    with pytest.raises(AssertionError):
        _compare(moved, real, "LimitSet")
    keyword_only = [(name, True, default) for name, _, default in real]
    with pytest.raises(AssertionError):
        _compare(keyword_only, real, "LimitSet")

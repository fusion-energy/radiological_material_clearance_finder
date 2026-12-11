"""Shared helpers for parsing regulatory tables out of official sources.

Each source writes its numbers differently and none of them fail loudly when
misread, so the parsing of a value is kept in one place with an assertion that
the result looks like a regulatory limit.
"""
from __future__ import annotations

import html
import re
import time
import urllib.error
import urllib.request
from pathlib import Path

# legislation.gov.uk marks exponents with <Superior>, so 10^2 is
# "10<Superior>2</Superior>", and HTML sources use <sup>. Flattening tags first
# would turn either into "102", so both become "^2" before tags are dropped. A
# footnote reference written as a superscript then reads as "1 E+3^1", which
# parse_value refuses, rather than as the plausible looking 1e31.
#
# The revised (as amended) legislation.gov.uk XML prefixes the same elements
# with a namespace, <leg:Superior> and <xhtml:tr>, where the as-made XML does
# not, so every pattern allows an optional prefix.
_NS = r"(?:[A-Za-z][\w.-]*:)?"
_SUPERIOR = re.compile(rf"<{_NS}(?:Superior|sup)\b[^>]*>(.*?)</{_NS}(?:Superior|sup)>", re.S)
_TAG = re.compile(r"<[^>]+>")
_TABULAR = re.compile(rf"<{_NS}Tabular\b[^>]*>(.*?)</{_NS}Tabular>", re.S)
_NUMBER = re.compile(rf"<{_NS}Number>(.*?)</{_NS}Number>", re.S)
_TITLE = re.compile(rf"<{_NS}Title>(.*?)</{_NS}Title>", re.S)
_ROW = re.compile(rf"<{_NS}tr\b[^>]*>(.*?)</{_NS}tr>", re.S)
_CELL = re.compile(rf"<{_NS}t[dh]\b[^>]*>(.*?)</{_NS}t[dh]>", re.S)

# 1 x 10^6, 1 × 10^6, 4 x 10^5, or a bare 10^-2
_TIMES_POWER = re.compile(r"^([\d.,]+)\s*[x×]\s*10\^(-?\d+)$")
_POWER = re.compile(r"^10\^(-?\d+)$")


def clean(fragment: str) -> str:
    """Flatten a markup fragment to text, preserving exponents as ``^n``."""
    text = _SUPERIOR.sub(lambda m: "^" + _TAG.sub("", m.group(1)).strip(), fragment)
    text = _TAG.sub("", text)
    text = html.unescape(text)
    # Non-breaking spaces are used as thousands separators, and an en dash is
    # used for a negative exponent in some sources.
    text = text.replace(" ", " ").replace("–", "-").replace("−", "-")
    return re.sub(r"\s+", " ", text).strip()


def tabulars(document: str) -> list[tuple[str, str, str]]:
    """Return ``(number, title, body)`` for each ``<Tabular>`` in the document."""
    out = []
    for match in _TABULAR.finditer(document):
        body = match.group(1)
        number = _NUMBER.search(body)
        title = _TITLE.search(body)
        out.append(
            (
                clean(number.group(1)) if number else "",
                clean(title.group(1)) if title else "",
                body,
            )
        )
    return out


def rows(table_body: str) -> list[list[str]]:
    """Return the cleaned cells of each row in a table."""
    return [[clean(cell) for cell in _CELL.findall(row)] for row in _ROW.findall(table_body)]


def parse_value(text: str, *, decimal_comma: bool = False) -> float | None:
    """Read a regulatory limit, returning ``None`` when the cell holds no number.

    Handles the notations these sources actually use: ``10^2``, ``4 x 10^5``,
    ``1 × 10^6``, plain decimals, comma decimal separators and space or
    non-breaking-space thousands separators.

    Args:
        text: The cleaned cell text.
        decimal_comma: Read ``0,1`` as 0.1, as EUR-Lex writes it.

    Raises:
        ValueError: If the cell holds something numeric-looking that does not
            parse, since silently skipping it would drop a real limit.
    """
    value = text.strip()
    if not value or value.lower() in {"no limit", "none", "-", "—", "not applicable"}:
        return None

    if decimal_comma:
        # "1 000,5" -> "1000.5". Thousands separators are spaces here, so they
        # can be removed before the comma becomes a point.
        value = value.replace(" ", "").replace(",", ".")
    else:
        value = re.sub(r"(?<=\d) (?=\d\d\d\b)", "", value)

    # The German source writes powers as "1 E-1" with a space before the E.
    value = re.sub(r"(?<=[\d.])\s*[Ee]\s*([+-]?\d+)$", r"e\1", value)

    match = _POWER.match(value)
    if match:
        return 10.0 ** int(match.group(1))
    match = _TIMES_POWER.match(value)
    if match:
        return float(match.group(1)) * 10.0 ** int(match.group(2))
    try:
        return float(value)
    except ValueError:
        if re.search(r"\d", value):
            raise ValueError(f"cannot read {text!r} as a limit") from None
        return None


def check_regulatory(values: dict[str, float], label: str) -> None:
    """Assert every limit is a single significant figure times a power of ten.

    These regulations tabulate values of that shape without exception, so a
    value like 102 (which is what 10^2 becomes when superscript markup is
    flattened) means the parse went wrong. Catching it here is the difference
    between a wrong table and a loud failure.
    """
    import math

    bad = []
    for name, value in values.items():
        if value <= 0:
            bad.append((name, value))
            continue
        exponent = math.floor(math.log10(value))
        mantissa = value / 10.0 ** exponent
        if abs(mantissa - round(mantissa)) > 1e-9 or not 1 <= round(mantissa) <= 9:
            bad.append((name, value))
    if bad:
        raise ValueError(
            f"{label}: {len(bad)} limit(s) are not one significant figure times a "
            f"power of ten, which usually means superscript markup was flattened: "
            f"{bad[:8]}"
        )


#: Sent on every fetch. Some of these services answer differently, or not at
#: all, without a browser user agent.
USER_AGENT = "Mozilla/5.0 (compatible; radiological-material-clearance-finder)"


def fetch(
    url: str,
    *,
    timeout: float = 120.0,
    attempts: int = 4,
    encoding: str = "utf-8",
    headers: dict[str, str] | None = None,
) -> str:
    """Fetch a regulatory source, retrying on transient failures.

    These are government and institutional sites, and reaching them from a CI
    runner is markedly less reliable than from a workstation: some rate limit,
    some answer slowly, and at least one appears to treat cloud address ranges
    differently. A single timeout should not be reported as a change in the law,
    so this retries with a widening delay before giving up.

    Args:
        url: The source to fetch.
        timeout: Seconds to wait for each individual attempt.
        attempts: How many times to try before raising.
        encoding: Character set of the response. The German source is
            ISO-8859-1 and decoding it as UTF-8 fails on the first umlaut.
        headers: Extra request headers, for a service that picks the format
            by content negotiation.

    Returns:
        The decoded body.

    Raises:
        RuntimeError: If every attempt fails, naming the URL and the last error.
    """
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, **(headers or {})})
    last = None
    for attempt in range(1, attempts + 1):
        try:
            with urllib.request.urlopen(request, timeout=timeout) as handle:
                return handle.read().decode(encoding, errors="replace")
        except (urllib.error.URLError, TimeoutError, OSError) as error:
            last = error
            if attempt < attempts:
                delay = 5 * attempt
                print(f"  attempt {attempt}/{attempts} for {url} failed ({error}), "
                      f"retrying in {delay}s")
                time.sleep(delay)
    raise RuntimeError(f"could not fetch {url} after {attempts} attempts: {last}")


def portable_origin(path: Path, package: str = "openmc") -> str:
    """Name a local source file without the machine it was read on.

    The tables are compiled into the library, so a provenance string holding an
    absolute path puts a developer's home directory into every shipped binary,
    which is both a leak and meaningless to anyone else. The part below the
    package directory, such as ``openmc/data/half_life.json``, is what a reader
    can find in their own checkout. A path outside any such package keeps only
    its file name.
    """
    parts = Path(path).parts
    if package in parts:
        last = len(parts) - 1 - parts[::-1].index(package)
        return "/".join(parts[last:])
    return Path(path).name


# ----------------------------------------------------------------------
# nuclide names
# ----------------------------------------------------------------------

#: Names a regulation uses for a state other than the one the name now denotes.
#:
#: The tables that descend from the IAEA Basic Safety Standards carry the
#: nuclide list of ICRP Publication 38, in which "Nb-98" is the 51.3 minute
#: state. Current evaluations call that state Nb-98m and give the name Nb-98 to
#: the 2.86 second ground state, which no regulation has any reason to list. The
#: German StrlSchV, which was re-keyed, lists the same value under Nb-98m. Left
#: alone, the row lands on the 2.86 s state and the state the regulation means
#: has no limit at all.
#:
#: This is a reading of a name, not of a value, and it is kept as an explicit
#: list so that every entry can be checked rather than a rule that guesses.
REGULATORY_ALIASES = {"Nb98": "Nb98_m1"}

#: A cell that starts like "Co-60" or "Ag-108m". Used only to decide whether a
#: row that failed to parse deserves a loud failure.
_LOOKS_LIKE_NUCLIDE = re.compile(r"^[A-Z][a-z]?-\d{1,3}")


def looks_like_nuclide(cell: str) -> bool:
    """Whether a cell reads like a nuclide name, parseable or not."""
    return bool(_LOOKS_LIKE_NUCLIDE.match(cell.strip()))


class Skipped:
    """Rows a builder passed over because the first cell is not a nuclide.

    Every builder skips header rows, footnotes and prose this way, and that is
    right. The danger is a real row skipped for the same reason: a name written
    in a form the parser does not know drops its limit without a trace, and the
    only thing that would notice is a row count taken from the parser's own
    output. So the skipped cells are collected, printed, and any that reads
    like a nuclide fails the build unless it is on the builder's own list of
    known non-nuclides.
    """

    def __init__(self, label: str, known: tuple[str, ...] = ()):
        self.label = label
        self.known = known
        self.cells: list[str] = []

    def add(self, cell: str) -> None:
        cell = cell.strip()
        if cell and cell not in self.cells:
            self.cells.append(cell)

    def suspicious(self) -> list[str]:
        return [
            cell for cell in self.cells
            if looks_like_nuclide(cell) and not any(k in cell for k in self.known)
        ]

    def report(self) -> None:
        """Print what was skipped, and fail on anything that reads like a nuclide."""
        suspicious = self.suspicious()
        print(f"{self.label}: skipped {len(self.cells)} distinct non-nuclide "
              f"cell(s), {len(suspicious)} of which read like a nuclide")
        if suspicious:
            raise SystemExit(
                f"{self.label}: {len(suspicious)} cell(s) start with what reads like "
                f"a nuclide name but could not be parsed, so their limits would be "
                f"dropped silently: {suspicious[:12]}"
            )


def read_nuclide(cell: str, skipped: Skipped | None = None) -> tuple[str, str | None]:
    """Read a regulatory nuclide name, applying `REGULATORY_ALIASES`.

    Returns:
        ``(canonical name, marker)`` as ``nuclide.parse_regulatory`` does.

    Raises:
        NuclideNameError: If the cell is not a nuclide. The cell is recorded in
            ``skipped`` first, so the caller's ``continue`` leaves a trace.
    """
    from radiological_material_clearance_finder import nuclide as nuc

    try:
        name, marker = nuc.parse_regulatory(cell)
    except nuc.NuclideNameError:
        if skipped is not None:
            skipped.add(cell)
        raise
    return REGULATORY_ALIASES.get(name, name), marker


def checkout_half_lives() -> dict[str, float]:
    """Half-lives in seconds from this checkout's ``half_life.json``.

    Read from the file rather than through the installed package, so a builder's
    output depends on the checkout it sits in and not on whichever wheel happens
    to be installed.
    """
    import json

    path = (
        Path(__file__).resolve().parents[1]
        / "crates" / "radiological-material-clearance-finder" / "data" / "half_life.json"
    )
    return json.loads(path.read_text())["values"]


def check_isomer_states(names, label: str) -> list[str]:
    """Report listed states that look like the wrong member of an isomer pair.

    A regulation lists a nuclide because it lasts long enough to matter, so a
    listed state that lasts under ten minutes, and a hundredth as long as an
    unlisted isomer of the same nuclide, is more likely a naming difference than
    a real choice. Longer lived pairs are left alone, since tables do list the
    74 day Ir-192 without its 241 year isomer on purpose. Nb-98 in
    the BSS family of tables is the known case and is handled by
    `REGULATORY_ALIASES`. Anything this prints is a candidate for that list,
    to be checked against the source by a person, and is not changed here.
    """
    half_lives = checkout_half_lives()
    names = {name for name in names if not name.endswith("_sec")}
    flagged = []
    for name in sorted(names):
        own = half_lives.get(name)
        if own is None or own >= 600.0:
            continue
        base = name.split("_m")[0]
        for sibling in (base, f"{base}_m1", f"{base}_m2"):
            if sibling == name or sibling in names:
                continue
            other = half_lives.get(sibling)
            if other is not None and other >= 600.0 and other > 100.0 * own:
                flagged.append(
                    f"{name} ({own:.3g} s) is listed but {sibling} ({other:.3g} s) is not"
                )
    if flagged:
        print(f"{label}: {len(flagged)} listed state(s) last under ten minutes while "
              f"an unlisted isomer lasts far longer, check the naming against the source:")
        for line in flagged:
            print(f"    {line}")
    return flagged


def check_heading(cells: list[str], column: int, fragments: tuple[str, ...], label: str) -> None:
    """Confirm a header cell still says what the column is read as.

    A column picked by position reads a full, plausible, wrong table the day a
    column is inserted upstream. The heading is the only thing tying an index to
    its meaning.
    """
    found = cells[column].lower() if len(cells) > column else ""
    missing = [f for f in fragments if f.lower() not in found]
    if missing:
        raise SystemExit(
            f"{label}: column {column} is expected to be headed with {fragments!r} "
            f"but its heading is {found!r}. The source layout has changed, so "
            f"reading it by position would take values from the wrong column."
        )


def retrieved_date(path: Path, set_name: str, downloaded: bool) -> str:
    """The date to record as when a set's source was read.

    Only a download is a retrieval. A build from a cached copy, or from values
    held in the script, keeps the date already recorded, so that re-running a
    builder offline does not claim the source was re-read today and does not
    churn the file.
    """
    import json
    from datetime import date

    if not downloaded and Path(path).exists():
        try:
            for entry in json.loads(Path(path).read_text()).get("sets", []):
                if entry.get("name") == set_name and entry.get("retrieved"):
                    return entry["retrieved"]
        except (ValueError, OSError):
            pass
    return date.today().isoformat()

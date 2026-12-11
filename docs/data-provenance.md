# Where the data comes from

Every limit in this package is written by a script in `tools/`, and each limit
set records the source, the URL and the date it was retrieved. Most are parsed
from the regulator's own publication. Three are not, and the difference matters
when deciding how far to trust a number:

- the `NRC_*` sets and the lower bounds of `Fetter` are extracted from the
  source of OpenMC's `waste.py`, which is a transcription of 10 CFR 61.55 and of
  the Fetter paper, not the regulation itself. The Fetter set is then reconciled
  with the paper.
- `UK_LLW` and `UK_VLLW` are four thresholds stated in the prose of a policy
  document, typed into the build script by hand.


```python
from radiological_material_clearance_finder import get_limit_set

limit_set = get_limit_set("StrlSchV_unrestricted")
limit_set.source     # 'Strahlenschutzverordnung (StrlSchV) 2018, Anlage 4 Tabelle 1, Spalte 3'
limit_set.url        # 'https://www.gesetze-im-internet.de/strlschv_2018/anlage_4.html'
limit_set.retrieved  # ISO date
```

Nothing reaches the network at runtime. The tables are shipped as JSON inside the
package.

## The sources

| Sets | Source | How it is read |
| --- | --- | --- |
| `UK_EPR16_*` | Environmental Permitting (England and Wales) Regulations 2016, Schedule 23, as amended | XML of the revised text from legislation.gov.uk |
| `UK_IRR17_*` | Ionising Radiations Regulations 2017, Schedule 7 | XML from legislation.gov.uk |
| `UK_LLW`, `UK_VLLW` | UK solid LLW policy (Defra, DTI and the Devolved Administrations, 2007) | four thresholds stated in prose, held in the build script |
| `StrlSchV_*` | Strahlenschutzverordnung 2018, Anlage 4 | HTML from gesetze-im-internet.de |
| `EU_BSS_clearance` | Council Directive 2013/59/Euratom, Annex VII Table A Parts 1 and 2 | consolidated XHTML from EUR-Lex, or the same text from the Publications Office when EUR-Lex declines an automated request |
| `IAEA_GSR3_clearance` | IAEA GSR Part 3, Schedule I Tables I.2 and I.3 | PDF, via `pdftotext -layout` |
| `NRC_*` | 10 CFR 61.55 | extracted from OpenMC's `waste.py` with `ast` |
| `Fetter` | Fetter et al. (1990), Table 2 | lower bounds extracted from OpenMC's `waste.py`, then checked against and completed from the paper's PDF |

Decay data is ENDF/B-VIII.0 half-lives, AME2020 atomic masses, and alpha
branching fractions from the IAEA Nuclear Data Section for ground states and
from the ENDF/B decay sublibrary, as carried by an OpenMC depletion chain, for
metastable states and for ground states the IAEA table gives no alpha intensity.

### Half-lives ENDF/B-VIII.0 does not supply

AME2020 gives a mass to 4294 nuclides and ENDF/B-VIII.0 evaluates the decay of
3561, and the library reads a nuclide with a mass and no half-life as stable.
That is right for about 250 of the 733 in between. `build_decay_data.py` sorts
all of them against the IAEA Livechart ground state table, and records the
result in `half_life.json`:

| What the Livechart table says | Count | What the library does |
|---|---|---|
| a measured half-life | 185 | takes it; the nuclides are named in `gap_filled` |
| `STABLE` | 243 | stable |
| a natural isotopic abundance, with a half-life or a lower bound | 14 | stable, as ENDF/B-VIII.0 has them |
| only a bound on the half-life | 69 | named in `unmeasured` |
| no half-life at all | 86 | named in `unmeasured` |
| nothing: the nuclide is not listed | 136 | named in `unmeasured` |

Os-197, 2.8 minutes, is one of the 185. No ENDF/B-VIII.0 value is changed by
this, and a nuclide ENDF evaluates keeps its value whatever Livechart says,
W-186 included, which Livechart calls stable.

The 14 are Ba-132, Ce-138, Ce-142, Cr-50, Eu-151, Os-184, Se-82, Te-123,
Te-130, W-183, Xe-124, Xe-134, Xe-136 and Zn-70. Xe-136 and Se-82 have measured
double beta half-lives of 2e21 and 1e20 years. They stay stable because that
is how ENDF/B-VIII.0 has them, their activity is far below anything a limit
could register, and a radioactive nuclide no table lists is reported as
uncovered activity.

The 291 nuclides in `unmeasured` are radioactive and have no half-life to
compute an activity from. A bound is not a measurement: most of the 69 are
`> 160 ns` to `> 640 ns`, the flight time of a fragment separator, which says
the nuclide lived long enough to be seen. Looking one up raises
`UnknownNuclideError`, saying no half-life has been measured, where it used to
return stable. W-193, Ir-200, Pb-216 and Am-228 are among them. Supply a value,
or `None` for stable, with `DecayData.with_overrides` if you have one.

`tests/data/stable_nuclides.json` holds the 243 and the 14, written by the same
build, and `test_data_integrity.py` checks that every nuclide with a mass and
no half-life is in it or in `unmeasured`.

### Half-lives that depart from ENDF/B-VIII.0

One does, set in the `OVERRIDES` table of `build_decay_data.py` and recorded
with its reference in `_overrides` in `half_life.json`:

| Nuclide | ENDF/B-VIII.0 | Used | Reference |
|---|---|---|---|
| Fe-60 | 1.5e6 y | 2.62e6 y | Rugel et al., Phys. Rev. Lett. 103, 072502 (2009), as adopted by NUBASE2020 and ENSDF |

With the older value an activity worked out from an atom count is 1.75 times
too high. The build stops unless the override agrees with the Livechart table.
OpenMC's `openmc.data.half_life` returns the ENDF value, so an Fe-60 activity
computed from atoms here is 0.57 of OpenMC's. To reproduce OpenMC exactly, pass
`DecayData().with_overrides({"Fe60": 4.73364e13})` or a chain file.

### Alpha fractions

The Livechart ground state table prints a branching percentage with nothing to
say whether it is a measurement or a bound. Three values that are upper limits,
or contradict themselves, are set to zero in the `OVERRIDES` table of
`build_decay_modes.py`, each with its reason, and recorded in `_overrides` in
`alpha_fraction.json`: Pb-202 (listed as alpha 1%, which is the limit < 1%),
Re-187 (0.0001%, the limit < 0.0001%) and Ra-229 (listed as beta 100% and
alpha 100%). No alpha decay has been observed for any of them.

An alpha branch listed with no intensity is not read as a value. The ENDF/B
chain decides where it covers the nuclide, and what the other branches leave
over is used only where it does not. That moved Tl-186 from 1.0 to 6e-5 and
Tl-183 from 1.0 to 0.5.

Five nuclides with a half-life have no entry: Bk-233, Db-266, Db-268, F-13 and
Po-222. ENDF/B does not evaluate them and the Livechart table gives no usable
decay mode, so they are named in `_unquantified` and, like any nuclide with no
entry, count against the alpha limit and the beta or gamma limit both.

### The UK table is the one in force

`UK_EPR16_*` is built from the revised text of the regulations, at
`legislation.gov.uk/uksi/2016/1154`. It was first built from the draft
instrument, `ukdsi/2016/9780111150184`, which is not the law: S.I. 2018/428
substituted Table 2 outright on 2 May 2018 and changed figures in Tables 1, 5
and 8. The draft's Table 2 differs from the one in force in 177 of 282 values,
mostly by being ten times stricter, but it was ten times too lenient for
I-129, Ru-106, Sb-125, Zn-65 and five others.

### Names that have changed meaning

A regulatory table names a nuclide and nothing more, and for a handful of
isomer pairs the name now denotes a different state from the one it did when
the list was drawn up. Keyed by name alone, the limit lands on a state nobody
meant and the state that was meant has no limit.

- Where a table prints half-lives, they settle it. StrlSchV Anlage 4 prints
  "Rh-102" as 2.9 a and "Rh-102m" as 207 d, the reverse of current evaluations,
  and Fetter's Table 2 prints "Hf-178m" as 31 y, "Ir-192m" as 241 y and
  "Eu-150m" as 36 y, which are Hf-178m2, Ir-192m2 and the Eu-150 ground state.
  Each of those rows is keyed to the state its half-life identifies.
- Where a table prints no half-life, only one case is corrected: "Nb-98" in the
  IAEA, EU and UK tables is keyed to `Nb98_m1`. Those tables carry the nuclide
  list of ICRP Publication 38, in which Nb-98 is the 51 minute state; the name
  now belongs to a 2.86 second ground state, and the German table lists the
  same value under Nb-98m.

Two candidates are reported by the builders and deliberately left as named.
StrlSchV prints "Sb-128m" with the 9 hour half-life of what is now the ground
state, but also names it as the daughter of 59 minute Sn-128, which only the 10
minute isomer can be. And the UK tables list both Rh-102 and Rh-102m without
half-lives; they very probably follow the same convention as the German table,
but nothing in the source says so.

## Every source writes its numbers differently

This is the real hazard, and none of it fails loudly. A misread parses fine and
produces a table that is quietly wrong:

- The two UK XML sources mark exponents with `<Superior>`, so flattening tags to
  text turns 10<sup>2</sup> into the literal digits `102`. The revised text
  namespaces the same elements (`<leg:Superior>`, `<xhtml:tr>`) where the text
  as made does not, so a parser written against one silently reads nothing from
  the other.
- The German source instead writes `1 E-1`, with a space, and uses decimal commas
  in its half-life column. It is ISO-8859-1, and decoding it as UTF-8 fails on
  the first umlaut.
- EUR-Lex uses comma decimal separators and non-breaking spaces as thousands
  separators, and emits the parent and progeny footnote table inside the same
  HTML table as the data, so its rows look like limit rows.
- The IAEA footnote is set as two column pairs on shared lines, and a long
  progeny list wraps onto lines that already carry an unrelated row in the other
  column.

Every build script therefore asserts that each limit is one significant figure
times a power of ten, which is the shape all of these regulations use without
exception. That single assertion catches the whole class: `102` fails it
immediately, where `100` would have passed unnoticed.

Three more checks guard the failures that assertion cannot see:

- Every row a builder skips because its first cell is not a nuclide is
  collected. One that reads like a nuclide name and still failed to parse stops
  the build, where it used to drop its limit without a trace.
- Columns and tables read by position are checked against their headings, so a
  column inserted upstream is an error and not a full, plausible, wrong table.
- A listed state that lasts under ten minutes while an unlisted isomer of the
  same nuclide lasts far longer is printed for a person to check.

## Regenerating

```bash
python tools/build_uk_epr16.py       # legislation.gov.uk XML
python tools/build_uk_irr17.py
python tools/build_de_strlschv.py    # gesetze-im-internet.de
python tools/build_eu_bss.py         # EUR-Lex consolidated XHTML
python tools/build_iaea.py           # IAEA PDF, needs pdftotext; run after the EU one
python tools/build_us.py             # OpenMC's waste.py, then the Fetter paper (pdftotext)
python tools/build_uk_waste.py       # UK LLW policy thresholds, no download
python tools/build_decay_data.py     # AME2020, ENDF/B-VIII.0 and IAEA Livechart
python tools/build_decay_modes.py --chain chain.xml   # IAEA Livechart and an ENDF/B chain
```

The scripts import the installed package, so install it first with
`maturin develop` or `pip install .`. They write into
`crates/radiological-material-clearance-finder/data/`. The tables are compiled
into the library, so rebuild afterwards with `maturin develop --release` (or
`cargo build` for the crate alone) before checking the result.

`build_us.py` reconciles the Fetter set with the paper on every run, through
`enrich_fetter.py`: it re-keys the three isomers above, adds the upper bound of
each range the paper gives and lists the rows the paper marks as needing no
limit. That used to be a second script run by hand, and running `build_us.py`
alone dropped all of it.

`build_decay_modes.py` needs an OpenMC depletion chain built from the ENDF/B
decay sublibrary for the metastable states. Without `--chain` it carries
forward the entries a previous run took from one.

A build from a local copy (`--cached`, `--pdf`) keeps the retrieval date already
recorded. Only a download counts as retrieving the source.

`tools/verify_tables.py` re-runs every builder that has something to download
and diffs the result against the shipped tables, so an amendment to a regulation
surfaces deliberately. It compares every field that affects a result, and
reports a builder that did not finish separately from a table that differs,
since the first says nothing about the law. It runs weekly, not on every pull
request, because it depends on reaching several government websites and a check
that goes red for network reasons teaches everyone to ignore it.

Three things it cannot re-derive from a download. The UK waste thresholds are
prose, so `build_uk_waste.py` is run only to confirm the shipped file is what
the script writes; the tests hold them to the constants `uk_waste_category`
uses. The `NRC_*` sets come from OpenMC's source and are checked against a
frozen copy in `tests/data` on every commit. The half-life and atomic mass
tables need an OpenMC checkout and are not re-derived by any automated check.

## What has and has not been verified

Checked by the test suite on every commit:

- The US sets agree with a frozen copy of OpenMC's tables, apart from the three
  Fetter isomers this package keys differently, where the values still agree.
- The IAEA PDF extraction and the EU XHTML parse agree on all 257 per-nuclide
  values they have in common, by completely independent paths.
- Every Fetter limit is keyed to a state with a half-life of at least 5 years,
  which is the floor of the paper's table.
- The sizes of all 24 sets, and at least one value in each read by hand from the
  published table.

Checked when a table is built, and by the weekly source check:

- All 81 Fetter lower bounds match the 1990 paper. `enrich_fetter.py` refuses to
  write anything unless every one of OpenMC's limits is found in the paper with
  the same value, and unless it reads exactly 81 limits and 20 unlimited rows.
- Each downloadable table, re-derived from the live source, reproduces the
  shipped data.

Checked only when OpenMC is installed, which is a separate CI job:

- The US sets agree with OpenMC's own implementation to floating point
  round-off, across the index, the per-nuclide breakdown and the waste class.

!!! warning "No human has checked these tables against the regulations"

    Every confirmation above is machine to machine. Adversarial review of this
    package found several defects where the arithmetic agreed with an
    independent implementation exactly while the table underneath was wrong, and
    every one of them made a material look more clearable than it is.

    Before relying on a number here for an actual release decision, check the
    limits that drive it against the published regulation. `result.limits_used`
    gives you exactly which values to check, and `get_limit_set(name).url` gives
    you where to check them.

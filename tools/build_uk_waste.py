"""Build the UK solid LLW and VLLW limit sets from the 2007 policy.

    python tools/build_uk_waste.py

*Policy for the Long Term Management of Solid Low Level Radioactive Waste in the
United Kingdom* (Defra, DTI and the Devolved Administrations, 2007) defines its
categories by gross activity rather than per nuclide: LLW is waste not
exceeding 4 GBq/te alpha or 12 GBq/te beta and gamma, and high volume VLLW is
waste not exceeding 4 MBq/te, with tritium alone allowed 40 MBq/te. Each
threshold is a test of its own, so they become ``gross_limits`` and the index is
the largest of their ratios.

The tritium allowance is tritium's and not carbon-14's. Paragraph 5 of the
policy statement defines the two VLLW categories differently: low volume VLLW
has a limit "for carbon-14 and hydrogen-3 (tritium) taken together", while high
volume VLLW reads "Radioactive waste with maximum concentrations of four
megabecquerels per tonne (MBq/te) of total activity which can be disposed of to
specified landfill sites. For waste containing hydrogen-3 (tritium), the
concentration limit for tritium is 40MBq/te." An earlier version of this script
carried the low volume wording into the high volume category, which let
carbon-14 through at ten times the limit.

The thresholds are prose, not a table, so there is nothing to download and
parse: this script holds them, converts them to Bq/g, and writes the JSON. The
constants in ``classify.rs`` that `uk_waste_category` uses carry the same
values, and the tests hold the two to each other.

Low volume VLLW is not built. It is defined per 0.1 m3 and per item, which is a
property of a consignment, not of a material's activity concentration.
"""
from __future__ import annotations

import json
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "crates" / "radiological-material-clearance-finder" / "data" / "limits"

URL = (
    "https://assets.publishing.service.gov.uk/media/5a7cd9b7ed915d7c849ad9ec/"
    "Low_level_waste_policy.pdf"
)
SOURCE = (
    "Policy for the Long Term Management of Solid Low Level Radioactive Waste in the "
    "United Kingdom (Defra, DTI and the Devolved Administrations, 2007)"
)
#: When the thresholds were last read against the policy.
RETRIEVED = "2026-12-11"

#: One GBq per tonne is 1e9 Bq per 1e6 g, and one MBq per tonne is 1 Bq/g.
GBQ_PER_TONNE = 1e3
MBQ_PER_TONNE = 1.0


def main() -> None:
    common = {"jurisdiction": "UK", "units": "Bq/g", "threshold": 1.0,
              "source": SOURCE, "url": URL, "retrieved": RETRIEVED}
    sets = [
        {
            "name": "UK_LLW",
            "label": "UK low level waste, upper bound on gross alpha and gross beta and gamma activity",
            **common,
            "gross_limits": {
                "alpha": {"limit": 4 * GBQ_PER_TONNE, "emission": "alpha"},
                "beta_gamma": {"limit": 12 * GBQ_PER_TONNE, "emission": "beta_gamma"},
            },
            "notes": (
                "LLW is waste not exceeding 4 GBq/te alpha or 12 GBq/te beta and gamma. "
                "Each nuclide's activity is split between the two by its alpha branch, "
                "and the index is the larger ratio. Above either limit the waste is "
                "intermediate level, or high level where its heat output is significant, "
                "which needs decay heat and is not decided by this set."
            ),
        },
        {
            "name": "UK_VLLW",
            "label": "UK high volume very low level waste, upper bound on total activity",
            **common,
            "gross_limits": {
                "total_excluding_H3": {"limit": 4 * MBQ_PER_TONNE, "exclude": ["H3"]},
                "H3": {"limit": 40 * MBQ_PER_TONNE, "nuclides": ["H3"]},
            },
            "notes": (
                "High volume VLLW is waste not exceeding 4 MBq/te total activity, and "
                "for waste containing tritium the limit for tritium is 40 MBq/te. "
                "Carbon-14 has no allowance of its own in this category and counts "
                "towards the 4 MBq/te; the allowance for carbon-14 and tritium taken "
                "together belongs to the low volume category. That category is "
                "defined per 0.1 m3 and per item, a property of a consignment rather "
                "than of the material, and is not a set here."
            ),
        },
    ]
    payload = {"_generated_by": "tools/build_uk_waste.py", "_url": URL, "sets": sets}
    (DATA / "uk_waste.json").write_text(json.dumps(payload, indent=1) + "\n")
    for entry in sets:
        print(f"{entry['name']:12} {', '.join(entry['gross_limits'])}")
    print(f"wrote {DATA / 'uk_waste.json'}")


if __name__ == "__main__":
    main()

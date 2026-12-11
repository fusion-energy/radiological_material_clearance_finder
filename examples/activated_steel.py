"""Assess an activated steel against every clearance route.

    python examples/activated_steel.py

Uses a made-up inventory so it runs without any nuclear data. Replace it with a
depletion result and the rest works unchanged.
"""
from radiological_material_clearance_finder import (
    Material,
    clearance_index,
    clearance_indices,
    nrc_waste_class,
    time_to_clear,
    uk_waste_category,
)
from radiological_material_clearance_finder.decay import half_life

YEAR = 365.25 * 86400

#: Atom densities in atoms per barn-cm, as OpenMC reports them. The stable
#: isotopes matter: they are the mass the specific activity is divided by.
#: Together they come to 7.9 g/cm3, the density of a stainless steel.
STEEL = {
    "Fe54": 3.84e-3, "Fe56": 6.04e-2, "Fe57": 1.39e-3, "Fe58": 1.86e-4,
    "Cr52": 1.23e-2, "Ni58": 6.19e-3, "Mn55": 1.10e-3, "Mo98": 2.35e-4,
    "Co59": 6.26e-5,
    # Activation products.
    "Co60": 1.64e-9, "Fe55": 6.26e-8, "Ni63": 2.66e-9, "Mn54": 7.05e-10,
    "H3": 1.72e-10, "Nb94": 3.45e-14, "Tc99": 6.26e-14, "C14": 4.31e-12,
}


def decayed(inventory, seconds):
    """Decay the activation products, leaving the stable bulk alone.

    A stand-in for a depletion result. It ignores ingrowth, which is why this
    package does not do decay itself.
    """
    out = {}
    for name, amount in inventory.items():
        life = half_life(name)
        out[name] = amount if life is None else amount * 0.5 ** (seconds / life)
    return out


def main() -> None:
    steel = Material.from_atom_densities(STEEL, name="activated steel")
    print(f"{steel!r}  density {steel.density:.3f} g/cm3  "
          f"{steel.activity('Bq/g'):.4g} Bq/g\n")

    # An index only speaks for the activity its set has limits for. A set that
    # lists none of this steel's nuclides scores zero, which is not a clearance,
    # so the share of activity left outside the sum is shown beside each index
    # and a route is only called clearable when nothing was left out.
    print("Clearance index by route, at shutdown")
    print(f"  {'route':32} {'index':>12} {'no limit':>9}  verdict")
    for name, result in sorted(
        clearance_indices(steel).items(), key=lambda item: item[1].index
    ):
        if not result.clearable:
            verdict = "not clearable"
        elif result.uncovered_fraction > 0:
            verdict = "not assessed in full"
        else:
            verdict = "clearable"
        print(f"  {name:32} {result.index:>12.4g} {result.uncovered_fraction:>9.1%}  {verdict}")

    print(f"\nWaste classification")
    print(f"  NRC 10 CFR 61.55: {nrc_waste_class(steel, metal=True)}")
    print(f"  UK category:      {uk_waste_category(steel)}")

    print("\nWhat drives the German unrestricted clearance index")
    result = clearance_index(steel, "StrlSchV_unrestricted")
    print(result)
    if result.uncovered:
        print(f"  note: {result.uncovered_fraction:.2%} of the activity has no limit "
              f"in this set")

    print("\nCooling time to clear")
    times = [0.0, 1 * YEAR, 5 * YEAR, 10 * YEAR, 30 * YEAR, 100 * YEAR, 300 * YEAR]
    series = {t: Material.from_atom_densities(decayed(STEEL, t)) for t in times}
    for route in ("StrlSchV_metal_recycling", "StrlSchV_unrestricted",
                  "UK_EPR16_out_of_scope"):
        when = time_to_clear(series, route)
        if when is None:
            print(f"  {route:28} not within {times[-1] / YEAR:.0f} years")
        else:
            print(f"  {route:28} {when / YEAR:.1f} years")


if __name__ == "__main__":
    main()

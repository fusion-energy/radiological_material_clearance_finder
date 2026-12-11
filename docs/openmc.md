# Using it with OpenMC

OpenMC is not a dependency, and this package never imports it. The two interop
functions only call methods on the OpenMC objects they are handed, so installing
this package pulls in nothing and every limit set works without it.

```python
from radiological_material_clearance_finder import from_openmc_material

material = from_openmc_material(openmc_material)
```

That reads the atom densities in atoms per barn-cm, which fixes the mass density
as well, so the result supports both the Bq/g sets and the volumetric US sets
with nothing else supplied. The OpenMC material's name and volume are carried
across where it has them.

## From a depletion

`from_depletion_results` turns a depletion straight into the series that
[`time_to_clear`](api/cooling.md) expects:

```python
import openmc.deplete
from radiological_material_clearance_finder import from_depletion_results, time_to_clear

results = openmc.deplete.Results("depletion_results.h5")
series = from_depletion_results(results, material_id=1)

seconds = time_to_clear(series, "StrlSchV_metal_recycling")
```

The keys are cooling times in seconds and the values are `Material` objects.
Nothing about the series is special, so a series assembled by hand from any
other depletion code works identically.

### Where the series starts

A depletion normally irradiates and then cools, and only the second part is a
cooling curve. The material before irradiation has an index of zero, so a series
that began at the start of the results would either report "clears at time
zero" or, since the index then climbs during the irradiation, raise
`IngrowthError`.

So the series starts at the result where the source is switched off for the
last time, and that result is its time zero: the answer from `time_to_clear` is
a time after shutdown. The steps with a non-zero source rate are left out.

| The depletion | What you get |
| --- | --- |
| Irradiation steps, then steps with a source rate of zero | The cooling steps, timed from shutdown |
| Several irradiations with pauses between them | The steps after the last irradiation |
| Decay only, the source never on | Every step, timed from the first |
| Ends with the source still on | `ValueError`, since there is nothing to build a cooling series from |

Pass `cooling_start` to choose the result that becomes time zero yourself.
`cooling_start=0` takes the whole history, timed from the start of the results,
which is what you want for plotting the index through the irradiation and not
what you want to hand to `time_to_clear`:

```python
history = from_depletion_results(results, material_id=1, cooling_start=0)
```

If the depletion has no cooling steps, add some. A handful of zero-source steps
spaced logarithmically, out to past the time you expect, is enough:

```python
integrator = openmc.deplete.PredictorIntegrator(
    operator,
    timesteps=[2 * 365.25, 1, 9, 90, 900, 9000, 27000],
    source_rates=[1e19, 0, 0, 0, 0, 0, 0],
    timestep_units="d",
)
```

### Every nuclide is carried across

Each material is read with `StepResult.get_material`, which returns every
nuclide the depletion tracked. That matters because the depletion chain holds
many nuclides the neutron cross-section library does not, isomers and
short-lived activation products among them, and
`Results.export_to_materials` drops those: it exists to write a transport input,
where a nuclide without cross sections cannot be used. An index computed from
its output would be missing their activity, and so too low. Nothing is read from
the working directory either, so no `materials.xml` or `cross_sections.xml` is
needed. OpenMC 0.13.2 or newer is required.

## Cooling time

The index falls roughly exponentially with cooling time, so `time_to_clear`
interpolates logarithmically in the index between the two samples that bracket
the threshold. Interpolating linearly instead places the crossing systematically
late, by a factor that grows with how far apart the samples are.

This package computes no decay of its own. That is deliberate: the series comes
from whatever produced it, so nothing here can disagree with the depletion the
numbers came from.

!!! warning "An index that rises again"

    A daughter can grow in faster than its parent decays, so a material can meet
    the limits at one time and fail them later. Reporting only the first crossing
    would be actively misleading, so `time_to_clear` raises `IngrowthError` when
    the index climbs back above the threshold at a later sample. Pass
    `allow_ingrowth=True` to take the first crossing anyway.

## What the agreement with OpenMC does and does not show

The US limit sets are checked against `openmc.Material.waste_disposal_rating` on
every CI run. The agreement covers the index, the per-nuclide breakdown and the
10 CFR 61.55 waste classification, and holds to floating point round-off:

```text
tests/test_agreement_openmc.py ........................  24 passed
```

`from_depletion_results` is tested separately, in `tests/test_openmc_depletion.py`,
against a small activation run through `openmc.deplete.IndependentOperator`.

Be clear about what that establishes. It shows that this package's path from an
inventory to a specific or volumetric activity, and its sum of fractions, match
an independent implementation exactly. It says nothing about whether the
underlying limit tables are right, because both implementations read the same
Fetter and NRC numbers. Table correctness is a separate question, addressed in
[where the data comes from](data-provenance.md), and it is checked against the
regulations rather than against OpenMC.

Two of the three high severity defects found in this package during review were
in the tables, not the arithmetic, and the arithmetic agreed with OpenMC exactly
throughout. Machine agreement and correctness are not the same thing.

# Cross-check of the material scan with GeoModel's gmgeantino

[`gmgeantino`](https://geomodel.web.cern.ch/home/fullsimlight/gmgeantino/)
(GeoModelGeantino, part of FullSimLight in ATLAS' GeoModel) reads GDML and
writes radiation-length profiles from a geantino scan. `util/geomodel/` uses it
as a second scan program for the same GDML files as COCOA (issue #325): a known
change of one passive support must appear with the right size and in the right
place in both.

Both programs use Geant4, here even the same version. This checks how COCOA
imports a GDML file (`Tracker_gdml`) and how it adds up and writes X/X0. It does
not test Geant4's navigation or radiation lengths, and says nothing about
conversion yields.

## Running it

gmgeantino is not part of COCOA or of LCG_109. Build it once, in the COCOA
environment so that both use the same Geant4:

```bash
source setup_cvmfs.sh
git clone --depth 1 --branch 6.34.0 https://gitlab.cern.ch/GeoModelDev/GeoModel.git
cmake -S GeoModel -B GeoModel-build -DCMAKE_BUILD_TYPE=Release -DGEOMODEL_BUILD_FULLSIMLIGHT=ON \
      -DCMAKE_CXX_FLAGS="-include cstdint" --compile-no-warning-as-error
cmake --build GeoModel-build -j 16 --target gmgeantino
```

(Release 6.34.0 lacks an `#include <cstdint>` that GCC 13 needs, hence the two
extra options.) Then:

```bash
python COCOA/util/geomodel/compare_gmgeantino.py --cocoa /path/to/build/COCOA \
    --gmgeantino /path/to/GeoModel-build/bin/gmgeantino --out /path/to/new/directory
```

This takes about half a minute. It writes `comparison.md` (the tables below),
`comparison.csv` (every ray), `comparison.png`, and for each run its macro,
log and ROOT file. The exit status is 1 if a check fails. Without
`--gmgeantino`, COCOA alone is compared with the expected path length.

## Geometry

`support_before.gdml` and `support_after.gdml` contain four tubes around the
z axis in vacuum. They differ only in the outer radius of the support, which the
script verifies before it runs anything.

| Volume | Material | r [mm] | \|z\| [mm] |
|---|---|---|---|
| `Pipe` | beryllium | 25–26 | < 950 |
| `Inner` | silicon | 100–100.5 | < 500 |
| `Support` | aluminium | 300–302 before, 300–304 after | < 300 |
| `Outer` | silicon | 450–450.5 | < 900 |

Rays from the origin with \|η\| < 0.87 cross the full support, and rays with
\|η\| > 0.89 miss it (control). The rays in between leave through its end face.

## How the two scans are matched

| | COCOA | gmgeantino |
|---|---|---|
| Directions | uniform in η (\|η\| < 1.99) and φ from the origin, plus one ray at η = 0; the same seed for both geometries | the directions recorded by COCOA, one `/gps/source` each |
| X/X0 | `geantino_radiation_length_layers[0]` per ray (everything but the calorimeter) | `etaRadLen`, in percent, 500 bins in −2.004 < η < 1.996 |
| Volumes counted | the imported volumes and the vacuum around them | all volumes, including the vacuum world |
| Bounds | up to the calorimeter, r = 1500 mm | steps that start at r < 499.75 mm and −1001 < z < 999 mm; no material lies outside |

gmgeantino stores no single rays, only profiles. The script therefore keeps one
direction per η bin, so that each bin mean is the X/X0 of exactly one ray and
nothing is averaged. Of COCOA's 401 rays, 274 remain; the others share a bin
with an earlier one or lie at a bin edge.

COCOA has no r–z map to compare with. The location of the change comes from
gmgeantino alone. Its r–z maps are not maps of X/X0: a bin holds the mean
thickness of the steps that start or end in it. They are used only to see which
bins change, not for the size of the change. In release 6.34.0 the r–z maps per
material are disabled in the source. The script uses the maps per element
instead (`-l`), where aluminium occurs only in the support, and the η profiles
per material (`-e`).

## Result

COCOA at d9f060a (Geant4 11.4.0, LCG_109), GeoModel 6.34.0 (cc4705aa). Geometry
fingerprints in COCOA: `9bee81fb86b6ba7a98dbea12e204bf8b` (before) and
`6131e7e4be4132ec2a1061a95e56ff2d` (after), with the reduced calorimeter
segmentation the script uses.

Change of X/X0 (after − before), mean over the rays:

| Rays | Number | Expected | COCOA | gmgeantino | Largest difference to expected |
|---|---|---|---|---|---|
| normal incidence (also in the next row) | 1 | 0.0224812 | 0.0224812 | 0.0224812 | 1.7e-09 |
| through the support | 126 | 0.0256415 | 0.0256415 | 0.0256415 | 7.6e-09 |
| control (misses it) | 148 | 0.0000000 | 0.0000000 | 0.0000000 | 0 |

No ray of this sample left through the end face. "Expected" is the added path
length, 2 mm × cosh η, divided by X0 of aluminium, 88.9632 mm in Geant4
(24.01 g/cm² / 2.699 g/cm³ = 88.96 mm from the PDG). It uses the X0 that COCOA
reports, so the script also checks these values for Al, Be and Si against the
PDG (within 0.1 %); otherwise a wrong X0 would cancel. The total X/X0 of every ray
also agrees with the expected value of all four tubes, within 9e-9 in COCOA and
2e-9 in gmgeantino. COCOA stores X/X0 in single precision, which
explains differences of this size. The tolerance of the checks is 1e-6 per ray.

![Change of X/X0 against η](figures/gmgeantino_support_change.png)

Location in gmgeantino:

| Element | r–z bins with material (before) | Changed bins | r [mm] | largest \|z\| [mm] |
|---|---|---|---|---|
| Al | 241 | 359 | 300–304 | 300 |
| Be | 168 | 0 | – | – |
| Si | 822 | 0 | – | – |

In the η profiles per material, only aluminium changes, by the expected amount.

The checks were tested with wrong inputs. A support of 303 mm outer radius
passed to gmgeantino only, and an outer silicon layer thickened by 0.1 mm passed
to COCOA only, both fail; so does a pair of files that differ in a second
volume, and an aluminium of twice the density in COCOA, which only the check of
X0 finds without gmgeantino.

# tkLayout: building and running it locally

[tkLayout](https://github.com/tkLayout/tkLayout) is the CMS tool for designing
tracker layouts (G. Bianchi, JINST 9 (2014) C03054; documentation at
https://tklayout.web.cern.ch). It builds a tracker from text configuration
files, adds module, service and support material, and writes an HTML report with
material budgets and analytical track resolutions, plus an XML export for
CMSSW. This page covers building it, running it on the CMS Phase-2 layouts it
ships, and which of its outputs other programs can read (issue #138). Using
these outputs in COCOA is the subject of #139–#143 (overview #144).

tkLayout is GPL-3 licensed and is not part of this repository: clone and build
it separately. The helpers in `util/tklayout/` only run it and read its output.

## Build

On EL9 with `/cvmfs/sft.cern.ch` (tested with tkLayout `551e6d1c`
of 2026-12-15):

```bash
git clone https://github.com/tkLayout/tkLayout.git ~/tkLayout   # 74 MB
cd ~/tkLayout
source setup_el9.sh        # LCG_105a, x86_64-el9-gcc13-opt: ROOT 6.30, Boost, gcc 13
make -j 16                 # about 1.5 min; writes bin/tklayout
```

LCG_109 (ROOT 6.38, gcc 13) works as well. Source
`/cvmfs/sft.cern.ch/lcg/views/LCG_109/x86_64-el9-gcc13-opt/setup.sh` and set
`BOOST_LIB` to that view's `lib` directory, as `setup_el9.sh` does for
LCG_105a. For `OT800_IT711` with
`-m -r -N 2000 --xml`, both builds give identical CSVs and material profiles,
and the CMSSW XML differs only in its generation date. Run a build with the
environment it was built with: put the setup lines in a script and pass it to
`run_tklayout.sh` as `TKLAYOUT_SETUP`.

`make install` is not needed with `util/tklayout/run_tklayout.sh` (see below).
Without the script, `make install` asks for three directories and writes them
to `~/.tkgeometryrc` (or to the file named by `$TKGEOMETRYRC`):

| Setting | Content |
|---|---|
| `TKG_BINDIRECTORY` | where `make install` copies `bin/tklayout` |
| `TKG_LAYOUTDIRECTORY` | HTML reports, one directory per layout |
| `TKG_STANDARDDIRECTORY` | `config/` (material tables and `@include-std` files) and `xml/` (CMSSW XML templates) copied from the source tree, and the XML export in `xml/<layout>/` |

Two gotchas:
- Because `make install` copies `config/`, an edited `@include-std` file is
  only used after another `make install`.
- tkLayout reports an empty last line in the configuration file as an error;
  it still reads the file correctly.

## Run

```bash
export TKLAYOUT_WORK=/path/to/local/disk/tklayout-work   # optional
COCOA/util/tklayout/run_tklayout.sh ~/tkLayout/geometries/CMS_Phase2/OT800_IT711.cfg \
    /path/to/output/tklayout/runs -m -r -N 2000 --xml
```

The script:
- writes its own tkLayout configuration (no `~/.tkgeometryrc` needed);
- links `<OUTDIR>/tkgeometry/config` to the source tree, so that edited
  includes are used at once;
- runs tkLayout in the layout's directory (includes are relative to it);
- writes the log to `<OUTDIR>/<layout>.log`;
- sources `TKLAYOUT_SETUP` (default `$TKLAYOUT_DIR/setup_el9.sh`) for the
  environment; `TKLAYOUT_DIR` is the tkLayout build (default `~/tkLayout`);
- with `TKLAYOUT_WORK` set, writes the report on that disk and copies it to
  `<OUTDIR>/www/layouts/<layout>/` afterwards.

The report has about 1000 files. Writing them directly to NFS took 3.5 of the
4 minutes of a run; on local disk the whole run takes under a minute.

Useful options (`tklayout --help` lists all):

| Option | Effect |
|---|---|
| `-m` | material budget and weights |
| `-r` | analytical track resolutions (pT, d0, z0, φ, cot θ versus η at 1, 10 and 100 GeV; with and without multiple scattering) |
| `-N 2000` | tracks for the material scan. The default of 100 tracks over 0 < η < 4 gives about one track per η bin, hence spiky profiles; 2000 costs no noticeable time |
| `--xml` | CMSSW XML export to `<OUTDIR>/tkgeometry/xml/<layout>/` |
| `--dump-json` | `tracker.json` with module positions (no orientation or material) |
| `--html-dir NAME` | report directory name (default: layout file name) |
| `-a` | all analyses (adds cabling, bandwidth, trigger and power, slower) |

The report opens in a browser from the file system
(`<OUTDIR>/www/layouts/<layout>/index.html`); no web server is needed.

## Which shipped layout is which CMS tracker

`geometries/CMS_Phase2/` has 106 layouts, named `OT<outer version>_IT<inner
version>.cfg`. The CMSSW XML files record the tkLayout layout they were made
from. In CMSSW_16_1_4:
- **T35** (baseline, D121) and **T39** (D114, same material, larger pixels in
  the topology) take the inner tracker from `OT800_IT711` (exported
  2024-01-11).
- Their outer tracker comes from `OT800_IT615` (exported 2021-02-08).

The closest shipped layout is therefore **`OT800_IT711.cfg`**. The CMSSW
README's "Inner Tracker v7.0.2" for T35 corresponds to `OT800_IT702.cfg`.
The two have the same outer tracker. Their inner trackers differ by less than
0.01 X0 when averaged over ±0.05 in η, and by up to 0.06 X0 in single narrow
bins.

## Material budget: tkLayout against the same tracker in COCOA (issue #140)

The comparison uses two descriptions of the CMS Phase-2 tracker T35:
- tkLayout's own estimate for `OT800_IT711` (`-m -N 20000`);
- the geometry CMSSW builds from tkLayout's XML export of that layout:
  Run4D121, `geometry_examples/cmssw_CMSSW_16_1_4/cms_Run4D121_tracker.gdml`
  ([gdml_tracker.md](gdml_tracker.md)), imported into COCOA with
  `Tracker_gdml`.

![tkLayout against CMSSW T35](figures/tklayout_vs_cmssw_T35_material.png)

**Method.**
- `util/tklayout/trace_regions.py` traces straight rays from the origin
  through the GDML file, up to the end of COCOA's tracker region. It uses
  Geant4's radiation and interaction lengths from the `Materials` tree of the
  COCOA scan.
- It splits the material the way tkLayout does:
  - inner tracker (`Phase2Pixel*`);
  - outer tracker (`Phase2OT*`, plus the support tube placed directly in
    `Tracker`);
  - beam pipe;
  - air;
  - tkLayout's tracking-volume locations.
- `util/tklayout/compare_material.py` matches these with tkLayout's profiles
  and with a COCOA geantino scan of the same GDML (200k geantinos, |η| < 4).
  Columns and the matching are described in the scripts.

**Closure.** The trace, air included, reproduces COCOA's Geant4 scan within
0.3 % at the |η| values of the table, and within 0.7 % in every η window 0.1
wide. So the split below describes what COCOA simulates.

x/X0 at |η| ± 0.05:

| \|η\| | 0.1 | 0.5 | 1.0 | 1.3 | 1.6 | 2.0 | 2.4 | 2.8 | 3.2 | 3.6 |
|---|---|---|---|---|---|---|---|---|---|---|
| COCOA geantino scan (Geant4) | 0.368 | 0.424 | 0.609 | 0.811 | 0.778 | 0.732 | 1.041 | 0.964 | 0.476 | 0.393 |
| trace of the GDML without air | 0.365 | 0.419 | 0.603 | 0.805 | 0.768 | 0.723 | 1.034 | 0.955 | 0.468 | 0.386 |
| tkLayout (inner + outer full volume + beam pipe) | 0.359 | 0.414 | 0.604 | 0.805 | 0.766 | 0.711 | 0.989 | 0.949 | 0.467 | 0.385 |
| tkLayout / trace | 0.985 | 0.993 | 1.003 | 1.001 | 1.001 | 0.984 | 0.956 | 0.992 | 0.999 | 0.999 |
| inner tracker: tkLayout / CMSSW | 0.096 / 0.097 | 0.115 / 0.116 | 0.150 / 0.152 | 0.256 / 0.258 | 0.246 / 0.249 | 0.341 / 0.348 | 0.712 / 0.741 | 0.876 / 0.878 | 0.439 / 0.440 | 0.344 / 0.344 |
| outer tracker: tkLayout / CMSSW | 0.261 / 0.266 | 0.296 / 0.300 | 0.450 / 0.447 | 0.545 / 0.542 | 0.515 / 0.513 | 0.362 / 0.366 | 0.264 / 0.281 | 0.054 / 0.058 | – | – |
| air (CMSSW only) | 0.004 | 0.004 | 0.006 | 0.007 | 0.010 | 0.009 | 0.009 | 0.009 | 0.009 | 0.008 |

tkLayout / CMSSW (air excluded), averaged over η intervals 0.5 wide:

| \|η\| | 0–0.5 | 0.5–1 | 1–1.5 | 1.5–2 | 2–2.5 | 2.5–3 | 3–3.5 | 3.5–4 |
|---|---|---|---|---|---|---|---|---|
| total x/X0 | 1.002 | 1.007 | 0.995 | 0.998 | 0.993 | 0.993 | 0.999 | 0.999 |
| inner tracker | 0.990 | 0.988 | 0.988 | 0.986 | 0.981 | 0.993 | 0.999 | 0.998 |
| inner tracker, tkLayout as of the export (`d9497dc2`) | 0.993 | 0.995 | 0.995 | 0.995 | 0.997 | 0.999 | 1.000 | 0.998 |
| outer tracker | 1.007 | 1.014 | 0.997 | 1.008 | 1.012 | 0.995 | – | – |
| total λ/λ_I | 0.960 | 0.965 | 0.949 | 0.957 | 0.954 | 0.951 | 0.970 | 0.975 |

**Differences, explained.**
- **Air.** CMSSW fills the tracker with air (0.004–0.010 X0, 1–2 %);
  tkLayout has none. The comparison above leaves it out of the CMSSW numbers.
- **Inner tracker, 1–2 % low in tkLayout at |η| = 1.5–2.5** (4 % at 2.4).
  tkLayout has changed since the export:
  - CMSSW's inner-tracker XML was written by tkLayout `d9497dc2` (January
    2024).
  - That revision, built with `-Werror` removed, agrees with CMSSW within 0.5 %
    (0.736 against 0.741 at |η| = 2.4).
  - The outer-tracker XML was written by tkLayout `70dcfbb7` (February 2021,
    layout `OT800_IT615`). That revision's outer tracker differs from today's
    by at most 0.005 X0 (1 %), so the outer-tracker differences below are
    not a version effect.
- **Narrow structures.** In η windows of ±0.05, the ratio scatters by up to
  ±7 %, e.g. +7 % in the outer tracker at |η| ≈ 0.62 and −6 % at 2.4–2.8. The
  sign changes within a few hundredths in η, and over intervals 0.5 wide the
  scatter averages out to 2 %. Two causes:
  - tkLayout estimates material per crossed element: the element's thickness,
    corrected for the angle of incidence. It does not trace path lengths
    through the volumes CMSSW builds.
  - tkLayout samples one track per η value at a pseudo-random φ (about 67
    tracks per bin with `-N 20000`). The φ sequence is fixed; `--randseed`
    does not change it.

  The sharp edges of rods, rings and service blocks therefore land slightly
  differently.
- **λ/λ_I, 3–5 % low in tkLayout.**
  - tkLayout takes the interaction length of each element from its table
    (`chemical_elements.csv`, PDG-like).
  - Geant4 computes it as 35 g/cm² · A^(1/3), which for carbon (84.0 against
    80.2 g/cm²), O, N and especially H (43.3 against 35.1) is shorter.
  - The tracker is dominated by carbon fibre, plastics and cooling fluid.
    Silicon agrees within 1.3 %.
  - This is a property of the material tables, not of the geometry.
- **Tracking-volume locations.** tkLayout divides its "tracking volume" plot
  by location: beam pipe, under the inner tracking volume, inner, between,
  outer. These run from the first to the last module whose sensor a track
  crosses. With that rule, the trace puts 0.01–0.05 X0 more into "between"
  and "beyond", and correspondingly less into "outer", than tkLayout:
  - In CMSSW, a module's hybrids sit beside its sensor, so a ray can cross
    them without a hit.
  - tkLayout spreads a module's material over its sensor area, so that
    material always comes with a hit.

  With `--hit module` (any module crossing counts), every location agrees
  within 0.01 X0 up to |η| = 2. The totals do not depend on this.
- **Beam pipe.** tkLayout adds a constant 0.0023 X0 / sin θ (0.8 mm of
  beryllium). Inside COCOA's tracker region the CMSSW beam pipe has the same
  material (to 0.001 X0 up to |η| = 4).

**Reproduce** (reference outputs of 2026-12-16, not in the repository):

```bash
# tkLayout profiles (about 4 min)
COCOA/util/tklayout/run_tklayout.sh ~/tkLayout/geometries/CMS_Phase2/OT800_IT711.cfg OUT -m -N 20000 --html-dir OT800_IT711_N20000
python3 COCOA/util/tklayout/tklayout_material.py OUT/www/layouts/OT800_IT711_N20000 --csv tklayout.csv
# COCOA geantino scan of the same GDML: config_geantino_scan_cms_tracker.json with
# "file": ".../cms_Run4D121_tracker.gdml", "volumes": ["Tracker", "BeamTube1", "BeamTube2", "BeamTube4"]
# and a macro with /generator/geantino/eta -4 4 (8 x 25k geantinos: 15 min)
# trace (300 bins x 256 rays: 3 min on 8 cores with --first-bin/--last-bin)
python3 COCOA/util/tklayout/trace_regions.py cms_Run4D121_tracker.gdml scan.root trace.csv --rays 256
python3 COCOA/util/tklayout/compare_material.py tklayout.csv trace.csv scan*.root --out cmp --label "..."
```

`trace_regions.py` relies on the volume names of trackers exported by tkLayout
(`Tracker`, `Phase2Pixel*`, `Phase2OT*`, `…Module`, `tkLayout_SenSi`,
`BeamTube*`), so it works for any tkLayout layout taken through CMSSW (#139).

## From a tkLayout layout to COCOA (issue #139)

A layout designed or changed in tkLayout reaches COCOA through CMSSW:
1. tkLayout exports the CMSSW XML.
2. A Phase-2 CMSSW scenario is dumped as GDML with that XML in place of its
   own tracker files.
3. The tracker is extracted and imported with `Tracker_gdml`.

```bash
# 1. CMSSW XML of the layout (20 s; -m -N 20000 adds the material profiles, 4 min)
COCOA/util/tklayout/run_tklayout.sh LAYOUT.cfg OUT --xml
# 2. GDML of Run4D121 with that tracker (47 s; CMSSW_16_1_4 from CVMFS, area in OUTDIR/cmssw)
COCOA/util/cmssw/dump_cms_tracker.sh Run4D121 OUTDIR --tracker-xml OUT/tkgeometry/xml/<layout>
#    -> OUTDIR/cms_Run4D121_<layout>_tracker.gdml (+ _full.gdml, each with .log and .provenance.txt)
# 3. COCOA: "Tracker_gdml": {"file": ".../cms_Run4D121_<layout>_tracker.gdml",
#                            "volumes": ["Tracker", "BeamTube1", "BeamTube2", "BeamTube4"]}
#    overlap check: "Check_Geometry_overlap_only": true (3 s with 8 x 8 calorimeter cells)
```

**What is replaced and what is kept.**
- `--tracker-xml` (`dump_gdml_cfg.py trackerxml=…`) replaces the scenario's
  twelve files that tkLayout writes:
  - `tracker.xml`, `otst.xml`, `pixel.xml`, `pixbar.xml`, `pixfwd.xml`;
  - `trackerStructureTopology.xml`, `pixelStructureTopology.xml`;
  - `trackersens.xml`, `pixelsens.xml`;
  - `trackerProdCuts.xml`, `pixelProdCuts.xml`, `trackerRecoMaterial.xml`.

  It stops if any of them is missing from the scenario or the directory.
- These tracker files of the scenario stay:
  - `PhaseII/trackerParameters.xml`, the DetId bit layout;
  - `pixfwdCommon.xml` and `trackermaterial.xml` (two versions);
  - `PhaseII/TiltedTracker404/trackerbar.xml` and `trackerfwd.xml`;
  - `cmsTracker.xml`, which places `Tracker` in CMS;
  - `trackerProdCutsBEAM.xml`.
- The rest of CMS stays as well, including the beam pipe and the MIP timing
  detector.
- The `Tracker` envelope comes from the exported `tracker.xml`: r = 25–1233 mm,
  |z| ≤ 2935 mm. COCOA's tracker region contains it.
- The Barrel Timing Layer sits inside `Tracker` at r = 1140.5–1191.1 mm,
  |z| ≤ 2910 mm. It is not part of the export, and tkLayout does not know
  about it:
  - The outer-tracker services already reach r = 1132 mm. A layout that grows
    outward by more than about 8 mm overlaps it in CMSSW.
  - CMSSW does not check overlaps, and the extraction drops the layer, so for
    COCOA this does not matter. It does matter for using the layout in CMSSW
    itself.
  - A layout that needs more DetId bits than `trackerParameters.xml` allocates
    is not covered (not tested).
- Before CMSSW reads the files, tube and polycone solids are checked
  (rMin < rMax, dz > 0). The export of `OT800_IT711` by tkLayout `d9497dc2`
  (January 2024) contains a tube with rMin = 278.513 > rMax = 278.413 mm
  (`serviceR278Z2736`); CMSSW's copy of that export lacks exactly this volume.
  The export of today's tkLayout does not have it.

**Validation** (2026-12-16, CMSSW_16_1_4, tkLayout `551e6d1c`):

| Check | Result |
|---|---|
| Mechanism: CMSSW's own T35 files through `--tracker-xml` | tracker GDML identical to the direct Run4D121 dump (ignoring memory addresses) |
| Official layout: `OT800_IT711` exported by today's tkLayout | x/X0 within 1.7 % of tkLayout at \|η\| = 0.1–3.6 (air excluded); the inner tracker at \|η\| = 2.4 is now 0.713 against tkLayout's 0.712 (0.741 in CMSSW's 2024 export; see the previous section) |
| Overlaps of that export (Geant4, in COCOA) | 9 of 9915 placements, all in the inner-tracker endcap: support tubes `supportR167Z…` (r = 167.7–169.7 mm) overlap the service tubes `serviceR166Z…` and `serviceR168Z…` (r = 166.6–168.6 and 168.7–170.7 mm) by about 1 mm, at z ≈ 690–1280 mm (from the volume names). In CMSSW's T35 these supports are at r = 170 mm and do not overlap; the change is in tkLayout `main` (on the way to T40) |
| Modified layout: TB2S layer 2 moved from r = 860 to 800 mm | modules at r = 782–814 mm; tkLayout moved the layer's services and supports with it (`serviceR883…` → `serviceR823…`, `supportR887…` → `supportR827…`); no new overlaps (the same 9), no new tkLayout warnings |
| Material change in COCOA (geantino scans, 2 × 200k) against tkLayout | +0.0125 ± 0.0008 X0 at \|η\| = 1.0–1.25 in COCOA, +0.0125 in tkLayout; peak +0.07 X0 at \|η\| ≈ 1.17 (the layer's end); elsewhere no change beyond ±0.001 averaged over η intervals 0.25 wide (figure) |

![material change of the modified layout](figures/tklayout_cmssw_chain_TB2S_change.png)

The ±0.01 X0 ripple below |η| = 1.1, seen in COCOA but hardly in tkLayout,
has the cause described in the previous section. CMSSW keeps the module
hybrids beside the sensors, and their η positions change with the radius.
tkLayout spreads the module material over the sensor area.

**Changing a layout without editing the tkLayout tree.** tkLayout resolves
`@include` relative to the real path of the file that contains it. A tree of
symbolic links therefore picks up an edited file only when every file on the
include chain above it is also a real copy:

```bash
L=/path/to/layouts; cp -rs ~/tkLayout/geometries/CMS_Phase2 $L/        # tree of links
cd $L/CMS_Phase2/OuterTracker/Tilted
for f in TB2S_V616.cfg OT_V800.cfg; do cp --remove-destination "$(readlink -f $f)" $f; done
sed -i 's/placeRadiusHint 860.*/placeRadiusHint 800/' TB2S_V616.cfg          # the change
cp ../../OT800_IT711.cfg ../../OT800_IT711_TB2SL2r800.cfg                     # name of the variant
```

Check the change in the report: `barrelCoordinates.csv`, or the layout with
all includes resolved, `tkgeometry/xml/<layout>/<layout>_<date>.cfg`.

**Practicality.** One round trip takes about 70 s, from layout to a GDML that
COCOA has checked for overlaps: 20 s export, 47 s CMSSW, 3 s COCOA. A material
check against tkLayout adds a geantino scan (15 min for 200k geantinos on 8
cores) and `trace_regions.py --jobs 8` (15 s). So the chain is practical for
scripted series of variations, as long as each variation is a change of the
tkLayout configuration. Points to watch:
- Neither tkLayout nor CMSSW checks overlaps; COCOA's check does.
- The Barrel Timing Layer limits outward changes in CMSSW (see above).
- Pin the tkLayout revision: `main` changes on the way to T40 (TBPX material,
  positions; see the overlaps above). The generation record
  (`cms_Run4D121_<layout>_full.provenance.txt`) has the
  revision, the layout and the checksum of every exported file.
- The export writes the user's name and host into each XML header as the
  person responsible for the cross-check. Keep exports out of the repository.

## Outputs that programs can read

In `www/layouts/<layout>/`:

| File | Content | Use |
|---|---|---|
| `fullLayoutMatOverviewTrackingVolume000.root` | x/X0 and λ/λ_I versus η (0–4; 100 bins with the default `-N`, 300 with `-N 2000`), whole tracker in the tracking volume | #140 |
| `Total MB (Tracking volume)000/001.root`, `Total MB (Full volume)000/001.root` | the same for the outer (000) and inner (001) tracker, inside the tracking volume or including services outside it; per subdetector and per category (modules, supports and cooling, cabling) in `… MB in <subdetector> …root` | #140, #143 |
| `matMapR000.root`, `matMapI000.root` | 2D maps (r, z) of x/X0 and λ/λ_I | #140, #143 |
| `allVolumesMaterials_Outer.csv`, `allVolumesMaterials_Pixels.csv` | every service and support volume as a ring (z1, z2, r1, r2) with its X0 and λ_I fraction, mass per element or mixture, subdetector and category (345k and 61k lines) | #142, #143 |
| `modulesMaterials_Outer.csv`, `modulesMaterials_Pixels.csv` | material per module type (per subdetector, layer or disk, ring) by component and element | #142, #143 |
| `allCoordinates*.csv`, `DetId_modules_list.csv`, `DetId_sensors_list.csv`, `barrel*/endcapCoordinates*.csv` | every module and sensor: DetId, centre, tilt, skew and yaw angles, corner positions | #142 |
| `chemical_elements.csv`, `chemical_compounds.csv`, `chemical_mixtures.csv` | material tables (density, X0, λ_I, composition) | #142 |
| `ptres_*`, `dxyres_*`, `dzres_*`, `phires_*`, `cotThetares_*` `.root` | resolution profiles versus η for 1, 10 and 100 GeV; `tracker`, `pixel` and `trigger` variants; with (`MS`) and without (`noMS`) multiple scattering; at constant pT (`_Pt`) or p (`_P`) | #141 |
| `tracker.json` (`--dump-json`) | module positions | — |

Every plot is a ROOT `TCanvas` (and also `.png` and `.pdf`). The histograms are
inside the canvas pads. `tklayout_material.py` finds them by name, because the
file numbering (`000`, `001`) depends on the options.

In `tkgeometry/xml/<layout>/` (`--xml`):
- `tracker.xml`, `pixel.xml`, `pixbar.xml`, `pixfwd.xml`, `otst.xml` and
  `*StructureTopology.xml`, `*sens.xml`, `*ProdCuts.xml`,
  `trackerRecoMaterial.xml`: the CMSSW (DDD) geometry files that replace the
  ones in `Geometry/TrackerCommonData/data/PhaseII/<version>/` for #139.
- `<layout>_<date>.cfg`: the layout with all includes resolved, for
  provenance.

Not usable for COCOA as is: tkLayout's ROOT `TGeo` geometry (`Vizard`), which
is a simplified picture of the layout.

## Reading the material

```bash
source ~/tkLayout/setup_el9.sh       # PyROOT
python3 COCOA/util/tklayout/tklayout_material.py <OUTDIR>/www/layouts/OT800_IT711 \
    [--eta 0.1 0.5 1.0 ...] [--window 0.05] [--csv material.csv]
```

The script prints x/X0 and λ/λ_I for:
- the whole tracker in the tracking volume;
- the outer and inner tracker, each in the tracking volume and in the full
  volume;
- the whole tracker in the tracking volume by location (beam pipe, under the
  inner tracking volume, inner, between, outer).

With `--csv` it writes every η bin. To compare with the same tracker in
COCOA, see the material-budget section above (`trace_regions.py`,
`compare_material.py`).

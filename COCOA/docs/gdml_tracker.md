# Tracker from a GDML file

`Geometry_definition.Tracker_gdml` replaces COCOA's own tracker with volumes
read from a GDML file (issue #121). It is meant for a realistic reference
geometry next to the toy benchmarks, in the first place the CMS Phase-1
tracker. It is not a replacement of the toy tracker for the benchmarks B0–B4.

```jsonc
"Geometry_definition": {
    "Tracker_gdml": {
        "file": "../geometry_examples/cmssw_CMSSW_16_1_4/cms_2018_tracker.gdml", // absolute, or relative to the working directory or to this config file
        "volumes": ["Tracker", "BeamTube1", "BeamTube2", "BeamTube3"], // logical volumes to place (names without the 0x... suffix)
        "name_prefix": "CMS_"                                          // default "GDML_"
    },
    ...
}
```

`config/config_cms_tracker.json` (minimum bias, otherwise `config_minbias.json`)
and `config/config_geantino_scan_cms_tracker.json` (its material scan) use the
CMS tracker. The GDML file is not in the repository: it is made from CMSSW
with `util/cmssw/dump_cms_tracker.sh`, see
[CMS geometries from CMSSW](#cms-geometries-from-cmssw-issue-137) and
[The CMS Phase-1 tracker](#the-cms-phase-1-tracker).

## What COCOA does

- **Placement.** Every placement of a listed volume in the file's world is
  placed in `Inner_LV` (r < `Inner_calorimeter_layer`, |z| < r /
  tan θ(`Max_eta_of_barrel_region`), 1500 mm × 3194 mm in the shipped configs)
  at its position in that world. A volume that the file places twice (the CMS
  beam pipe, once per side) is placed twice. Nothing inside a listed volume is
  changed. Placements through replicas or parameterised volumes are rejected.
- **Reflections.** A placement with a reflection (`<scale>` with a negative
  determinant), of a listed volume or of one of its mothers, is imported as
  well (issue #228). Geant4's GDML reader turns it into a reflected copy of
  the volume, a logical volume of its own with reflected solid and daughters,
  placed with the remaining proper rotation. Such copies carry the name of
  the volume they reflect plus `_refl` (`<prefix><name>_refl`) in the
  `Volumes` tree and the geometry exports. List the volume itself, not its
  `_refl` copy: that stops the run. The CMS tracker dumps below contain no
  reflections (their `<scale>` elements are all positive).
- **COCOA's tracker is not built:** no silicon layers or disks, no backing, no
  ID-support iron, no detailed tracker material, no `MagField_LV`. The keys
  that configure them (`Use_inner_detector`, `Use_ID_support`,
  `Use_detailed_tracker_material` set to true, `Layer_backing_material`,
  `Layer_backing_thickness_mm`) and geometry variations
  (`Tracker_geometry_variation`, `--geometry-variation`) stop the run with
  status 1. The calorimeter is unchanged.
- **Magnetic field.** The uniform field fills all of `Inner_LV`, i.e. it
  reaches the calorimeter radius, where COCOA's track emulation assumes it
  ends. `Max_charged_track_length_in_field_mm` applies in the whole volume.
- **Truth record.** The imported volumes belong to `TrackerRegion` like
  COCOA's tracker, so the truth record (`particle_x0_tracker`, conversions,
  nuclear interactions, `Volumes.in_tracker`) works unchanged. Regions and
  production cuts stored in the file are not imported; COCOA's cuts apply.
- **Names.** Every volume, placement, solid and material the file defines is
  renamed to `name_prefix` + its name without memory addresses: the `0x...`
  suffix of Geant4's GDML writer and addresses inside names, as in DD4hep-based
  CMS dumps (`CMS_Tracker`, `CMS_Silicon`). Without them, the geometry
  fingerprint is the same for every dump of the same geometry. NIST materials
  (`G4_*`) that the file only refers to keep their names. Elements and isotopes only lose the addresses. Names do
  not affect transport: COCOA recognises its calorimeter cells, iron gap and
  outermost tracker layer by identity (registered when it builds them), so an
  imported volume never counts as one of them, whatever its name (issue #161).
  The prefix keeps imported names apart from COCOA's in the output; it may not
  start with `ECAL`, `HCAL` or `Inner`. The `Volumes` and `Materials` trees also list what the
  file defines but COCOA does not place (the mothers of the listed volumes).
- **References.** A `ref` in the file finds what the file itself defines,
  whatever COCOA's or Geant4's objects are called. (Geant4 ignores the `0x...`
  suffix in references to materials, elements and isotopes.) A material the file defines
  as `G4_Fe` or `Liquid_Argon` has the density and composition given in the file
  and becomes `<name_prefix>G4_Fe`; COCOA's calorimeter keeps its own. Before
  issue #341, COCOA's object of the same name was used without an error, also for
  elements, isotopes, solids and volumes. For the CMS dumps below the fix changes
  only the last digits of some molar masses (relative 1e-14, no change of X0),
  but therefore also the geometry fingerprint. What the file does not define is looked
  up among the NIST materials and elements, e.g. `G4_Si`, which it then shares
  with COCOA. Isotopes, elements and materials must be defined before they are used,
  and entries whose names differ only in the `0x...` suffix must have the same
  properties, because Geant4 would otherwise pick one by their order in the file;
  module files (`<file name="..."/>`) are only checked for repeated materials.
  A violation, any other unresolved reference and every other error Geant4 finds in the file stop the run with status 1 and a
  message with the file and the name (issue #233).
- **Checks.** The placements in `Inner_LV` are always checked for overlaps:
  a volume that sticks out of `Inner_LV` or overlaps another imported volume
  stops the run. With `Check_Geometry_overlap`, every placement inside the
  imported volumes is checked as well, once per distinct mother volume; overlaps
  there are reported as warnings with a count
  (`Tracker_gdml: overlap check inside the imported volumes: N of M placements overlap`),
  and `RunInfo` records both numbers (`tracker_gdml_placements_checked`,
  `tracker_gdml_placements_overlapping`; −1 without the check). They do not stop
  the run, because official CMS geometries contain some (see the table below).
- **Metadata.** `RunInfo` records `tracker_gdml_file`, `tracker_gdml_md5`,
  `tracker_gdml_volumes` and `tracker_gdml_name_prefix`; the geometry
  fingerprint covers the imported content. `use_inner_detector`,
  `use_id_support` and `use_detailed_tracker_material` are 0 and
  `layer_backing_material` is empty.

## Not supported with an imported tracker

- **Track emulation** (`track_*`, used by topo-clustering, particle flow and
  superclustering in `Standard` mode) uses COCOA's fixed layer radii and
  resolution tables. It still runs but does not describe the imported tracker.
  Truth-level studies are not affected.
- **Inner-detector extrapolation** (`particle_eta_extrap_its`,
  `particle_phi_extrap_its`) is filled in COCOA's outermost tracker layer
  (registered placements of COCOA's own tracker), which does not exist; the columns keep their
  default, the particle's direction at production.
- **Geometry variations.** B0–B4 modify COCOA's tracker components. A variation
  concept for imported trackers (e.g. a density scale per sub-detector, extra
  volumes in gaps) would be a separate feature.

## CMS geometries from CMSSW (issue #137)

CMSSW (Apache-2.0, on `/cvmfs/cms.cern.ch`) writes the Geant4 geometry of any of
its geometry scenarios as GDML (`g4SimHits.FileNameGDML`). `util/cmssw/`
contains the dump configuration and a driver that sets up CMSSW, dumps a
scenario and extracts the tracker and the beam pipe for `Tracker_gdml`:

```bash
COCOA/util/cmssw/dump_cms_tracker.sh 2018 <outdir>          # CMSSW_16_1_4 by default
# -> <outdir>/cms_2018_full.gdml, cms_2018_tracker.gdml, each with its .log and .provenance.txt
```

`--with-timing` (Phase-2 scenarios only) keeps the Barrel Timing Layer (file
`cms_<scenario>_tracker_with_timing.gdml`) and fails if the dump has none inside
the tracker; `--reuse-dump` extracts from an
existing `cms_<scenario>_full.gdml` instead of running CMSSW again. Only the
scenarios in the table below are accepted (issue #236).
`--tracker-xml DIR [--tag NAME]` (Phase-2 scenarios) replaces the scenario's
tracker with a tracker exported by tkLayout (`tklayout --xml`); the outputs
are then named `cms_<scenario>_<NAME>_*`. See
[tklayout.md](tklayout.md#from-a-tklayout-layout-to-cocoa-issue-139).
`CMSSW_RELEASE`, `SCRAM_ARCH` and `CMSSW_AREA` (where the CMSSW project area is
created, default `<outdir>/cmssw`) can be set in the environment. A dump takes
15–45 s and up to 1.3 GB.

Everything is made in a staging directory in `<outdir>` and moved into place
when generation, extraction and checksums have succeeded. A failed or
interrupted run leaves the earlier files as they were and keeps its log as
`cms_<scenario>.failed-<time>.log` (issue #249). If earlier files cannot be put
back, e.g. on a file-system error, the hidden staging directory that holds them
is kept and its path printed. CMSSW is started only if every
step of its setup succeeded and the requested release and architecture are
active (issue #235).

`cms_<scenario>_full.provenance.txt` is the generation record of the full dump:
release, scenario, era, command and SHA-256. `--reuse-dump` never changes it or
`cms_<scenario>_full.log`; it stops if the dump, the scenario or the tkLayout
XML does not match the record, or if the record is damaged (issue #231). The record of each extracted
tracker, `cms_<scenario>_tracker.provenance.txt`, has the extraction command,
the SHA-256 of both files and a copy of the generation record, or "unknown" if
there is none. Earlier versions wrote one `cms_<scenario>.provenance.txt` and
`.log` for both; such a record is still read, unless it was written by
`--reuse-dump`, which replaced the original release. The files are not in the repository;
the dumps of all scenarios below are kept locally in
`geometry_examples/cmssw_CMSSW_16_1_4/` (with a README listing them). The
validated scenarios (CMSSW_16_1_4, el9_amd64_gcc13, 2026-12-16):

| Phase | Scenario | Era | Geometry | `Tracker_gdml` volumes | Internal overlaps |
|---|---|---|---|---|---|
| Phase-0 | `2016` | – | DDD | `Tracker`, `BeamTube1`–`3` | 37 (real, up to mm; TOB, TIB rails, BCM1F/PLT) |
| Phase-1 | `2017`, `2018` | – | DDD | `Tracker`, `BeamTube1`–`3` | 0 |
| Phase-1, Run 3 | `2024`, `2026` | `Run3_2024`, `Run3_2026` | DD4hep | `tracker_Tracker`, `beampipe_BeamTube1`, `_2`, `_4` | 6 (rounding: 1.5 nm, 47 fm) |
| Phase-2 | `Run4D121` (baseline, tracker T35), `Run4D114` (T39) | `Phase2C22I13M9`, `Phase2C17I13M9` | DDD | `Tracker`, `BeamTube1`, `2`, `4` | 0 |
| Phase-1, material variants | `2018FlatMinus10Percent`, `…Minus05…`, `…Plus05…`, `…Plus10…`, `2018ZeroMaterial` | – | DDD | as `2018` | 0 |
| Run 3, material variants | `2024FlatMinus10Percent` … `2024ZeroMaterial` | `Run3_2024` | DD4hep | as `2024` | 6 (rounding) |

Other scenarios (`Configuration/Geometry/README.md` in CMSSW lists them, e.g.
`2015`, `2021`–`2025`, `Run4D104`–`D125`, and the material variants of
`2017Plan1` and `2021`–`2025`) work the same way with `dump_gdml_cfg.py
scenario=… era=… dd4hep=…`; the era registers the sensitive detectors of the
scenario, and Run-3 eras need `dd4hep=1`.

**Official tracker-material variants.** `<year>FlatMinus10Percent`,
`FlatMinus05Percent`, `FlatPlus05Percent`, `FlatPlus10Percent` scale the
density of every passive tracker material by 0.90, 0.95, 1.05, 1.10;
`ZeroMaterial` sets it to about zero. The silicon sensors, the beam pipe
(beryllium, aluminium 2219), PEEK, air and vacuum are not scaled (294 of the
300 tracker materials are). The tracker X0 therefore changes by less than the
nominal percentage: −10 % gives 0.926 of nominal at |η| ≈ 0.1 and 0.905–0.911
at |η| ≥ 1; `ZeroMaterial` keeps 26 % at |η| ≈ 0.1 and 5–11 % at |η| ≥ 1
(mostly silicon). The geometry is otherwise identical to the nominal year.

Notes:

- **The Phase-2 `Tracker` volume also holds the Barrel Timing Layer** of the
  MIP timing detector (0.38 X0 at η ≈ 0, r ≈ 1.15 m). The driver drops it
  (`gdml_extract.py --drop BarrelTimingLayer`); `--with-timing` keeps it. The
  endcap timing layer is outside `Tracker`.
- **Names.** DD4hep-based dumps prefix names with their namespace
  (`tracker_Tracker`) and their solids carry a second memory address inside the
  name. COCOA removes every address from imported names, so the geometry
  fingerprint is the same for every dump of a scenario.
- Dumps of the same scenario differ in the memory addresses only: imported in
  COCOA they give the same geometry fingerprint and the same X0 per geantino.
- 2017 and 2018 have the same tracker, so have 2024 and 2026, and Run4D114 and
  Run4D121 (in material: their trackers differ in pixel sensor types only).

X/X0 of the tracker and the beam pipe inside it, geantino scan (4000 geantinos,
|η| < 3, ±0.05 windows):

| \|η\| | 0.1 | 0.5 | 1.0 | 1.3 | 1.6 | 2.0 | 2.4 | 2.8 |
|---|---|---|---|---|---|---|---|---|
| 2016 (Phase-0) | 0.386 | 0.649 | 1.275 | 1.979 | 1.912 | 1.650 | 1.232 | 0.940 |
| 2018 (Phase-1) | 0.383 | 0.653 | 1.283 | 1.850 | 1.798 | 1.496 | 1.292 | 1.525 |
| 2024 (Phase-1, Run 3) | 0.381 | 0.650 | 1.279 | 1.848 | 1.801 | 1.496 | 1.293 | 1.525 |
| Run4D121 (Phase-2, without BTL) | 0.367 | 0.417 | 0.600 | 0.811 | 0.778 | 0.726 | 1.039 | 0.965 |
| Run4D121 with BTL | 0.751 | 0.836 | 1.187 | 1.575 | 0.796 | 0.726 | 1.039 | 0.965 |

The Phase-2 tracker (T35) was designed with tkLayout, the CMS tracker layout
tool. [tklayout.md](tklayout.md) describes how to run it locally on the same
layout (`OT800_IT711`), compares its material budget with the Run4D121 row
above, and lists the outputs that the follow-up issues use (#139–#143),
including tkLayout layouts exported to CMSSW and from there to GDML.

## The CMS Phase-1 tracker

The example configs use the tracker of the CMS 2018 geometry scenario, written
as GDML by CMSSW_16_1_4 (Apache-2.0) and reduced to the tracker and the beam
pipe inside `Inner_LV`:

```
geometry_examples/cmssw_CMSSW_16_1_4/cms_2018_tracker.gdml
```

It is made with `util/cmssw/dump_cms_tracker.sh 2018 <outdir>` (see
[above](#cms-geometries-from-cmssw-issue-137)), which runs

```bash
python3 COCOA/util/gdml_extract.py cms_2018_full.gdml cms_2018_tracker.gdml \
    --keep Tracker --keep BeamTube1 --keep BeamTube2 --keep BeamTube3
```

on the CMSSW dump. The extract keeps the `Tracker` volume and the three
beam-pipe sections along it with their contents and their mothers (`OCMS`,
`CMSE`, `BEAM`) for the placement, and drops everything else, including
per-volume production cuts and regions. A comment at the top records the input
file, its SHA-256 and the kept volumes; the same input gives the same file.

`Tracker` is an air-filled polycone (r ≤ 1233 mm, |z| ≤ 2932 mm, inner radius
25 mm at |z| < 1069 mm); `BeamTube1` is the beryllium pipe (r ≤ 22.5 mm,
|z| < 1449.5 mm), `BeamTube2`/`BeamTube3` the aluminium cones up to
z = 3120 mm (r ≤ 65 mm). `BeamTube8`, a stainless-steel flange at
z = 3120–3162 mm (|η| ≈ 4.6), would also fit into `Inner_LV` but is left out.

**History.** The import was first validated (table below) with `cms2018.gdml`,
a GDML dump of an older, unrecorded CMSSW release that could not be loaded as
is (a boolean solid in the muon system referred to a physical volume). Its
tracker has the same structure as the CMSSW_16_1_4 dump of 2018 (all 394,874
volume instances, the same counts per volume). On the same 4000 geantinos the
X0 agrees to a median relative difference of 1.5e-7, at most 1 %, 0.15 % less
in the new dump on average; the only difference is the material
`SupplyTubeConn3_Upgrade` (pixel supply-tube connector), whose X0 is 12 %
larger in CMSSW_16_1_4 at the same density. A Phase-0 file, `cms.gdml`, was
also an older CMSSW dump: it differs from the CMSSW_16_1_4 dumps of 2015 and
2016 in the forward-pixel services (8 pilot-blade port cards, three materials;
8 % of geantinos differ by more than 1 % in X0). Both old files are no longer
used.

### What is imported, and what is not

COCOA imports exactly the listed volumes with everything inside them; it does
not decide what belongs to the tracker. In CMS, `Tracker` holds the silicon
detectors and the tracker's own infrastructure (supports, cables and cooling,
thermal screen, bulkheads, patch panels, the laser alignment system). It also
holds, depending on the scenario, detectors that are not part of the tracker,
which are then imported with it:

| CMSSW scenario | Inside `Tracker` besides the tracker |
|---|---|
| 2018 (the example) | nothing |
| 2016 (Phase-0), 2024 (Run 3) | the luminosity detectors BCM1F and PLT, near the beam pipe, far forward |
| Phase-2 (Run4D121) | the Barrel Timing Layer of the MIP timing detector (0.38 X0 at η ≈ 0, r ≈ 1.15 m); `dump_cms_tracker.sh` drops it (`gdml_extract.py --drop BarrelTimingLayer`) |

The beam pipe is not inside `Tracker` (CMS places it in `BEAM`), hence the
`BeamTube*` entries; without them there is no beam pipe at all.

In the space of COCOA's tracker region (r < 1500 mm, |z| < 3194 mm), a ray
trace of the full CMS geometry finds, besides `Tracker` and the beam pipe:

| CMS volume | Material in that space | Imported |
|---|---|---|
| ECAL barrel (`CALO`) | starts at r ≈ 1.29 m; up to 31 X0 at \|η\| ≈ 1.45 | no (COCOA keeps its own calorimeter) |
| Phase-2 endcap calorimeter front (`CALO`/`CALOEC`) | up to 1.8 X0 at \|η\| ≈ 3 | no |
| `TrackerPixelNose` (2018, 2024) | ≤ 0.035 X0 at \|η\| ≈ 3.3–3.4 | no (beyond the acceptance) |
| further beam-pipe sections | at \|η\| ≳ 4.6 | no |
| CMS air | ≤ 0.003 X0 | no |

So with the CMS tracker the space between the tracker's outer edge
(r = 1233 mm) and COCOA's calorimeter (r = 1500 mm) is vacuum, where CMS has
its ECAL from r ≈ 1.29 m on. The tracker truth is not affected, but particles
reach the calorimeter about 0.2 m later than in CMS and bend in the field over
that distance, so calorimeter-face positions differ from CMS.

**Volumes that do not fit.** Every imported placement is checked against
`Inner_LV` and the other imported volumes (2000 surface points each), whether
or not `Check_Geometry_overlap` is set; a volume that sticks out stops the run
with status 1. Nothing is resized. To fit a larger tracker, enlarge
`Inner_LV` through `Inner_calorimeter_layer` (radius) and
`Max_eta_of_barrel_region` (half length = radius × sinh η), which also moves
the calorimeter. The CMS tracker fits with r ≤ 1233 mm and |z| ≤ 2935 mm; the
next CMS beam-pipe section (`BeamTube9`, from z = 3162 mm) would not.

### Validation (2026-12-16, with `cms2018.gdml`)

| Check | Result |
|---|---|
| Overlaps (Geant4, combined geometry) | none: the 7 placements in `Inner_LV`, and 0 of 6888 placements inside the imported volumes |
| X/X0 vs \|η\|, 8000 geantinos, ±0.05 windows vs the φ-averaged CMS ray trace of issue #121 | 0.1: 0.395 (0.39), 1.0: 1.278 (1.30), 1.3: 1.872 (1.85), 1.6: 1.799 (1.81), 2.0: 1.505 (1.51), 2.4: 1.313 (1.34) |
| \|η\| = 0.5 | 0.646 in the window vs 0.70 in the table: a local maximum (0.718 at exactly 0.5 in a TGeo trace of the same geometry); not an import difference |
| Same geometry as the file | path length per material along 180 rays identical in a TGeo trace of the extract and of COCOA's exported GDML (all non-air materials) |
| Closure, geantinos | tracker X0 of 2000 geantinos vs a TGeo trace of the exported GDML: median relative difference 3e-7 |
| Closure, photons | `particle_x0_tracker` of 2000 unconverted, unscattered 1–10 GeV photons vs the same trace: median 6e-7, all below 1e-3 |
| Conversion rate, 20 000 photons, 1–10 GeV, \|η\| < 2.5 | 0.952 ± 0.009 of 7/9 per X0; by material: Z_eff > 15 0.986 ± 0.022 (as Fe in COCOA's tracker), Al/Si 0.948 ± 0.023, C and polymers 0.918 ± 0.028. The rate per X0 falls with Z at these energies; two thirds of the CMS X0 is in light materials |
| COCOA's tracker unchanged | without the key, the geometry fingerprint and the geantino scan of `config_geantino_scan.json` and `config_geantino_scan_minbias_geometry.json` are identical to main |

`tests/test_gdml_tracker.py` repeats the material curve and the closure with
the CMSSW_16_1_4 tracker when
`geometry_examples/cmssw_CMSSW_16_1_4/cms_2018_tracker.gdml` exists; its X/X0
values differ from those of `cms2018.gdml` by at most 0.5 %.

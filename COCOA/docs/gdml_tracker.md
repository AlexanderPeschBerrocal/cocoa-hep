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
CMS tracker. The GDML file is not in the repository; see
[The CMS Phase-1 tracker](#the-cms-phase-1-tracker).

## What COCOA does

- **Placement.** Every placement of a listed volume in the file's world is
  placed in `Inner_LV` (r < `Inner_calorimeter_layer`, |z| < r /
  tan θ(`Max_eta_of_barrel_region`), 1500 mm × 3194 mm in the shipped configs)
  at its position in that world. A volume that the file places twice (the CMS
  beam pipe, once per side) is placed twice. Nothing inside a listed volume is
  changed. Placements through replicas or parameterised volumes and reflected
  placements are rejected.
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
  renamed to `name_prefix` + its name without the `0x...` pointer suffix of
  Geant4's GDML writer (`CMS_Tracker`, `CMS_Silicon`). NIST materials (`G4_*`)
  keep their names. Elements and isotopes only lose the suffix. The prefix
  keeps imported names apart from COCOA's: calorimeter cells are recognised by
  names starting with `ECAL`/`HCAL`, so the prefix may not start with `ECAL`,
  `HCAL` or `Inner`. The `Volumes` and `Materials` trees also list what the
  file defines but COCOA does not place (the mothers of the listed volumes).
- **Checks.** The placements in `Inner_LV` are always checked for overlaps:
  a volume that sticks out of `Inner_LV` or overlaps another imported volume
  stops the run. With `Check_Geometry_overlap`, every placement inside the
  imported volumes is checked as well, once per distinct mother volume; overlaps
  there are reported as warnings with a count
  (`Tracker_gdml: overlap check inside the imported volumes: N of M placements overlap`).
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
  (`*outermostInner` volumes), which does not exist; the columns keep their
  default, the particle's direction at production.
- **Geometry variations.** B0–B4 modify COCOA's tracker components. A variation
  concept for imported trackers (e.g. a density scale per sub-detector, extra
  volumes in gaps) would be a separate feature.

## The CMS Phase-1 tracker

The example configs use the tracker of the CMS 2018 geometry scenario, written
as GDML by CMSSW_16_1_4 (Apache-2.0) and reduced to the tracker and the beam
pipe inside `Inner_LV`:

```
geometry_examples/cmssw_CMSSW_16_1_4/cms_2018_tracker.gdml
```

The file is not in the repository. CMSSW writes the Geant4 geometry of a
scenario as GDML with `g4SimHits.FileNameGDML`; `util/gdml_extract.py` then
keeps the tracker:

```bash
python3 COCOA/util/gdml_extract.py cms_2018_full.gdml cms_2018_tracker.gdml \
    --keep Tracker --keep BeamTube1 --keep BeamTube2 --keep BeamTube3
```

The extract keeps the `Tracker` volume and the three beam-pipe sections along
it with their contents and their mothers (`OCMS`, `CMSE`, `BEAM`) for the
placement, and drops everything else, including per-volume production cuts and
regions. A comment at the top records the input file, its SHA-256 and the kept
volumes; the same input gives the same file. A script that sets up CMSSW,
dumps a scenario and extracts the tracker, for the Phase-0, Phase-1 and
Phase-2 geometries and the official material variants, comes with issue #137.

`Tracker` is an air-filled polycone (r ≤ 1233 mm, |z| ≤ 2932 mm, inner radius
25 mm at |z| < 1069 mm); `BeamTube1` is the beryllium pipe (r ≤ 22.5 mm,
|z| < 1449.5 mm), `BeamTube2`/`BeamTube3` the aluminium cones up to
z = 3120 mm (r ≤ 65 mm). `BeamTube8`, a stainless-steel flange at
z = 3120–3162 mm (|η| ≈ 4.6), would also fit into `Inner_LV` but is left out.

**History.** The import was first validated (table below) with `cms2018.gdml`,
a GDML dump of an older, unrecorded CMSSW release that could not be loaded as
is (a boolean solid in the muon system referred to a physical volume). Its
tracker has the same structure as the CMSSW_16_1_4 dump (all 394,874 volume
instances); one material differs (`SupplyTubeConn3_Upgrade`, X0 12 % larger
in CMSSW_16_1_4), and the X0 per geantino agrees within 1 %. The file is no
longer used.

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

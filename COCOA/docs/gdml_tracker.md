# Tracker from a GDML file

`Geometry_definition.Tracker_gdml` replaces COCOA's own tracker with volumes
read from a GDML file (issue #121). It is meant for a realistic reference
geometry next to the toy benchmarks, in the first place the CMS Phase-1
tracker. It is not a replacement of the toy tracker for the benchmarks B0–B4.

```jsonc
"Geometry_definition": {
    "Tracker_gdml": {
        "file": "../geometry_examples/cms2018_tracker.gdml",          // absolute, or relative to the working directory or to this config file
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

`cms2018.gdml` (SHA-256
`e2829e1cff5cef754f0379de41857d6711943890bab02658c4e7725f88ac6d35`) contains
the full CMS detector with the Phase-1 tracker. Neither Geant4 nor ROOT can
load it as is: a boolean solid in the muon system refers to
`MBSLPhiGas0x7f4a8edf9dc0`, which is a physical-volume name and not a defined
solid. `util/gdml_extract.py` writes a tracker-only file that leaves the muon
system out:

```bash
python3 COCOA/util/gdml_extract.py cms2018.gdml COCOA/geometry_examples/cms2018_tracker.gdml \
    --keep Tracker --keep BeamTube1 --keep BeamTube2 --keep BeamTube3
```

The output (2.7 MB, MD5 `bbbcff10801cc713f35fd3b300428bde`) keeps the
`Tracker` volume and the three beam-pipe sections inside |z| < 3120 mm with
their contents and their mothers (`OCMS`, `CMSE`, `BEAM`) for the placement,
and drops everything else, including per-volume production cuts and regions. A
comment at the top records the input file, its SHA-256 and the kept volumes;
the same input gives the same file. The further beam-pipe sections
(`BeamTube8` onwards, stainless steel from z = 3120 mm) end beyond `Inner_LV`
and are not imported.

`Tracker` is an air-filled polycone (r ≤ 1233 mm, |z| ≤ 2932 mm, inner radius
25 mm at |z| < 1069 mm); `BeamTube1` is the beryllium pipe (r ≤ 22.5 mm,
|z| < 1449.5 mm), `BeamTube2`/`BeamTube3` the aluminium cones up to
z = 3120 mm (r ≤ 65 mm).

**Provenance.** Where `cms2018.gdml` comes from (CMSSW release, geometry tag)
and under which licence it may be redistributed is not known. Find out before
the geometry is used in a paper or the file is shared.

### Validation (2026-12-16)

| Check | Result |
|---|---|
| Overlaps (Geant4, combined geometry) | none: the 7 placements in `Inner_LV`, and 0 of 6888 placements inside the imported volumes |
| X/X0 vs \|η\|, 8000 geantinos, ±0.05 windows vs the φ-averaged CMS ray trace of issue #121 | 0.1: 0.395 (0.39), 1.0: 1.278 (1.30), 1.3: 1.872 (1.85), 1.6: 1.799 (1.81), 2.0: 1.505 (1.51), 2.4: 1.313 (1.34) |
| \|η\| = 0.5 | 0.646 in the window vs 0.70 in the table: a local maximum (0.718 at exactly 0.5 in a TGeo trace of the same geometry); not an import difference |
| Same geometry as the file | path length per material along 180 rays identical in a TGeo trace of `cms2018_tracker.gdml` and of COCOA's exported GDML (all non-air materials) |
| Closure, geantinos | tracker X0 of 2000 geantinos vs a TGeo trace of the exported GDML: median relative difference 3e-7 |
| Closure, photons | `particle_x0_tracker` of 2000 unconverted, unscattered 1–10 GeV photons vs the same trace: median 6e-7, all below 1e-3 |
| Conversion rate, 20 000 photons, 1–10 GeV, \|η\| < 2.5 | 0.952 ± 0.009 of 7/9 per X0; by material: Z_eff > 15 0.986 ± 0.022 (as Fe in COCOA's tracker), Al/Si 0.948 ± 0.023, C and polymers 0.918 ± 0.028. The rate per X0 falls with Z at these energies; two thirds of the CMS X0 is in light materials |
| COCOA's tracker unchanged | without the key, the geometry fingerprint and the geantino scan of `config_geantino_scan.json` and `config_geantino_scan_minbias_geometry.json` are identical to main |

`tests/test_gdml_tracker.py` repeats the material curve and the closure when
`geometry_examples/cms2018_tracker.gdml` exists.

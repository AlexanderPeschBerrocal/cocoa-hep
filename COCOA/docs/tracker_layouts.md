# Tracker layouts

COCOA's own tracker (not one imported with `Tracker_gdml`, see
[gdml_tracker.md](gdml_tracker.md)) comes in two layouts, chosen with
`Geometry_definition.Tracker_layout`:

```jsonc
"Geometry_definition": {
    "Use_inner_detector": true,
    "Use_detailed_tracker_material": true,   // required by "lhc_like"
    "Tracker_layout": "lhc_like",            // "toy" (default) or "lhc_like"
    "Layer_backing_thickness_mm": 3.5        // optional; default 3.5 mm with "lhc_like"
}
```

| Layout | Configuration | Idea |
|---|---|---|
| `toy` (default) | `config_minbias.json` | The original simplified tracker: silicon cylinders and disks, each with a uniform backing, plus thin supports, pipes, boards and endplates. Unchanged by this option. |
| `lhc_like` | `config_minbias_lhc_like.json` | CMS/ATLAS-like at the level of continuous cylinders and disks: realistic amount of material versus η, a services peak at the barrel/endcap transition, a CMS/ATLAS-like material composition and endcap layout. No modules, tilts or overlaps. |

`RunInfo.tracker_layout` records the layout (empty with `Tracker_gdml`); the
geometry fingerprint distinguishes the layouts as well.

## What `lhc_like` changes

The barrel layers (5 pixel, 4 strip) and the detailed passive material of the
toy layout stay. In addition:

| Component (variation name) | Geometry | Material |
|---|---|---|
| `layer_backing` | behind every layer and disk, `Layer_backing_thickness_mm` (default 3.5 mm) | tracker-module mixture instead of a NIST material |
| `strip_module_extra` | 4.5 mm in front of each strip layer, \|z\| < 1150 mm | tracker-module mixture (double-sided strip modules, hybrids) |
| `barrel_cables` | in front of each strip layer, thickness growing from 1 mm at z = 0 to 12 mm at \|z\| = 1150 mm | service mixture |
| `pixel_flange_services` | disks r = 45–265 mm at \|z\| = 290–302 mm | service mixture |
| `pixel_services` | cylinders r = 138–143 mm, \|z\| = 950–2690 mm, and r = 172–180 mm, \|z\| = 700–2690 mm | service mixture |
| `transition_services` | annuli from \|z\| = 1165 mm outwards: r = 230–350 mm (20 mm thick), 350–650 mm (60 mm), 650–1005 mm (70 mm) | service mixture |
| `endcap_disk_services` | annuli starting 10 mm behind the centre of each strip disk except the last: r = 230–500 mm (7 mm thick), 500–1000 mm (10 mm) | service mixture |
| `endcap_services` | annuli from \|z\| = 2720 mm outwards: r = 40–500 mm (40 mm thick), 500–1050 mm (30 mm) | service mixture |

The endcap is replaced by 4 pixel disks per side at \|z\| = 350, 420, 530 and
670 mm (r = 39–271 mm) and 7 strip disks per side at \|z\| = 1300 to 2650 mm
(r = 230–1000 mm), each with its backing and carbon support disk. The last strip
disk is the outermost tracker layer.

Conversion tracks are kept if they start before the second strip layer: r < 562 mm
and \|z\| < 1500 mm (`toy`: 1600 mm).

The endcap services end at \|z\| = 2760 mm, 79.5 mm before the end of the tracker
volume for the shipped calorimeter (`Inner_calorimeter_layer` 1500,
`Max_eta_of_barrel_region` 1.5). With a smaller calorimeter COCOA stops with an
overlap error.

Mass fractions of the two mixtures (Geant4 NIST materials, and the liquid CO₂
at −20 °C that also fills the cooling pipes):

| | Density | G4_C | G4_Si | G4_Cu | G4_Al | G4_KAPTON | CO2_liquid |
|---|---:|---:|---:|---:|---:|---:|---:|
| `COCOA_TrackerModule` | 1.6 g/cm³ | 0.45 | 0.15 | 0.08 | 0.07 | 0.15 | 0.10 |
| `COCOA_TrackerServices` | 1.5 g/cm³ | 0.10 | — | 0.25 | 0.20 | 0.25 | 0.20 |

The densities average over the volume a component occupies (modules with gaps,
cables with air), so they are lower than the bulk densities.

All new components behave like the other detailed-tracker components in a
geometry variation ([geometry_variations/README.md](../config/geometry_variations/README.md)):
they can be switched off, scaled in density or given another material. A
variation that configures them with `Tracker_layout` `"toy"` stops with an error.
New volumes are always overlap-checked.

## Comparison with the CMS Phase-1 tracker

Straight rays from the origin through the exported GDML (ROOT radiation lengths,
φ-averaged, r < 1.4 m, \|z\| < 3.1 m). CMS: the CMSSW 2018 tracker and beam pipe
([gdml_tracker.md](gdml_tracker.md)).

| X/X0 by \|η\| | 0–0.5 | 0.5–1.0 | 1.0–1.5 | 1.5–2.0 | 2.0–2.5 | 2.5–3.0 |
|---|---:|---:|---:|---:|---:|---:|
| `toy` | 0.26 | 0.32 | 0.36 | 0.46 | 0.38 | 0.28 |
| `lhc_like` | 0.41 | 0.65 | 1.44 | 1.57 | 1.28 | 1.28 |
| CMS 2018 | 0.52 | 0.84 | 1.77 | 1.62 | 1.40 | 1.45 |
| `lhc_like` / CMS | 0.80 | 0.77 | 0.81 | 0.97 | 0.92 | 0.88 |

At \|η\| < 0.2, `lhc_like` has 0.37 X0 (CMS 0.40, `toy` 0.25); its peak is 1.89 at
\|η\| ≈ 1.7 (CMS 2.00 at 1.5).

Share of X/X0 by element (each material's 1/X0 split by element):

| \|η\| 1.0–2.0 | Si | C | H, N, O, F | Al | Cu and heavier |
|---|---:|---:|---:|---:|---:|
| `toy` | 8 % | 87 % | 0 % | 1 % | 2 % |
| `lhc_like` | 8 % | 27 % | 13 % | 16 % | 36 % |
| CMS 2018 | 11 % | 25 % | 13 % | 15 % | 36 % |

Photon conversions per event in tracker-only minimum-bias events (production
configuration, the same 2000 generator events for all three; vertex
η from the nominal interaction point):

| | all | \|η\| < 1 | 1–1.5 | 1.5–2 | 2–2.5 | 2.5–3 |
|---|---:|---:|---:|---:|---:|---:|
| `toy` | 1.84 | 0.50 | 0.33 | 0.43 | 0.33 | 0.23 |
| `lhc_like` | 6.11 | 0.90 | 1.12 | 1.34 | 1.25 | 1.41 |
| CMS 2018 | 6.92 | 1.08 | 1.30 | 1.43 | 1.33 | 1.65 |

`lhc_like` takes 0.17 s per event (`toy` 0.10 s, CMS 2018 0.38 s). X0/λ of the
mixtures: 0.35 (module), 0.26 (services); pure carbon 0.53.

What `lhc_like` deliberately does not copy: the material stays concentrated in
continuous shells around the layers and in service disks and cylinders, whereas CMS
spreads it almost continuously through the volume; the tracker volume is vacuum
(CMS: air); there are 4 strip barrel layers (CMS: 10).

The benchmark variations B0–B4 run unchanged with `lhc_like`. Their effect on
X/X0 relative to the `lhc_like` nominal: B1 +1.4 % (\|η\| < 0.5, φ-averaged), B2
≈ 0 (a displacement), B3 +4 to +4.5 % (\|η\| < 1), B4 +9.4 to +9.7 % (the beam pipe
and the silicon sensors stay nominal), comparable with the official CMS +10 %
material variant (+8 to +9.5 %). The `endcap_services` start at \|z\| = 2720 mm;
an analysis whose volume ends before that does not see them. Inside r < 1100 mm
and \|z\| < 2700 mm, `lhc_like` has 1.06 X0 at 2 < \|η\| < 2.5 and 1.00 X0 at
2.5 < \|η\| < 3 (CMS 1.09 and 1.16).

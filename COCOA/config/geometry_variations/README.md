# Tracker geometry variations

A *geometry variation* changes the inner-tracker material relative to the
nominal geometry without touching the code. It is used for the hidden-truth
benchmark geometries of the DRIFT material-inference studies, and for quick
"what does the detector look like without X" checks.

Every variation is one JSON file in this directory. Without a variation, COCOA
builds the nominal geometry exactly as before.

## Selecting a variation

Either on the command line, which takes precedence:

```sh
./COCOA -c config/config_minbias.json -g config/geometry_variations/B1_local_excess.json
```

or in the main configuration, inside `Geometry_definition`:

```json
"Tracker_geometry_variation": "config/geometry_variations/B1_local_excess.json"
```

With `-g`, the configuration's `Tracker_geometry_variation` is not read at all.
An empty string, or no key at all, means the nominal geometry. A relative path is
looked up relative to the working directory first and to the configuration file
second. Instead of a path, the key can also hold the variation object itself.

At start-up COCOA prints a summary of the variation it builds
(`Tracker geometry variation '...'`), so the job log records the geometry. The
output file records it too: `RunInfo` holds the variation's name, where it was
read from and its full JSON (`geometry_variation_*`, see `docs/output_schema.md`).
Set
`Save_geometry_gdml` / `Save_geometry_json` in the main configuration to export
the exact geometry of a sample.

## Benchmarks

| File | Benchmark | Change relative to nominal |
| --- | --- | --- |
| `B0_nominal.json` | closure | none |
| `B1_local_excess.json` | local defect | 6 mm Al segment, r = 180–186 mm, \|z\| < 150 mm, φ = 20–50° |
| `B2_displaced_support.json` | displacement | pixel support tube 15 mm further out in radius |
| `B3_complex.json` | complex | support tube sagged 8 mm, thin φ-local Cu excess, cable bundle ×1.5, smooth carbon perturbation at r = 470–473 mm |
| `B4_uniform_scale.json` | uniform variation | all inner-detector material ×1.10 in density |
| `example_no_services.json` | example | cooling, electronics, cables and endplates switched off |

All sizes and positions are placeholders until they are fixed in the analysis
(DoCo-exp-ind-analysis issue #8). Change them here, not in the code.

The benchmarks are meant to be run with `"Use_detailed_tracker_material": true`
(as in `config_minbias.json`). B2 and B3 change detailed-tracker components and
stop with an error without it; B1 and B4 would also run without it. B4 scales
the silicon layers, their iron backing and the iron ID support as well.

## Format

All keys except `name` are optional. Lengths are in mm, angles in degrees.
Unknown keys, unknown component names and invalid values stop COCOA with an
error, so a typo cannot silently give the nominal geometry.

```jsonc
{
    "name": "B3_complex",                 // required; printed in the job log
    "description": "free text",

    // Switch detailed-tracker components off (true is the default).
    "components": { "cooling_pipes": false },

    // Multiply the density of components; "all" applies to every component
    // that has no own entry. A scaled material is named after its base and
    // factor (G4_C_x1p1000); scales that round alike get a longer name or a
    // numbered suffix, never another scale's density.
    "density_scale": { "all": 1.0, "cable_bundle": 1.5 },

    // Replace the material of a component by a Geant4 NIST material
    // (a composition change; density_scale is applied on top).
    "material_override": { "barrel_carbon_supports": "G4_Al" },

    // Pixel support tube: dr enlarges both semi-axes of the elliptical tube
    // (radial displacement); dx/dy/dz offset the tube with its rails.
    "pixel_support_tube": { "dr_mm": 0.0, "dx_mm": 0.0, "dy_mm": 0.0, "dz_mm": 0.0 },

    // Radial shift of a barrel layer's carbon support and cooling pipes
    // (layer index 0-4: pixel barrel, 5-8: strip barrel). The front-end
    // boards stay in place. Shifts below -0.2 mm (carbon support into the
    // layer backing) are rejected.
    "barrel_service_dr_mm": { "6": 20.0 },

    // Additional material as tube segments.
    "extra_volumes": [
        { "name": "excess", "material": "G4_Al", "density_scale": 1.0,
          "r_min_mm": 180, "r_max_mm": 186, "z_min_mm": -150, "z_max_mm": 150,
          "phi_min_deg": 20, "phi_max_deg": 50 }
    ],

    // Smoothly modulated material: a shell of n_phi x n_z tiles. Each tile has
    // the base material's density times
    //   f(phi, z) = baseline + sum_k a_k cos(m_k (phi - phi0_k)) exp(-(z - z0_k)^2 / (2 sigma_z_k^2))
    // at its centre, rounded to multiples of density_step. sigma_z_mm <= 0 (the
    // default) means no z dependence. Tiles with f <= 0 stay empty.
    "modulated_shells": [
        { "name": "smooth", "material": "G4_C",
          "r_min_mm": 470, "r_max_mm": 473, "z_min_mm": -1000, "z_max_mm": 1000,
          "n_phi": 36, "n_z": 20, "baseline": 1.0, "density_step": 0.05,
          "modes": [ { "amplitude": 0.6, "m_phi": 1, "phi0_deg": 60 } ] }
    ]
}
```

### Components

| Component | Volumes | Can be switched off |
| --- | --- | --- |
| `silicon_layers` | silicon barrel layers and endcap disks | no |
| `layer_backing` | backing behind each silicon layer and disk (350 µm iron, or `Layer_backing_material`/`Layer_backing_thickness_mm`: 4.25 mm G4_C in `config_minbias.json`) | no |
| `id_support` | iron ID support between tracker and calorimeter (off in `config_minbias.json`) | no (use `Use_ID_support`) |
| `beam_pipe` | beryllium beam pipe | yes |
| `pixel_support_tube` | carbon pixel support tube | yes |
| `pixel_support_tube_rails` | iron guide rails inside the tube | yes |
| `barrel_carbon_supports` | carbon support cylinder of each barrel layer | yes |
| `cooling_pipes` | aluminium cooling pipes (8 per barrel layer) | yes |
| `coolant` | water inside the cooling pipes (switched off, the bore holds the surrounding medium) | yes |
| `electronics_boards` | polyethylene front-end boards at the barrel ends | yes |
| `electronics_copper` | copper layer of the front-end boards | yes |
| `endcap_backing` | carbon backing disks of the endcap layers | yes |
| `cable_bundle` | Kapton cable cylinder at r = 1010–1012 mm | yes |
| `service_endplates` | polyethylene service endplates at \|z\| = 2700 mm | yes |
| `service_endplates_copper` | copper layer of the service endplates | yes |

`layer_backing`, `silicon_layers` and `id_support` also exist without
`Use_detailed_tracker_material`; all other components need it.

### Overlaps

Every volume that a variation adds or moves is checked for overlaps with its
neighbours and with the tracker volume when the geometry is built, independent
of `Check_Geometry_overlap`. An overlap stops COCOA with an error. The free gaps
of the nominal geometry are, roughly (barrel, |z| < 280 mm for the pixel and
< 1150 mm for the strip layers):

| Between | Free radial range |
| --- | --- |
| pixel layers 0–1 | 44–74 mm |
| pixel layers 1–2 | 80–154 mm |
| pixel layers 2–3 | 161–212 mm |
| pixel layers 3–4 | 219–270 mm |
| pixel layer 4 – support tube | 277–323 mm (tube at 324–332 mm) |
| support tube – strip layer 0 | 333–404 mm |
| strip layers 0–1, 1–2, 2–3 | 411–561, 568–761, 768–999 mm |
| strip layer 3 – cable bundle | 1006–1009 mm (bundle at 1010–1012 mm) |

Silicon layer positions are fixed in `include/DetectorGeometryDefinitions.hh`.

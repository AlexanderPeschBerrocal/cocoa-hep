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
| `B4_uniform_scale.json` | uniform variation | inner-detector material ×1.10 in density, except the beam pipe and the silicon sensors |
| `example_no_services.json` | example | cooling, electronics, cables and endplates switched off |

All sizes and positions are placeholders until they are fixed in the analysis
(DoCo-exp-ind-analysis issue #8). Change them here, not in the code.

The benchmarks are meant to be run with `"Use_detailed_tracker_material": true`
(as in `config_minbias.json`). B2, B3 and B4 name detailed-tracker components
and stop with an error without it; B1 would also run without it. B4 scales
the configured layer backing (4.25 mm carbon in `config_minbias.json`, 350 µm
iron without the backing keys), the detailed passive material and, if
`Use_ID_support` is true, the ID-support iron as well (it is off in
`config_minbias.json`).

B4 leaves the beam pipe and the silicon sensors at nominal density. The beam
pipe fixes the photon flux in the material inference. If it were scaled along
with everything else, the 10 % more conversions would look like 10 % more flux,
and the material change would be nearly invisible. The amount of silicon in the
sensors is well known. For a scale that includes both, use
`"density_scale": { "all": 1.10 }`.

With `"Tracker_layout": "lhc_like"` (`config/config_minbias_lhc_like.json`,
`docs/tracker_layouts.md`) the variations act on the same components, plus the
`lhc_like` service components `strip_module_extra`, `barrel_cables`,
`pixel_services`, `pixel_flange_services`, `transition_services`,
`endcap_disk_services` and `endcap_services`. Configuring these with the toy layout is an error.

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
    // numbered suffix, never another scale's density. Equal scales of the
    // same base material share one material. A scaled density below the
    // Geant4 minimum (1e-25 g/cm3, the density of G4_Galactic) is rejected.
    "density_scale": { "all": 1.0, "cable_bundle": 1.5 },

    // Replace the material of a component by a Geant4 NIST material
    // (a composition change; density_scale is applied on top).
    "material_override": { "barrel_carbon_supports": "G4_Al" },

    // Pixel support tube: dr enlarges both semi-axes of the elliptical tube
    // (radial displacement); dx/dy/dz offset the tube with its rails.
    "pixel_support_tube": { "dr_mm": 0.0, "dx_mm": 0.0, "dy_mm": 0.0, "dz_mm": 0.0 },

    // Radial shift of a barrel layer's carbon support and cooling pipes
    // (layer key "0"-"4": pixel barrel, "5"-"8": strip barrel; exactly these
    // single-digit keys, so "01" or "+1" are rejected). The front-end
    // boards stay in place. Shifts below -0.2 mm (carbon support into the
    // layer backing) are rejected; with barrel_carbon_supports switched off
    // the limit is -1.5 mm (cooling pipes into the backing). A nonzero shift
    // with both barrel_carbon_supports and cooling_pipes switched off would
    // move nothing and is rejected.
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
| `layer_backing` | backing behind each silicon layer and disk (350 µm iron, or `Layer_backing_material`/`Layer_backing_thickness_mm`: 4.25 mm G4_C in `config_minbias.json`; the tracker-module mixture with `lhc_like`) | no |
| `id_support` | iron ID support between tracker and calorimeter (off in `config_minbias.json`) | no (use `Use_ID_support`) |
| `beam_pipe` | beryllium beam pipe | yes |
| `pixel_support_tube` | carbon pixel support tube | yes |
| `pixel_support_tube_rails` | two horizontal carbon plates (193 mm × 3.5 mm) that carry the guide rails, at the top and bottom inside the tube (y = ±295 mm) | yes |
| `barrel_carbon_supports` | carbon support cylinder of each barrel layer | yes |
| `cooling_pipes` | aluminium cooling pipes (8 per barrel layer) | yes |
| `coolant` | liquid CO₂ (−20 °C, 1.032 g/cm³) inside the cooling pipes (switched off, the bore holds the surrounding medium; `"material_override": { "coolant": "G4_WATER" }` gives the water of older samples) | yes |
| `electronics_boards` | polyethylene front-end boards at the barrel ends | yes |
| `electronics_copper` | copper layer of the front-end boards | yes |
| `endcap_backing` | carbon backing disks of the endcap layers | yes |
| `cable_bundle` | Kapton cable cylinder at r = 1010–1012 mm | yes |
| `service_endplates` | polyethylene service endplates at \|z\| = 2700 mm | yes |
| `service_endplates_copper` | copper layer of the service endplates | yes |
| `strip_module_extra`, `barrel_cables`, `pixel_flange_services`, `pixel_services`, `transition_services`, `endcap_disk_services`, `endcap_services` | only with `Tracker_layout` `"lhc_like"`, see `docs/tracker_layouts.md` | yes |

`layer_backing`, `silicon_layers` and `id_support` also exist without
`Use_detailed_tracker_material`; all other components need it.

### Overlaps

Every volume that a variation adds or moves is checked for overlaps with its
neighbours and with the tracker volume when the geometry is built, independent
of `Check_Geometry_overlap`. An overlap stops COCOA with an error.

The free radial ranges depend on the layer backing: the carbon support
cylinder, the cooling pipes and the front-end boards of each barrel layer sit
behind it and move out with its thickness. For the barrel (|z| < 280 mm for the
pixel and < 1150 mm for the strip layers), rounded inwards to whole mm:

| Between | Paper tracker (`config_minbias.json`, 4.25 mm carbon) | 350 µm iron backing (no backing keys) |
| --- | --- | --- |
| pixel layers 0–1 | 48–75 mm | 44–75 mm |
| pixel layers 1–2 | 84–155 mm | 80–155 mm |
| pixel layers 2–3 | 164–213 mm | 160–213 mm |
| pixel layers 3–4 | 222–271 mm | 218–271 mm |
| pixel layer 4 – support tube | 280–323 mm | 276–323 mm (tube at 324–332 mm) |
| support tube – strip layer 0 | 333–405 mm | 333–405 mm |
| strip layers 0–1 | 415–562 mm | 411–562 mm |
| strip layers 1–2 | 572–762 mm | 568–762 mm |
| strip layers 2–3 | 772–1000 mm | 768–1000 mm |
| strip layer 3 – cable bundle | none (< 1 mm) | 1006–1009 mm (bundle at 1010–1012 mm) |

The rail plates take part of the space between pixel layer 4 and the support
tube: r = 293–313 mm within 19° of φ = 90° and 270°, for |z| < 1150 mm. With the
4.25 mm backing this limits `pixel_support_tube` to `dr_mm` ≥ −12.8 and
|`dy_mm`| ≤ 12.8, and `barrel_service_dr_mm` of layer "4" to less than 13.3;
larger shifts stop with an overlap error.

Each range starts above the cooling pipes of the lower layer: the pipe centres
are at r = layer outer radius + 3.35 mm + (backing − 0.35 mm), with an outer
radius of 1.5 mm, e.g. 46.4 mm for pixel layer 0 of the paper tracker. The
pipes sit at eight φ positions only; between them the carbon support cylinder
(0.5 mm, 0.2 mm behind the backing) is the last volume. The table was derived
from the exported GDML (placed tube volumes); the overlap check at
construction remains the authority.

With `Tracker_layout` `"lhc_like"` less space is free: modules and cables take the
18 mm in front of each strip layer, and other services are listed in
`docs/tracker_layouts.md`. The transition services start at |z| = 1165 mm, 15 mm
behind the support tube, which limits its `dz_mm`.

Silicon layer positions are fixed in `include/DetectorGeometryDefinitions.hh`.

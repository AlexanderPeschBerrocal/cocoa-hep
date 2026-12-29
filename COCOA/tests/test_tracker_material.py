"""Full-executable regression: tracker material variations (issues #166, #174, #261).

Run in the COCOA runtime: python COCOA/tests/test_tracker_material.py EXECUTABLE
Requires numpy. Retains artifacts in a temporary directory.

Each case simulates one photon with config_minbias.json (detailed tracker) and
reads the exported geometry JSON.

#166, coolant switched off ({"components": {"coolant": false}}):
- every cooling pipe keeps its bore, now holding the pipe's surrounding medium
  instead of the coolant;
- the aluminium wall and end caps are unchanged (same pipe and bore volumes,
  same aluminium density);
- each pipe gets lighter by exactly (rho_coolant - rho_medium) * V_bore.
Before the fix the bore was omitted and filled with aluminium (+51 % mass).

Coolant: liquid CO2 at -20 degrees C (1.032 g/cm3, X0 = 351 mm from the PDG value
36.20 g/cm2). The material override G4_WATER changes the coolant volumes only.

#174, two components built from G4_C in this order, barrel_carbon_supports and
endcap_backing, with density scales that round alike (1.06251 and 1.0625,
0.000149 and 0.0001) in both orders, and twice the same scale:
- every volume gets the density of its own requested scale;
- different scales give different materials, an equal scale the same one.
Before the fix the second request could reuse the first one's material.

#261, the same two components:
- scales within 1e-9 of each other (1.0625 and 1.0625000005, in both orders)
  still get their own density; before, the second request reused the first
  one's material within a relative density tolerance of 1e-9, so the result
  depended on the construction order;
- G4_Galactic (the minimum density Geant4 supports) scaled by 2 is accepted
  and both components share one material;
- G4_Galactic x0.5 and G4_C x1e-30 are rejected with a diagnostic naming the
  component, material and minimum density. Before, Geant4 raised the density
  to its minimum with a warning, COCOA exited 0 and the second request
  created a duplicate material (G4_Galactic_x0p5000 and G4_Galactic_x0p5).
"""

from concurrent.futures import ThreadPoolExecutor
import copy
import json
from pathlib import Path
import resource
import subprocess
import sys
import tempfile

import numpy as np

FIRST, SECOND = "barrel_carbon_supports", "endcap_backing"
LV_PREFIX = {FIRST: "Inner_Detailed_Carbon_LV_", SECOND: "Inner_Detailed_EndcapBacking_LV_"}
PAIRS = [(1.06251, 1.0625), (1.0625, 1.06251), (0.000149, 0.0001), (0.0001, 0.000149), (1.0625, 1.0625),
         (1.0625, 1.0625000005), (1.0625000005, 1.0625), (1.0625, 1.062500002)]
GALACTIC = {FIRST: "G4_Galactic", SECOND: "G4_Galactic"}


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-tracker-material-"))
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    base = json.loads((cocoa / "config/config_minbias.json").read_text())
    for system in ("ECAL", "HCAL"):
        base["Geometry_definition"]["Detector_granularity"]["Number_of_pixels_" + system] = [8, 8, 8]

    def run(name, variation=None, expected=None):
        folder = output / name
        folder.mkdir()
        for asset in ("tracking_configuration", "pflow_configuration", "macro"):
            (folder / asset).symlink_to(cocoa / asset, target_is_directory=True)
        config = copy.deepcopy(base)
        config["Output_file_path"] = str(folder / "unused.root")
        config["Save_geometry_json"] = True
        (folder / "config.json").write_text(json.dumps(config))
        (folder / "input.mac").write_text(
            f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {cocoa / 'tests/fixtures/photon.hmc'}\n"
            "/run/beamOn 1\n")
        command = [str(executable), "-c", str(folder / "config.json"), "-m", str(folder / "input.mac"),
                   "-s", "123", "-n", "1", "-o", str(folder / "events.root")]
        if variation:
            (folder / "variation.json").write_text(json.dumps(variation))
            command += ["-g", str(folder / "variation.json")]
        with (folder / "run.log").open("w") as log:
            result = subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT, timeout=600)
        if expected:
            text = (folder / "run.log").read_text(errors="replace")
            assert result.returncode != 0, f"{name}: exit 0; see {folder}"
            assert all(part in text for part in expected), (name, expected, folder)
            return None
        assert result.returncode == 0, f"{name}: exit {result.returncode}; see {folder}"
        return json.loads((folder / "events.geometry.json").read_text())["volumes"]

    cases = {"nominal": None, "no_coolant": {"name": "no_coolant", "components": {"coolant": False}}}
    cases["water"] = {"name": "water", "material_override": {"coolant": "G4_WATER"}}
    for i, (a, b) in enumerate(PAIRS):
        cases[f"scales_{i}"] = {"name": f"scales_{i}", "density_scale": {FIRST: a, SECOND: b}}
    cases["galactic_x2"] = {"name": "galactic_x2", "material_override": GALACTIC,
                            "density_scale": {FIRST: 2.0, SECOND: 2.0}}
    rejected = {
        "galactic_x0p5": ({"name": "galactic_x0p5", "material_override": GALACTIC,
                           "density_scale": {FIRST: 0.5, SECOND: 0.5}},
                          [f"component '{FIRST}'", "G4_Galactic scaled by 0.5", "minimum density", "1e-25"]),
        "carbon_x1e-30": ({"name": "carbon_x1e-30", "density_scale": {FIRST: 1e-30, SECOND: 1e-30}},
                          [f"component '{FIRST}'", "G4_C scaled by 1e-30", "minimum density"]),
    }
    with ThreadPoolExecutor(4) as pool:
        geometry = dict(zip(cases, pool.map(lambda item: run(*item), cases.items())))
        list(pool.map(lambda item: run(item[0], *item[1]), rejected.items()))
    for name in rejected:
        print(f"PASS #261: {name} rejected with a diagnostic", flush=True)

    # Issue #166.
    def pipes(volumes):
        # The export lists every placement; logical volumes are what matter.
        by_lv = {v["logical_name"]: v for v in volumes}
        result = {}
        for v in by_lv.values():
            if not v["logical_name"].startswith("Inner_Detailed_CoolingPipe_LV_"):
                continue
            cores = [c for c in by_lv.values() if c["mother_logical_name"] == v["logical_name"]]
            assert len(cores) == 1, (v["logical_name"], [c["logical_name"] for c in cores])
            core = cores[0]
            rho_wall, rho_core = v["material"]["density_g_per_cm3"], core["material"]["density_g_per_cm3"]
            v_pipe, v_core = v["cubic_volume_mm3"], core["cubic_volume_mm3"]
            result[v["logical_name"]] = dict(
                core=core["logical_name"], core_material=core["material"]["name"],
                medium=by_lv[v["mother_logical_name"]]["material"]["name"],
                rho_medium=by_lv[v["mother_logical_name"]]["material"]["density_g_per_cm3"],
                wall_material=v["material"]["name"], rho_wall=rho_wall, rho_core=rho_core,
                v_pipe=v_pipe, v_core=v_core,
                mass=(rho_wall * (v_pipe - v_core) + rho_core * v_core) * 1e-3)  # g
        return result

    nominal, dry = pipes(geometry["nominal"]), pipes(geometry["no_coolant"])
    assert nominal and nominal.keys() == dry.keys(), (sorted(nominal), sorted(dry))
    for name, wet in nominal.items():
        empty = dry[name]
        assert wet["core"].startswith("Inner_Detailed_Coolant_LV_") and wet["core_material"] == "CO2_liquid", wet
        assert empty["core"].startswith("Inner_Detailed_CoolingPipeBore_LV_"), empty
        assert empty["core_material"] == empty["medium"], empty
        for key in ("wall_material", "rho_wall", "v_pipe", "v_core"):
            assert wet[key] == empty[key], (name, key, wet[key], empty[key])
        expected = wet["mass"] - (wet["rho_core"] - empty["rho_medium"]) * wet["v_core"] * 1e-3
        assert empty["mass"] < wet["mass"] and np.isclose(empty["mass"], expected, rtol=1e-12), (name, wet, empty)
    example = next(iter(nominal))
    print(f"PASS #166: {len(nominal)} pipe volumes keep their bore without coolant "
          f"({example}: {nominal[example]['mass']:.4f} g -> {dry[example]['mass']:.4f} g, "
          f"bore {dry[example]['core_material']})", flush=True)

    coolant = next(v for v in geometry["nominal"] if v["material"]["name"] == "CO2_liquid")["material"]
    assert np.isclose(coolant["density_g_per_cm3"], 1.032, rtol=1e-9), coolant
    assert np.isclose(coolant["radiation_length_mm"], 10 * 36.20 / 1.032, rtol=0.01), coolant
    materials = lambda volumes: {v["logical_name"]: v["material"] for v in volumes}
    co2, water = materials(geometry["nominal"]), materials(geometry["water"])
    assert co2.keys() == water.keys()
    changed = {name for name in co2 if co2[name] != water[name]}
    assert changed == {wet["core"] for wet in nominal.values()}, changed
    assert all(water[name]["name"] == "G4_WATER" for name in changed), changed
    print(f"PASS coolant: liquid CO2, {coolant['density_g_per_cm3']:.3f} g/cm3, X0 = "
          f"{coolant['radiation_length_mm']:.1f} mm; G4_WATER override changes {len(changed)} volumes", flush=True)

    # Issue #174.
    def carbon(volumes, component):
        found = {(v["logical_name"], v["material"]["name"], v["material"]["density_g_per_cm3"])
                 for v in volumes if v["logical_name"].startswith(LV_PREFIX[component])}
        assert found, component
        return found

    reference = {c: {lv: rho for lv, _, rho in carbon(geometry["nominal"], c)} for c in (FIRST, SECOND)}
    for i, scales in enumerate(PAIRS):
        volumes = geometry[f"scales_{i}"]
        materials = {}
        for component, scale in zip((FIRST, SECOND), scales):
            for lv, material, rho in carbon(volumes, component):
                assert np.isclose(rho / reference[component][lv], scale, rtol=1e-12, atol=0), \
                    (scales, component, lv, material, rho / reference[component][lv])
                materials.setdefault(component, set()).add(material)
        assert all(len(m) == 1 for m in materials.values()), materials
        assert (materials[FIRST] == materials[SECOND]) == (scales[0] == scales[1]), (scales, materials)
        print(f"PASS #174: {FIRST} x{scales[0]}, {SECOND} x{scales[1]} -> "
              f"{materials[FIRST].pop()}, {materials[SECOND].pop()}", flush=True)
    # Issue #261: a valid scale of the minimum-density material, one material for both.
    galactic = {}
    for component in (FIRST, SECOND):
        for lv, material, rho in carbon(geometry["galactic_x2"], component):
            assert np.isclose(rho, 2e-25, rtol=1e-12, atol=0), (component, lv, material, rho)
            galactic.setdefault(component, set()).add(material)
    assert galactic[FIRST] == galactic[SECOND] and len(galactic[FIRST]) == 1, galactic
    print(f"PASS #261: G4_Galactic x2 -> {galactic[FIRST].pop()} for both components", flush=True)
    print("PASS: tracker material variations", flush=True)


if __name__ == "__main__":
    main()

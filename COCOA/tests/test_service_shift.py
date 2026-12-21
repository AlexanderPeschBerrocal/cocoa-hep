"""Full-executable regressions for barrel_service_dr_mm (issues #41, #167, #220).

Run in the COCOA runtime: python COCOA/tests/test_service_shift.py EXECUTABLE
Requires numpy. Retains artifacts in a temporary directory.

With config_minbias.json (detailed tracker, paper-1 backing), reduced
calorimeter segmentation:
- {"6": 20} moves the carbon support and the eight cooling pipes of barrel
  layer 6 by exactly 20 mm and leaves the front-end boards (polyethylene and
  copper) unchanged. The carbon displacement is computed from its volume
  (a 0.5 mm thick, 2300 mm long cylinder: dV = 2 pi L t dr); before #220 the
  test only required the volume to grow;
- shifts of -0.1 mm and -0.2 mm (the limit) are accepted and move the carbon
  support and the pipes inwards by that amount; -0.20001 mm and -10 mm are
  rejected when the variation is read, with exit status 1 and a message naming
  barrel_service_dr_mm (it used to abort in Geant4 with GeomSolids0002);
- with barrel_carbon_supports switched off the limit is -1.5 mm (the cooling
  pipes start 1.5 mm behind the backing): -1 mm and -1.5 mm are accepted, pass
  the overlap check and move the pipes, -1.50001 mm is rejected. Before #220
  the -0.2 mm limit of the switched-off carbon support applied;
- a nonzero shift with barrel_carbon_supports and cooling_pipes switched off is
  rejected because it moves nothing; before #220 it ran, gave the nominal
  geometry and was still recorded as a variation;
- {"5": 3, "6": 20} shifts both layers, each by its own amount;
- a layer key other than the literal "0" to "8" is rejected with exit status 1:
  aliases of layer 1 ({"1": 0, "01": 5} in both orders, "+1", " 1", "1.0"),
  "-0" and "9". Before #167 "01", "+1" and " 1" were read as layer 1, and with
  {"1": 0, "01": 5} one of the two shifts was silently dropped.
"""

import copy
import json
import math
from pathlib import Path
import re
import resource
import subprocess
import sys
import tempfile

import numpy as np


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-service-shift-"))
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))

    base = json.loads(re.sub(r"^\s*//.*$", "", (cocoa / "config/config_minbias.json").read_text(), flags=re.M))
    for system in ("ECAL", "HCAL"):
        base["Geometry_definition"]["Detector_granularity"]["Number_of_pixels_" + system] = [8, 8, 8]
    base["Save_geometry_json"] = True
    photon = (f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {cocoa / 'tests/fixtures/photon.hmc'}\n"
              "/run/beamOn 1\n")

    def run(name, variation=None, expected=None):
        folder = output / name
        folder.mkdir()
        for asset in ("tracking_configuration", "pflow_configuration", "macro"):
            (folder / asset).symlink_to(cocoa / asset, target_is_directory=True)
        config = copy.deepcopy(base)
        config["Output_file_path"] = str(folder / "unused.root")
        (folder / "config.json").write_text(json.dumps(config))
        (folder / "input.mac").write_text(photon)
        command = [str(executable), "-c", str(folder / "config.json"), "-m", str(folder / "input.mac"),
                   "-s", "2", "-o", str(folder / "events.root")]
        if variation:
            (folder / "variation.json").write_text(json.dumps(variation))
            command += ["-g", str(folder / "variation.json")]
        with (folder / "run.log").open("w") as log:
            result = subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT, timeout=600)
        text = (folder / "run.log").read_text(errors="replace")
        if expected:
            assert result.returncode == 1, f"{name}: exit {result.returncode}; see {folder}"
            # Invalid variation files are reported as "ERROR: Tracker geometry variation (...)".
            assert "barrel_service_dr_mm" in text and expected in text, (name, expected)
            assert "GeomSolids0002" not in text, name
            print(f"PASS {name}: rejected", flush=True)
            return None
        assert result.returncode == 0, f"{name}: exit {result.returncode}; see {folder}"
        return json.loads((folder / "events.geometry.json").read_text())["volumes"]

    def layer6(volumes, layer=6):
        """Board/copper volumes, carbon-support volume and cooling-pipe placement radii of a barrel layer."""
        out = {"pipe_r": []}
        for v in volumes:
            name = v["logical_name"]
            if name == f"Inner_Detailed_ElectronicsBoard_LV_{layer}":
                out["board"] = v["cubic_volume_mm3"]
            elif name == f"Inner_Detailed_ElectronicsCopper_LV_{layer}":
                out["copper"] = v["cubic_volume_mm3"]
            elif name == f"Inner_Detailed_Carbon_LV_{layer}":
                out["carbon"] = v["cubic_volume_mm3"]
            elif name == f"Inner_Detailed_CoolingPipe_LV_{layer}":
                x, y, _ = v["global_translation_mm"]
                out["pipe_r"].append(math.hypot(x, y))
        return out

    def carbon_dr(before, after):
        """Radial displacement of the layer-6 carbon support (0.5 mm thick, 2300 mm long) from its volume."""
        return (after["carbon"] - before["carbon"]) / (2 * math.pi * 2300.0 * 0.5)

    def pipes_moved(before, after, dr):
        assert len(before["pipe_r"]) == len(after["pipe_r"]) == 8, (before["pipe_r"], after["pipe_r"])
        return np.allclose(sorted(after["pipe_r"]), np.array(sorted(before["pipe_r"])) + dr, rtol=0, atol=1e-6)

    nominal_volumes = run("nominal")
    nominal = layer6(nominal_volumes)
    shifted = layer6(run("shift_plus20", {"name": "shift", "barrel_service_dr_mm": {"6": 20.0}}))
    assert pipes_moved(nominal, shifted, 20.0), (nominal["pipe_r"], shifted["pipe_r"])
    assert math.isclose(carbon_dr(nominal, shifted), 20.0, rel_tol=0, abs_tol=1e-6), carbon_dr(nominal, shifted)
    for part in ("board", "copper"):
        assert math.isclose(shifted[part], nominal[part], rel_tol=1e-9), (part, nominal[part], shifted[part])
    print(f"PASS shift +20 mm: cooling pipes and carbon support moved by 20.000 mm, boards unchanged "
          f"({nominal['board']:.0f} mm3)", flush=True)

    for dr in (-0.1, -0.2):
        inward = layer6(run(f"shift_{dr}", {"name": "inward", "barrel_service_dr_mm": {"6": dr}}))
        assert pipes_moved(nominal, inward, dr), (dr, nominal["pipe_r"], inward["pipe_r"])
        assert math.isclose(carbon_dr(nominal, inward), dr, rel_tol=0, abs_tol=1e-6), (dr, carbon_dr(nominal, inward))
        print(f"PASS shift {dr} mm: accepted, carbon support and pipes moved by {dr} mm", flush=True)
    for dr in (-0.20001, -10.0):
        run(f"shift_{dr}", {"name": "inward", "barrel_service_dr_mm": {"6": dr}}, expected="must be >= -0.2 mm")

    # Issue #220: the limit follows the components that are built.
    no_carbon = {"barrel_carbon_supports": False}
    pipes_only = layer6(run("pipes_only", {"name": "pipes_only", "components": no_carbon}))
    assert "carbon" not in pipes_only, pipes_only
    for dr in (-1.0, -1.5):
        moved = layer6(run(f"pipes_only_{dr}", {"name": "pipes_only", "components": no_carbon,
                                               "barrel_service_dr_mm": {"6": dr}}))
        assert pipes_moved(pipes_only, moved, dr), (dr, pipes_only["pipe_r"], moved["pipe_r"])
        print(f"PASS pipes only, shift {dr} mm: accepted, pipes moved by {dr} mm, no overlap", flush=True)
    run("pipes_only_-1.50001", {"name": "pipes_only", "components": no_carbon,
                                "barrel_service_dr_mm": {"6": -1.50001}}, expected="must be >= -1.5 mm")
    run("nothing_to_move", {"name": "offshift",
                            "components": {"barrel_carbon_supports": False, "cooling_pipes": False, "coolant": False},
                            "barrel_service_dr_mm": {"6": 20}}, expected="moves nothing")

    # Issue #167: two layers at once, each with its own shift.
    both = run("shift_5_and_6", {"name": "two", "barrel_service_dr_mm": {"5": 3.0, "6": 20.0}})
    for layer, dr in ((5, 3.0), (6, 20.0)):
        before, after = layer6(nominal_volumes, layer)["pipe_r"], layer6(both, layer)["pipe_r"]
        assert before and len(before) == len(after), (layer, before, after)
        assert np.allclose(sorted(after), np.array(sorted(before)) + dr, atol=1e-6), (layer, before, after)
    print("PASS layers 5 and 6 shifted by 3 mm and 20 mm in one variation", flush=True)

    # Issue #167: only the literal keys "0" to "8" name a layer.
    for name, shifts in (("alias_01_after", {"1": 0.0, "01": 5.0}), ("alias_01_before", {"01": 5.0, "1": 0.0}),
                         ("alias_plus", {"+1": 5.0}), ("alias_space", {" 1": 5.0}), ("alias_float", {"1.0": 5.0}),
                         ("minus_zero", {"-0": 5.0}), ("layer_9", {"9": 5.0})):
        run(name, {"name": name, "barrel_service_dr_mm": shifts}, expected='must be one of the keys "0" to "8"')
    print("PASS: barrel service shift", flush=True)


if __name__ == "__main__":
    main()

"""Full-executable regressions for barrel_service_dr_mm (issues #41, #167).

Run in the COCOA runtime: python COCOA/tests/test_service_shift.py EXECUTABLE
Requires numpy. Retains artifacts in a temporary directory.

With config_minbias.json (detailed tracker, paper-1 backing), reduced
calorimeter segmentation:
- {"6": 20} moves the carbon support and the eight cooling pipes of barrel
  layer 6 by exactly 20 mm and leaves the front-end boards (polyethylene and
  copper) unchanged;
- a shift of -0.1 mm is accepted, -10 mm is rejected when the variation is
  read, with exit status 1 and a message naming barrel_service_dr_mm (it used to
  abort in Geant4 with GeomSolids0002);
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

    nominal_volumes = run("nominal")
    nominal = layer6(nominal_volumes)
    shifted = layer6(run("shift_plus20", {"name": "shift", "barrel_service_dr_mm": {"6": 20.0}}))
    assert len(nominal["pipe_r"]) == len(shifted["pipe_r"]) == 8, (nominal["pipe_r"], shifted["pipe_r"])
    assert np.allclose(sorted(shifted["pipe_r"]), np.array(sorted(nominal["pipe_r"])) + 20.0, atol=1e-6)
    assert shifted["carbon"] > nominal["carbon"], "carbon support did not move outwards"
    for part in ("board", "copper"):
        assert math.isclose(shifted[part], nominal[part], rel_tol=1e-9), (part, nominal[part], shifted[part])
    print(f"PASS shift +20 mm: cooling pipes moved by 20.000 mm, carbon support moved, boards unchanged "
          f"({nominal['board']:.0f} mm3)", flush=True)

    run("shift_minus0p1", {"name": "small", "barrel_service_dr_mm": {"6": -0.1}})
    print("PASS shift -0.1 mm: accepted", flush=True)
    run("shift_minus10", {"name": "inward", "barrel_service_dr_mm": {"6": -10.0}}, expected="must be >= -0.2 mm")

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

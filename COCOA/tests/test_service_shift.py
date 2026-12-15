"""Full-executable regressions for barrel_service_dr_mm (issue #41).

Run in the COCOA runtime: python COCOA/tests/test_service_shift.py EXECUTABLE
Requires numpy. Retains artifacts in a temporary directory.

With config_minbias.json (detailed tracker, paper-1 backing), reduced
calorimeter segmentation:
- {"6": 20} moves the carbon support and the eight cooling pipes of barrel
  layer 6 by exactly 20 mm and leaves the front-end boards (polyethylene and
  copper) unchanged;
- a shift of -0.1 mm is accepted, -10 mm is rejected when the variation is
  read, with exit status 1 and a message naming barrel_service_dr_mm (it used to
  abort in Geant4 with GeomSolids0002).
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

    def run(name, variation=None, expected=0):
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
            assert "barrel_service_dr_mm" in text and "must be >= -0.2 mm" in text, name
            assert "GeomSolids0002" not in text, name
            print(f"PASS {name}: rejected", flush=True)
            return None
        assert result.returncode == 0, f"{name}: exit {result.returncode}; see {folder}"
        return json.loads((folder / "events.geometry.json").read_text())["volumes"]

    def layer6(volumes):
        """Board/copper volumes, carbon-support volume and cooling-pipe placement radii of barrel layer 6."""
        out = {"pipe_r": []}
        for v in volumes:
            name = v["logical_name"]
            if name == "Inner_Detailed_ElectronicsBoard_LV_6":
                out["board"] = v["cubic_volume_mm3"]
            elif name == "Inner_Detailed_ElectronicsCopper_LV_6":
                out["copper"] = v["cubic_volume_mm3"]
            elif name == "Inner_Detailed_Carbon_LV_6":
                out["carbon"] = v["cubic_volume_mm3"]
            elif name == "Inner_Detailed_CoolingPipe_LV_6":
                x, y, _ = v["global_translation_mm"]
                out["pipe_r"].append(math.hypot(x, y))
        return out

    nominal = layer6(run("nominal"))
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
    run("shift_minus10", {"name": "inward", "barrel_service_dr_mm": {"6": -10.0}}, expected=1)
    print("PASS: barrel service shift", flush=True)


if __name__ == "__main__":
    main()

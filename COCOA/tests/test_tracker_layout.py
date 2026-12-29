"""Full-executable regressions for Geometry_definition.Tracker_layout (docs/tracker_layouts.md).

Run in the COCOA runtime: python COCOA/tests/test_tracker_layout.py EXECUTABLE
Requires uproot and numpy. Retains artifacts in a temporary directory.

Checks (reduced calorimeter segmentation):
- config_minbias_lhc_like.json in geantino-scan mode builds without overlaps
  and records RunInfo.tracker_layout = "lhc_like", the tracker-module backing
  (3.5 mm) and both mixtures in the Materials tree;
- its tracker X/X0 per |eta| window is CMS-like: 0.33-0.42 at |eta| < 0.2
  (CMS Phase-1 0.38) and 1.3-2.3 at 1.4 < |eta| < 1.8 (CMS 1.6-1.9), against
  0.22-0.28 and below 0.6 for the toy layout with the same rays;
- the toy layout records "toy";
- B4 (x1.10 except the beam pipe and the sensors) scales the lhc_like X/X0 by
  1.09-1.10;
- config_minbias_lhc_like.json is config_minbias.json plus the layout;
- invalid settings stop the run with status 1: an unknown layout, lhc_like
  without the detailed tracker material, lhc_like with Layer_backing_material,
  and a variation that configures an lhc_like component with the toy layout.
"""

import copy
import json
from pathlib import Path
import re
import resource
import subprocess
import sys
import tempfile

import awkward as ak
import numpy as np
import uproot


def load_config(path):
    return json.loads(re.sub(r"^\s*//.*$", "", path.read_text(), flags=re.M))


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-tracker-layout-"))
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))

    scan = load_config(cocoa / "config/config_geantino_scan_minbias_geometry.json")
    scan["Save_geometry_json"] = False
    scan["Save_geometry_gdml"] = False
    for system in ("ECAL", "HCAL"):
        scan["Geometry_definition"]["Detector_granularity"]["Number_of_pixels_" + system] = [8, 8, 8]
    toy = copy.deepcopy(scan)
    lhc = copy.deepcopy(scan)
    for key in ("Layer_backing_material", "Layer_backing_thickness_mm"):
        lhc["Geometry_definition"].pop(key, None)
    lhc["Geometry_definition"]["Tracker_layout"] = "lhc_like"
    # The shipped lhc_like configuration is the paper configuration plus the layout.
    shipped = load_config(cocoa / "config/config_minbias_lhc_like.json")
    assert shipped["Geometry_definition"]["Tracker_layout"] == "lhc_like"
    paper = load_config(cocoa / "config/config_minbias.json")
    for key in ("Layer_backing_material", "Layer_backing_thickness_mm"):
        del paper["Geometry_definition"][key]
    paper["Geometry_definition"]["Tracker_layout"] = "lhc_like"
    assert shipped == paper, "config_minbias_lhc_like.json differs from config_minbias.json in more than the layout"

    rays = "/generator/select particleGun\n/generator/geantino/eta {lo} {hi}\n/generator/geantino/phi 0 6.283185307179586\n/run/beamOn {n}\n"

    def run(name, config, macro_text, expected=0, message=None, extra=()):
        folder = output / name
        folder.mkdir()
        for asset in ("tracking_configuration", "pflow_configuration", "macro"):
            (folder / asset).symlink_to(cocoa / asset, target_is_directory=True)
        (folder / "config.json").write_text(json.dumps(config))
        (folder / "input.mac").write_text(macro_text)
        with (folder / "run.log").open("w") as log:
            result = subprocess.run([str(executable), "-c", "config.json", "-m", "input.mac", "-s", "7",
                                     "-o", "events.root", *extra], cwd=folder, stdout=log,
                                    stderr=subprocess.STDOUT, timeout=1800)
        text = (folder / "run.log").read_text(errors="replace")
        assert result.returncode == expected, f"{name}: exit {result.returncode}, expected {expected}; see {folder}"
        if message:
            assert message in text, f"{name}: message {message!r} missing; see {folder}"
        return folder

    def x0(folder):
        t = uproot.open(folder / "events.root")["Out_Tree"].arrays(
            ["geantino_init_eta", "geantino_radiation_length_layers"])
        return np.abs(ak.to_numpy(t["geantino_init_eta"])), ak.to_numpy(t["geantino_radiation_length_layers"][:, 0])

    # ---- lhc_like builds, RunInfo and materials --------------------------------
    central = rays.format(lo=-0.2, hi=0.2, n=300)
    transition = rays.format(lo=1.4, hi=1.8, n=300)
    folder = run("lhc_central", lhc, central)
    run_info = uproot.open(folder / "events.root")["RunInfo"].arrays(library="np")
    assert run_info["tracker_layout"][0] == "lhc_like", run_info["tracker_layout"][0]
    assert run_info["layer_backing_material"][0] == "COCOA_TrackerModule", run_info["layer_backing_material"][0]
    assert abs(run_info["layer_backing_thickness_mm"][0] - 3.5) < 1e-6, run_info["layer_backing_thickness_mm"][0]
    materials = set(uproot.open(folder / "events.root")["Materials"].arrays(library="np")["name"])
    assert {"COCOA_TrackerModule", "COCOA_TrackerServices"} <= materials, materials
    assert "Overlap is detected" not in (folder / "run.log").read_text(errors="replace")
    _, lhc_central = x0(folder)
    _, lhc_transition = x0(run("lhc_transition", lhc, transition))
    toy_folder = run("toy_central", toy, central)
    assert uproot.open(toy_folder / "events.root")["RunInfo"].arrays(library="np")["tracker_layout"][0] == "toy"
    _, toy_central = x0(toy_folder)
    _, toy_transition = x0(run("toy_transition", toy, transition))
    print(f"X/X0 |eta| < 0.2: lhc_like {lhc_central.mean():.3f}, toy {toy_central.mean():.3f}; "
          f"1.4-1.8: lhc_like {lhc_transition.mean():.3f}, toy {toy_transition.mean():.3f}", flush=True)
    assert 0.33 < lhc_central.mean() < 0.42, lhc_central.mean()
    assert 1.3 < lhc_transition.mean() < 2.3, lhc_transition.mean()
    assert 0.22 < toy_central.mean() < 0.28, toy_central.mean()
    assert toy_transition.mean() < 0.6, toy_transition.mean()
    print("PASS lhc_like: CMS-like X/X0, RunInfo and materials recorded; toy layout recorded", flush=True)

    # ---- B4 scales the lhc_like components too -----------------------------------
    b4 = run("lhc_B4", lhc, transition, extra=("-g", str(cocoa / "config/geometry_variations/B4_uniform_scale.json")))
    _, b4_transition = x0(b4)
    ratio = b4_transition.mean() / lhc_transition.mean()
    assert 1.09 < ratio < 1.10, ratio
    print(f"PASS B4 with lhc_like: X/X0 x{ratio:.4f} on the same rays", flush=True)

    # ---- invalid settings -----------------------------------------------------
    bad = copy.deepcopy(lhc)
    bad["Geometry_definition"]["Tracker_layout"] = "cms"
    run("bad_value", bad, central, 1, 'Tracker_layout must be "toy" or "lhc_like"')
    bad = copy.deepcopy(lhc)
    bad["Geometry_definition"]["Use_detailed_tracker_material"] = False
    run("bad_no_detailed", bad, central, 1, "needs Use_inner_detector and Use_detailed_tracker_material")
    bad = copy.deepcopy(lhc)
    bad["Geometry_definition"]["Layer_backing_material"] = "G4_C"
    run("bad_backing_material", bad, central, 1, "cannot be combined with Tracker_layout")
    variation = {"name": "toy_with_lhc_component", "density_scale": {"transition_services": 2.0}}
    bad = copy.deepcopy(toy)
    bad["Geometry_definition"]["Tracker_geometry_variation"] = variation
    run("bad_toy_component", bad, central, 1, "exists only with Tracker_layout")
    print("PASS invalid layout settings stop the run with status 1", flush=True)
    print("PASS: tracker layouts", flush=True)


if __name__ == "__main__":
    main()

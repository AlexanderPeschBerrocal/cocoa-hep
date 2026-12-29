"""Full-executable regressions for Geometry_definition.Tracker_layout (docs/tracker_layouts.md).

Run in the COCOA runtime: python COCOA/tests/test_tracker_layout.py EXECUTABLE
Requires uproot and numpy. Retains artifacts in a temporary directory.

Checks (reduced calorimeter segmentation):
- config_minbias_lhc_like.json in geantino-scan mode builds without overlaps
  and records RunInfo.tracker_layout = "lhc_like", the tracker-module backing
  (3.5 mm) and both mixtures in the Materials tree;
- its tracker X/X0 per |eta| window is CMS-like: 0.33-0.42 at |eta| < 0.2
  (CMS 2018 0.40) and 1.3-2.3 at 1.4 < |eta| < 1.8 (CMS 1.6-1.9), against
  0.22-0.28 and below 0.6 for the toy layout with the same rays;
- X/X0 is the same at positive and negative eta at the transition and at
  2 < |eta| < 3, where it is 0.9-1.5 (CMS 1.4);
- the exported GDML has every disk and service of docs/tracker_layouts.md at its
  position on both sides; B1-B3 build without overlaps and each service
  component can be switched off;
- the toy layout records "toy";
- B4 (x1.10 except the beam pipe and the sensors) scales the lhc_like X/X0 by
  1.09-1.10;
- config_minbias_lhc_like.json is config_minbias.json plus the layout;
- invalid settings stop the run with status 1: an unknown layout, lhc_like
  without the detailed tracker material, lhc_like with Layer_backing_material, a
  layout together with Tracker_gdml, a calorimeter that is too small for the services
  and a variation that configures an lhc_like component with the toy layout.
"""

from concurrent.futures import ThreadPoolExecutor
import copy
import json
from pathlib import Path
import re
import resource
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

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

    # ---- both sides, and the forward region --------------------------------------
    def side(name, lo, hi):
        return x0(run(name, lhc, rays.format(lo=lo, hi=hi, n=300)))[1].mean()
    with ThreadPoolExecutor(3) as pool:
        backward, forward_plus, forward_minus = pool.map(
            lambda a: side(*a), (("lhc_transition_minus", -1.8, -1.4), ("lhc_forward_plus", 2, 3), ("lhc_forward_minus", -3, -2)))
    print(f"X/X0 at -1.8..-1.4: {backward:.3f}; 2..3: {forward_plus:.3f}; -3..-2: {forward_minus:.3f}", flush=True)
    assert abs(backward / lhc_transition.mean() - 1) < 0.05, (backward, lhc_transition.mean())
    assert abs(forward_minus / forward_plus - 1) < 0.05 and 0.9 < forward_plus < 1.5, (forward_plus, forward_minus)
    print("PASS lhc_like: same X/X0 on both sides", flush=True)

    # ---- positions of the disks and services in the exported geometry ------------
    components = {"strip_module_extra": "StripModuleExtra", "barrel_cables": "BarrelCables", "pixel_flange_services": "PixelFlange",
                  "pixel_services": "PixelServices", "transition_services": "Transition",
                  "endcap_disk_services": "EndcapDiskServices", "endcap_services": "EndcapServices"}
    def exported(name, variation=None):
        """{(volume name without side, r_min, r_max, |z| of the centre, length): signs of z} of the tracker volumes."""
        config = copy.deepcopy(lhc)
        config["Save_geometry_gdml"], config["Geometry_gdml_path"] = True, "geometry.gdml"
        if variation:
            config["Geometry_definition"]["Tracker_geometry_variation"] = variation
        root = ET.parse(run(name, config, "/run/beamOn 0\n") / "geometry.gdml").getroot()
        bare = lambda text: re.sub(r"0x[0-9a-fA-F]+$", "", text)
        solids = {s.get("name"): s for s in root.find("solids")}
        volumes = {v.get("name"): v for v in root.find("structure").iter("volume")}
        found = {}
        for placement in root.find("structure").iter("physvol"):
            volume = volumes[placement.find("volumeref").get("ref")]
            solid = solids[volume.find("solidref").get("ref")]
            label = re.sub(r"(_-?1)?_LV$", "", bare(volume.get("name")))
            if solid.tag not in ("tube", "cone") or not label.startswith("Inner_"):
                continue
            position = placement.find("position")
            z = float(position.get("z", 0)) if position is not None else 0.0
            # Cones (barrel cables): the largest radius, which is at the barrel end.
            radii = [float(solid.get(k)) for k in (("rmin", "rmax") if solid.tag == "tube" else ("rmin1", "rmin2", "rmax1", "rmax2"))]
            key = label, *(round(v, 2) for v in (min(radii), max(radii), abs(z), float(solid.get("z"))))
            found.setdefault(key, []).append(int(np.sign(z)))
        return found
    variations = {name: json.loads((cocoa / f"config/geometry_variations/{name}.json").read_text())
                  for name in ("B1_local_excess", "B2_displaced_support", "B3_complex")}
    variations["no_services"] = {"name": "no_services", "components": {name: False for name in components}}
    with ThreadPoolExecutor(5) as pool:
        nominal, *_, without = pool.map(lambda a: exported(*a), [("lhc_gdml", None), *variations.items()])
    disks = sorted((z, rmin, rmax, length) for (label, rmin, rmax, z, length), signs in nominal.items()
                   if label == "Inner_Cone_Gap" and sorted(signs) == [-1, 1])
    assert disks == [(z, 39.0, 271.15, 0.15) for z in (350, 420, 530, 670)] + \
        [(z, 230.0, 1000.32, 0.32) for z in (1300, 1500, 1700, 1900, 2125, 2375, 2650)], disks
    # Name, r_min, r_max, first and last |z|.
    for label, rmin, rmax, first, last in (
            ("PixelFlange", 45, 265, 290, 302), ("PixelServicesInner", 138, 143, 950, 2690),
            ("PixelServicesOuter", 172, 180, 700, 2690), ("TransitionInnermost", 230, 350, 1165, 1185),
            ("TransitionInner", 350, 650, 1165, 1225), ("TransitionOuter", 650, 1005, 1165, 1235),
            *((f"EndcapDiskServicesInner_{i}", 230, 500, z + 10, z + 17) for i, z in enumerate((1300, 1500, 1700, 1900, 2125, 2375))),
            *((f"EndcapDiskServicesOuter_{i}", 500, 1000, z + 10, z + 20) for i, z in enumerate((1300, 1500, 1700, 1900, 2125, 2375))),
            ("EndcapServicesInner", 40, 500, 2720, 2760), ("EndcapServicesOuter", 500, 1050, 2720, 2750)):
        key = f"Inner_Detailed_{label}", rmin, rmax, (first + last) / 2, last - first
        assert sorted(nominal.get(key, [])) == [-1, 1], (key, [k for k in nominal if label in k[0]])
    for radius in (405, 562, 762, 1000):
        cables = [signs for (label, *shape), signs in nominal.items()
                  if "BarrelCables" in label and shape == [radius - 18, radius - 6, 575, 1150]]
        assert len(cables) == 1 and sorted(cables[0]) == [-1, 1], (radius, cables)
        assert [k for k in nominal if "StripModuleExtra" in k[0] and k[1:] == (radius - 5.5, radius - 1, 0, 2300)], radius
    assert not [k for k in without if any(f"Inner_Detailed_{c}" in k[0] for c in components.values())]
    print(f"PASS lhc_like: {len(disks)} disks and 20 service volumes per side, cables and strip modules at their positions; B1-B3 build; services can be switched off", flush=True)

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
    for layout in ("toy", "lhc_like"):
        bad = copy.deepcopy(lhc)
        bad["Geometry_definition"].update(Tracker_layout=layout, Tracker_gdml={"file": "none.gdml", "volumes": ["Tracker"]})
        run(f"bad_gdml_{layout}", bad, central, 1, "Tracker_layout configures COCOA's tracker, which Tracker_gdml replaces")
    bad = copy.deepcopy(lhc)
    bad["Geometry_definition"]["Inner_calorimeter_layer"] = 1425
    run("bad_small_calorimeter", bad, central, 1, 'or added by Tracker_layout "lhc_like", overlap other volumes')
    variation = {"name": "toy_with_lhc_component", "density_scale": {"transition_services": 2.0}}
    bad = copy.deepcopy(toy)
    bad["Geometry_definition"]["Tracker_geometry_variation"] = variation
    run("bad_toy_component", bad, central, 1, "exists only with Tracker_layout")
    print("PASS invalid layout settings stop the run with status 1", flush=True)
    print("PASS: tracker layouts", flush=True)


if __name__ == "__main__":
    main()

"""Full-executable regressions for the GDML tracker import (issue #121).

Run in the COCOA runtime: python COCOA/tests/test_gdml_tracker.py EXECUTABLE
Requires uproot, awkward, numpy and PyROOT (TGeo). Retains artifacts in a
temporary directory.

Checks, with a synthetic GDML file written by the test (reduced calorimeter
segmentation, config_default.json without COCOA's tracker keys):
- placement: a shell inside a mother rotated by 180 degrees about x, placed
  twice, and a slab inside a mother rotated by 90 degrees about z are imported
  at their positions in the file's world: the tracker X0 of every geantino
  agrees with a TGeo ray trace of the input file along the same direction,
  and both shell copies and the slab are hit;
- names: imported volumes and materials carry the prefix, the pointer suffix
  is gone, COCOA builds none of its tracker volumes, RunInfo records file,
  MD5, volumes and prefix and use_inner_detector = 0;
- the internal overlap check (Check_Geometry_overlap) finds two overlapping
  boxes inside an imported volume;
- failures with status 1 and a message: missing file, empty volume list,
  unknown, ambiguous or world volume, invalid prefix, a volume sticking out of
  the tracker volume, and the keys of COCOA's tracker (Use_inner_detector,
  Layer_backing_material, Tracker_geometry_variation, --geometry-variation).

If COCOA/geometry_examples/cmssw_CMSSW_16_1_4/cms_2018_tracker.gdml exists
(the 2018 scenario from CMSSW, docs/gdml_tracker.md),
config_geantino_scan_cms_tracker.json must also reproduce the X/X0 of the CMS
Phase-1 tracker at |eta| = 0.1, 1.0, 1.3, 1.6, 2.0 and 2.4 within 5 % and
agree with a TGeo ray trace of the exported GDML.
"""

import copy
import hashlib
import json
import math
from pathlib import Path
import re
import resource
import subprocess
import sys
import tempfile

import awkward as ak
import numpy as np
import uproot

PREFIX = "T_"
N_GEANTINOS = 2000

# Holder: a vacuum cylinder holding the lead shell (r 300-310 mm, half length
# 1000 mm) 100 mm below its centre. Placed at z = +200 mm rotated by 180
# degrees about x (shell centre at z = +300) and at z = -2000 mm (shell centre
# at z = -2100). Arm: a vacuum ring holding a lead slab at x = +600 mm; placed
# rotated by 90 degrees about z, so that the slab is found at y = -600 mm
# (Geant4 and TGeo read a GDML rotation as the inverse of the object rotation).
# The swapped composition order would put the first shell at z = +100.
SYNTHETIC_GDML = """<?xml version="1.0" encoding="UTF-8"?>
<gdml xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" xsi:noNamespaceSchemaLocation="gdml.xsd">
  <define/>
  <materials>
    <element name="Pb0x11" formula="Pb" Z="82"><atom value="207.2"/></element>
    <element name="H0x12" formula="H" Z="1"><atom value="1.008"/></element>
    <material name="Lead0x21" state="solid"><D value="11.35"/><fraction n="1" ref="Pb0x11"/></material>
    <material name="Vacuum0x22" state="gas"><D value="1e-20"/><fraction n="1" ref="H0x12"/></material>
  </materials>
  <solids>
    <box name="WorldBox0x31" x="10000" y="10000" z="10000" lunit="mm"/>
    <tube name="ShellTube0x32" rmin="300" rmax="310" z="2000" deltaphi="360" aunit="deg" lunit="mm"/>
    <tube name="HolderTube0x33" rmin="0" rmax="320" z="2200" deltaphi="360" aunit="deg" lunit="mm"/>
    <box name="SlabBox0x34" x="20" y="600" z="800" lunit="mm"/>
    <tube name="ArmTube0x35" rmin="500" rmax="700" z="1000" deltaphi="360" aunit="deg" lunit="mm"/>
    <box name="DupBox0x36" x="10" y="10" z="10" lunit="mm"/>
    <tube name="BigTube0x37" rmin="1400" rmax="1600" z="200" deltaphi="360" aunit="deg" lunit="mm"/>
    <tube name="CrowdTube0x38" rmin="800" rmax="900" z="200" deltaphi="360" aunit="deg" lunit="mm"/>
    <box name="CrowdBox0x39" x="40" y="40" z="40" lunit="mm"/>
  </solids>
  <structure>
    <volume name="Shell0x41"><materialref ref="Lead0x21"/><solidref ref="ShellTube0x32"/></volume>
    <volume name="Holder0x42"><materialref ref="Vacuum0x22"/><solidref ref="HolderTube0x33"/>
      <physvol name="Shell_PV0x51"><volumeref ref="Shell0x41"/><position name="p1" x="0" y="0" z="-100" unit="mm"/></physvol>
    </volume>
    <volume name="Slab0x43"><materialref ref="Lead0x21"/><solidref ref="SlabBox0x34"/></volume>
    <volume name="Arm0x44"><materialref ref="Vacuum0x22"/><solidref ref="ArmTube0x35"/>
      <physvol name="Slab_PV0x52"><volumeref ref="Slab0x43"/><position name="p2" x="600" y="0" z="0" unit="mm"/></physvol>
    </volume>
    <volume name="Dup0x45"><materialref ref="Lead0x21"/><solidref ref="DupBox0x36"/></volume>
    <volume name="Dup0x46"><materialref ref="Lead0x21"/><solidref ref="DupBox0x36"/></volume>
    <volume name="Big0x47"><materialref ref="Lead0x21"/><solidref ref="BigTube0x37"/></volume>
    <volume name="CrowdBox0x48"><materialref ref="Lead0x21"/><solidref ref="CrowdBox0x39"/></volume>
    <volume name="Crowd0x49"><materialref ref="Vacuum0x22"/><solidref ref="CrowdTube0x38"/>
      <physvol name="CrowdA0x53"><volumeref ref="CrowdBox0x48"/><position name="p3" x="850" y="0" z="0" unit="mm"/></physvol>
      <physvol name="CrowdB0x54"><volumeref ref="CrowdBox0x48"/><position name="p4" x="850" y="10" z="0" unit="mm"/></physvol>
    </volume>
    <volume name="World0x40"><materialref ref="Vacuum0x22"/><solidref ref="WorldBox0x31"/>
      <physvol name="HolderA0x55" copynumber="1"><volumeref ref="Holder0x42"/>
        <position name="p5" x="0" y="0" z="200" unit="mm"/><rotation name="r5" x="180" y="0" z="0" unit="deg"/></physvol>
      <physvol name="HolderB0x56" copynumber="2"><volumeref ref="Holder0x42"/>
        <position name="p6" x="0" y="0" z="-2000" unit="mm"/></physvol>
      <physvol name="Arm0x57"><volumeref ref="Arm0x44"/><rotation name="r7" x="0" y="0" z="90" unit="deg"/></physvol>
      <physvol name="DupA0x58"><volumeref ref="Dup0x45"/><position name="p8" x="3000" y="0" z="0" unit="mm"/></physvol>
      <physvol name="DupB0x59"><volumeref ref="Dup0x46"/><position name="p9" x="3100" y="0" z="0" unit="mm"/></physvol>
      <physvol name="Big0x5a"><volumeref ref="Big0x47"/><position name="p10" x="0" y="0" z="2500" unit="mm"/></physvol>
      <physvol name="Crowd0x5b"><volumeref ref="Crowd0x49"/><position name="p11" x="0" y="0" z="0" unit="mm"/></physvol>
    </volume>
  </structure>
  <setup name="Default" version="1.0"><world ref="World0x40"/></setup>
</gdml>
"""

# CMS Phase-1 tracker X/X0 (issue #121: phi-averaged ray traces of cms2018.gdml).
CMS_X0 = {0.1: 0.39, 1.0: 1.30, 1.3: 1.85, 1.6: 1.81, 2.0: 1.51, 2.4: 1.34}


def load_config(path):
    return json.loads(re.sub(r"^\s*//.*$", "", path.read_text(), flags=re.M))


def trace_x0(gdml, x0_by_material, directions, material_name=lambda name: name, r_max=1500., z_max=None,
             only_volumes=None):
    """X0 per direction (eta, phi) from the origin with TGeo, inside r < r_max and |z| < z_max (mm).

    With only_volumes, only steps in those logical volumes (names without 0x suffix) count.

    X0 per material from COCOA's Materials tree (TGeo's own X0 differs by ~0.3 %).
    The step that crosses the region boundary is cut at the boundary.
    """
    import ROOT
    ROOT.gErrorIgnoreLevel = ROOT.kWarning
    geo = ROOT.TGeoManager.Import(str(gdml))
    nav = geo.GetCurrentNavigator() or geo.AddNavigator()
    strip = lambda name: re.sub(r"0x[0-9a-f]+$", "", name)
    result = []
    for eta, phi in directions:
        theta = 2 * math.atan(math.exp(-eta))
        direction = (math.sin(theta) * math.cos(phi), math.sin(theta) * math.sin(phi), math.cos(theta))
        # Path length (mm) to the region boundary.
        limit = r_max / math.sin(theta)
        if z_max is not None:
            limit = min(limit, z_max / abs(math.cos(theta)))
        nav.InitTrack(0, 0, 0, *direction)
        travelled, total = 0., 0.
        for _ in range(100000):
            node = nav.GetCurrentNode()
            if node is None or travelled >= limit:
                break
            volume = strip(node.GetVolume().GetName())
            material = material_name(strip(node.GetVolume().GetMaterial().GetName()))
            nav.FindNextBoundaryAndStep()
            step = min(nav.GetStep() * 10, limit - travelled)
            travelled += step
            counted = volume in only_volumes if only_volumes else volume != "EXP_HALL_LV" and volume[1:4] != "CAL"
            if counted:
                total += step / x0_by_material[material]
            if nav.IsOutside():
                break
        result.append(total)
    return np.array(result)


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-gdml-tracker-"))
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))

    gdml = output / "synthetic.gdml"
    gdml.write_text(SYNTHETIC_GDML)
    base = load_config(cocoa / "config/config_default.json")
    geometry = base["Geometry_definition"]
    for key in ("Use_inner_detector", "Use_ID_support", "Use_detailed_tracker_material"):
        geometry.pop(key, None)
    for system in ("ECAL", "HCAL"):
        geometry["Detector_granularity"]["Number_of_pixels_" + system] = [8, 8, 8]
    geometry["Tracker_gdml"] = {"file": str(gdml), "volumes": ["Shell", "Slab"], "name_prefix": PREFIX}
    z_max = 1500 * math.sinh(geometry["Max_eta_of_barrel_region"])   # Inner_LV half length

    scan_macro = (f"/generator/select particleGun\n/generator/geantino/eta -3 3\n"
                  f"/generator/geantino/phi -3.14159 3.14159\n/run/beamOn {N_GEANTINOS}\n")

    def run(name, config, macro_text="/run/beamOn 0\n", extra=(), expected=0, message=None):
        folder = output / name
        folder.mkdir()
        for asset in ("tracking_configuration", "pflow_configuration", "macro"):
            (folder / asset).symlink_to(cocoa / asset, target_is_directory=True)
        (folder / "config.json").write_text(json.dumps(config))
        (folder / "input.mac").write_text(macro_text)
        command = [str(executable), "-c", str(folder / "config.json"), "-m", str(folder / "input.mac"),
                   "-s", "3", "-o", str(folder / "events.root"), *extra]
        with (folder / "run.log").open("w") as log:
            result = subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT, timeout=600)
        text = (folder / "run.log").read_text(errors="replace")
        if expected:
            assert result.returncode == 1, f"{name}: exit {result.returncode}, expected 1; see {folder}"
            assert message in text, f"{name}: message {message!r} missing; see {folder}"
            print(f"PASS {name}: rejected ({message})", flush=True)
        else:
            assert result.returncode == 0, f"{name}: exit {result.returncode}; see {folder}"
        return folder, text

    def variant(change):
        config = copy.deepcopy(base)
        change(config["Geometry_definition"])
        return config

    # --- Placement --------------------------------------------------------------
    config = copy.deepcopy(base)
    config["Save_geometry_gdml"] = True
    config["Type_of_running"] = "Detector_Geantino"
    config["Save_truth_particle_graph"] = False
    folder, _ = run("placement", config, scan_macro)
    with uproot.open(folder / "events.root") as f:
        events = f["Out_Tree"].arrays(["geantino_init_eta", "geantino_init_phi", "geantino_radiation_length_layers"],
                                      library="np")
        materials = f["Materials"].arrays(library="np")
        volumes = f["Volumes"].arrays(library="np")
        run_info = f["RunInfo"].arrays(library="np")
    x0 = dict(zip(materials["name"], materials["x0_mm"]))
    scanned = np.array([layers[0] for layers in events["geantino_radiation_length_layers"]])
    directions = list(zip(events["geantino_init_eta"], events["geantino_init_phi"]))
    traced = trace_x0(gdml, x0, directions, material_name=lambda name: PREFIX + name, z_max=z_max,
                      only_volumes={"Shell", "Slab"})
    difference = np.abs(scanned - traced) / np.maximum(traced, 1e-3)
    assert np.median(difference) < 1e-5 and np.mean(difference > 1e-4) <= 0.01, \
        (np.median(difference), np.mean(difference > 1e-4), difference.max())
    eta, phi = events["geantino_init_eta"], events["geantino_init_phi"]
    shell_z = 300 * np.sinh(eta)
    first = (scanned > 0.5) & (shell_z > -700) & (shell_z < 1300)
    second = (scanned > 0.5) & (shell_z > -3100) & (shell_z < -1100)
    # The slab (20 mm of lead, ~3.6 X0) adds to the shell's 10 mm / sin(theta).
    shell_x0 = 10 / np.sin(2 * np.arctan(np.exp(-eta))) / x0[PREFIX + "Lead"]
    with_slab = scanned > shell_x0 * first + 1.0
    central = np.abs(eta) < 0.5
    slab = with_slab & central & (np.abs(phi + np.pi / 2) < 0.4)
    assert first.sum() > 200 and second.sum() > 50 and slab.sum() > 20, (first.sum(), second.sum(), slab.sum())
    assert not np.any(with_slab & central & (np.abs(phi - np.pi / 2) < 0.4)), "slab found at y = +600 mm"
    print(f"PASS placement: X0 of {N_GEANTINOS} geantinos matches a TGeo trace of the input file "
          f"(median {np.median(difference):.1e}); hits: shell copy 1 {first.sum()}, copy 2 {second.sum()}, "
          f"slab {slab.sum()}", flush=True)

    # --- Names and metadata ------------------------------------------------------
    names = set(volumes["name"])
    assert {PREFIX + "Shell", PREFIX + "Slab", PREFIX + "Holder", PREFIX + "World"} <= names, names
    assert not any("0x" in name for name in names | set(materials["name"])), "pointer suffix left"
    assert not any(name.startswith("Inner_trkPix") or name.startswith("Iron_") or name == "MagField_LV"
                   for name in names), "COCOA tracker volumes built"
    assert {PREFIX + "Lead", PREFIX + "Vacuum"} <= set(materials["name"])
    assert run_info["tracker_gdml_file"][0] == str(gdml)
    assert run_info["tracker_gdml_md5"][0] == hashlib.md5(gdml.read_bytes()).hexdigest()
    assert run_info["tracker_gdml_volumes"][0] == "Shell,Slab"
    assert run_info["tracker_gdml_name_prefix"][0] == PREFIX
    assert run_info["use_inner_detector"][0] == 0 and run_info["use_id_support"][0] == 0
    assert run_info["layer_backing_material"][0] == ""
    print("PASS names: prefixed, no pointer suffix, no COCOA tracker volumes; RunInfo records the import", flush=True)

    # --- Internal overlap check --------------------------------------------------
    def crowd(geometry):
        geometry["Tracker_gdml"]["volumes"] = ["Crowd"]
        geometry["Check_Geometry_overlap"] = True
        geometry["Check_Geometry_overlap_only"] = True
    _, text = run("internal_overlap", variant(crowd))
    found = re.search(r"overlap check inside the imported volumes: (\d+) of (\d+) placements overlap", text)
    assert found and int(found.group(1)) >= 1 and found.group(2) == "2", found and found.group(0)
    print(f"PASS internal_overlap: {found.group(0)}", flush=True)

    # --- Rejected configurations ------------------------------------------------
    def set_spec(key, value):
        def change(geometry):
            geometry["Tracker_gdml"][key] = value
        return change

    def set_key(key, value):
        def change(geometry):
            geometry[key] = value
        return change

    run("missing_file", variant(set_spec("file", str(output / "missing.gdml"))), expected=1,
        message="Tracker_gdml.file: cannot read")
    run("empty_volumes", variant(set_spec("volumes", [])), expected=1, message="Tracker_gdml.volumes must be")
    run("unknown_volume", variant(set_spec("volumes", ["Nope"])), expected=1,
        message="defines no logical volume 'Nope'")
    run("ambiguous_volume", variant(set_spec("volumes", ["Dup"])), expected=1,
        message="logical volumes named 'Dup'")
    run("world_volume", variant(set_spec("volumes", ["World"])), expected=1, message="world volume")
    run("bad_prefix", variant(set_spec("name_prefix", "ECAL_")), expected=1, message="name_prefix must")
    run("sticks_out", variant(set_spec("volumes", ["Shell", "Big"])), expected=1,
        message="stick out of the tracker volume")
    run("use_inner_detector", variant(set_key("Use_inner_detector", True)), expected=1,
        message="Use_inner_detector is true, but Tracker_gdml")
    run("layer_backing", variant(set_key("Layer_backing_material", "G4_C")), expected=1,
        message="Layer_backing_material configures COCOA's tracker")
    run("variation_key", variant(set_key("Tracker_geometry_variation", str(cocoa / "config/geometry_variations/B1_local_excess.json"))),
        expected=1, message="cannot be combined with Tracker_gdml")
    run("variation_cli", copy.deepcopy(base), extra=("-g", str(cocoa / "config/geometry_variations/B0_nominal.json")),
        expected=1, message="cannot be combined with Tracker_gdml")

    # --- CMS Phase-1 tracker (only with the local file) ---------------------------
    cms = cocoa / "config/config_geantino_scan_cms_tracker.json"
    cms_config = load_config(cms)
    cms_gdml = (cms.parent / cms_config["Geometry_definition"]["Tracker_gdml"]["file"]).resolve()
    if not cms_gdml.exists():
        print(f"SKIP cms: {cms_gdml} not present (docs/gdml_tracker.md)", flush=True)
    else:
        cms_config["Geometry_definition"]["Tracker_gdml"]["file"] = str(cms_gdml)
        for system in ("ECAL", "HCAL"):
            cms_config["Geometry_definition"]["Detector_granularity"]["Number_of_pixels_" + system] = [8, 8, 8]
        cms_config["Save_geometry_json"] = False
        folder, _ = run("cms", cms_config, "/generator/select particleGun\n/generator/geantino/eta -2.6 2.6\n"
                                           "/generator/geantino/phi -3.14159 3.14159\n/run/beamOn 8000\n")
        with uproot.open(folder / "events.root") as f:
            events = f["Out_Tree"].arrays(["geantino_init_eta", "geantino_init_phi",
                                           "geantino_radiation_length_layers"], library="np")
            materials = f["Materials"].arrays(library="np")
        scanned = np.array([layers[0] for layers in events["geantino_radiation_length_layers"]])
        abs_eta = np.abs(events["geantino_init_eta"])
        for centre, reference in CMS_X0.items():
            window = np.abs(abs_eta - centre) < 0.05
            mean = scanned[window].mean()
            assert abs(mean / reference - 1) < 0.05, (centre, mean, reference)
            print(f"PASS cms: X/X0 at |eta| = {centre}: {mean:.3f} (CMS {reference})", flush=True)
        x0 = dict(zip(materials["name"], materials["x0_mm"]))
        directions = list(zip(events["geantino_init_eta"], events["geantino_init_phi"]))[:500]
        traced = trace_x0(folder / "events.geometry.gdml", x0, directions, z_max=1500 * math.sinh(1.5))
        difference = np.abs(scanned[:500] - traced) / np.maximum(traced, 1e-3)
        assert np.median(difference) < 1e-5 and np.mean(difference > 1e-4) <= 0.01, \
            (np.median(difference), np.mean(difference > 1e-4), difference.max())
        print(f"PASS cms: X0 matches a TGeo trace of the exported GDML (median {np.median(difference):.1e})",
              flush=True)
    print("PASS: GDML tracker import", flush=True)


if __name__ == "__main__":
    main()

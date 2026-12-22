"""Full-executable regression: the geometry fingerprint sees sub-micron changes (issue #171).

Run in the COCOA runtime: python COCOA/tests/test_geometry_fingerprint.py EXECUTABLE
Requires uproot. Retains artifacts in a temporary directory.

A tracker imported with Tracker_gdml holds the two solids of the issue: a box
with a box-shaped cut (G4SubtractionSolid, cut displaced by x) and a
tetrahedral G4TessellatedSolid (apex at (ax, 50, 150) mm). The geometry is
built (one photon event) for:
  base           x = 100,      ax = 100
  base_again     the same geometry again
  cut_0p1um      x = 100.0001
  cut_1um        x = 100.001
  apex_0p1um     ax = 100.0001
Then:
- RunInfo.geometry_fingerprint (version 2) is the same for base and
  base_again and differs for each of the three changes;
- RunInfo.geometry_fingerprint_version is 2;
- RunInfo.geometry_fingerprint_v1 reproduces the old algorithm: the 0.1 um
  changes keep the base value (the defect of #171), the 1 um cut does not.
"""

import copy
import json
from pathlib import Path
import re
import resource
import subprocess
import sys
import tempfile

import uproot

# uproot's default file source can stall in LCG_109 (#259); read local files directly.
LOCAL = uproot.source.file.MultithreadedFileSource

GDML = """<?xml version="1.0" encoding="UTF-8"?>
<gdml xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" xsi:noNamespaceSchemaLocation="gdml.xsd">
  <define>
    <position name="v0" x="0" y="0" z="0" unit="mm"/>
    <position name="v1" x="200" y="0" z="0" unit="mm"/>
    <position name="v2" x="0" y="200" z="0" unit="mm"/>
    <position name="v3" x="{apex_x}" y="50" z="150" unit="mm"/>
  </define>
  <materials>
    <element name="Al" formula="Al" Z="13"><atom value="26.98"/></element>
    <element name="H" formula="H" Z="1"><atom value="1.008"/></element>
    <material name="Aluminium" state="solid"><D value="2.7"/><fraction n="1" ref="Al"/></material>
    <material name="Vacuum" state="gas"><D value="1e-20"/><fraction n="1" ref="H"/></material>
  </materials>
  <solids>
    <box name="WorldBox" x="10000" y="10000" z="10000" lunit="mm"/>
    <box name="Block" x="400" y="160" z="80" lunit="mm"/>
    <box name="Cut" x="40" y="20" z="120" lunit="mm"/>
    <subtraction name="HoleSolid">
      <first ref="Block"/><second ref="Cut"/>
      <position name="cut_position" x="{cut_x}" y="0" z="0" unit="mm"/>
    </subtraction>
    <tessellated name="MeshSolid" aunit="deg" lunit="mm">
      <triangular vertex1="v0" vertex2="v2" vertex3="v1"/>
      <triangular vertex1="v0" vertex2="v1" vertex3="v3"/>
      <triangular vertex1="v1" vertex2="v2" vertex3="v3"/>
      <triangular vertex1="v2" vertex2="v0" vertex3="v3"/>
    </tessellated>
  </solids>
  <structure>
    <volume name="Hole"><materialref ref="Aluminium"/><solidref ref="HoleSolid"/></volume>
    <volume name="Mesh"><materialref ref="Aluminium"/><solidref ref="MeshSolid"/></volume>
    <volume name="World"><materialref ref="Vacuum"/><solidref ref="WorldBox"/>
      <physvol name="Hole_PV"><volumeref ref="Hole"/><position name="p_hole" x="600" y="0" z="0" unit="mm"/></physvol>
      <physvol name="Mesh_PV"><volumeref ref="Mesh"/><position name="p_mesh" x="0" y="-700" z="0" unit="mm"/></physvol>
    </volume>
  </structure>
  <setup name="Default" version="1.0"><world ref="World"/></setup>
</gdml>
"""

CASES = {
    "base": ("100", "100"),
    "base_again": ("100", "100"),
    "cut_0p1um": ("100.0001", "100"),
    "cut_1um": ("100.001", "100"),
    "apex_0p1um": ("100", "100.0001"),
}


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-geometry-fingerprint-"))
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    base = json.loads(re.sub(r"^\s*//.*$", "", (cocoa / "config/config_default.json").read_text(), flags=re.M))
    geometry = base["Geometry_definition"]
    for key in ("Use_inner_detector", "Use_ID_support", "Use_detailed_tracker_material"):
        geometry.pop(key, None)
    for system in ("ECAL", "HCAL"):
        geometry["Detector_granularity"]["Number_of_pixels_" + system] = [8, 8, 8]

    info = {}
    for name, (cut_x, apex_x) in CASES.items():
        folder = output / name
        folder.mkdir()
        for asset in ("tracking_configuration", "pflow_configuration", "macro"):
            (folder / asset).symlink_to(cocoa / asset, target_is_directory=True)
        (folder / "tracker.gdml").write_text(GDML.format(cut_x=cut_x, apex_x=apex_x))
        config = copy.deepcopy(base)
        config["Geometry_definition"]["Tracker_gdml"] = {"file": str(folder / "tracker.gdml"),
                                                         "volumes": ["Hole", "Mesh"]}
        config["Output_file_path"] = str(folder / "unused.root")
        (folder / "config.json").write_text(json.dumps(config))
        (folder / "input.mac").write_text(f"/generator/select hepmcAscii\n/generator/hepmcAscii/open "
                                          f"{cocoa / 'tests/fixtures/photon.hmc'}\n/run/beamOn 1\n")
        command = [str(executable), "-c", str(folder / "config.json"), "-m", str(folder / "input.mac"),
                   "-s", "1", "-o", str(folder / "events.root")]
        with (folder / "run.log").open("w") as log:
            result = subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT, timeout=600)
        assert result.returncode == 0, f"{name}: exit {result.returncode}; see {folder}"
        with uproot.open(folder / "events.root", handler=LOCAL) as f:
            run_info = f["RunInfo"].arrays(library="np")
        info[name] = {k: run_info[k][0] for k in ("geometry_fingerprint", "geometry_fingerprint_version",
                                                   "geometry_fingerprint_v1", "tracker_gdml_volumes")}
        assert info[name]["tracker_gdml_volumes"] == "Hole,Mesh", info[name]

    fp = {name: str(v["geometry_fingerprint"]) for name, v in info.items()}
    v1 = {name: str(v["geometry_fingerprint_v1"]) for name, v in info.items()}
    assert all(int(v["geometry_fingerprint_version"]) == 2 for v in info.values()), info
    assert all(len(x) == 32 for x in list(fp.values()) + list(v1.values())), (fp, v1)
    assert fp["base"] == fp["base_again"], "fingerprint not stable for identical geometry"
    for change in ("cut_0p1um", "cut_1um", "apex_0p1um"):
        assert fp[change] != fp["base"], f"fingerprint misses {change}"
    assert len({fp[k] for k in ("base", "cut_0p1um", "cut_1um", "apex_0p1um")}) == 4, fp
    print("PASS geometry_fingerprint (version 2): stable for the same geometry, changes with a Boolean cut moved "
          "by 0.1 um or 1 um and a mesh vertex moved by 0.1 um", flush=True)
    assert v1["base"] == v1["base_again"] == v1["cut_0p1um"] == v1["apex_0p1um"] != v1["cut_1um"], v1
    print("PASS geometry_fingerprint_v1 reproduces the old algorithm (blind to the 0.1 um changes)", flush=True)
    print("PASS: geometry fingerprint", flush=True)


if __name__ == "__main__":
    main()

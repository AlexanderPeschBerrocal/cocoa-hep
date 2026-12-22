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
- reflections (issue #228): with the second holder mirrored in z, a listed
  holder is imported twice (ordinary and reflected copy, at their positions
  in the geometry JSON), the shell inside the mirrored holder sits at its
  mirrored position (X0 matches TGeo traces of the input and the exported
  GDML), the copies are named <name>_refl, and listing a _refl copy is
  rejected;
- names: imported volumes and materials carry the prefix, the pointer suffix
  is gone, COCOA builds none of its tracker volumes, RunInfo records file,
  MD5, volumes and prefix and use_inner_detector = 0;
- transport does not depend on imported names (issue #161): a volume named
  ECAL1_1_shell (prefix E) is not a calorimeter cell (12 photons give the
  same events as with prefix X), and a prefix with "ironGap" at offset 3 does
  not move the volume's X0 out of the tracker slot of the geantino scan;
- the geometry fingerprint does not depend on the memory addresses in the
  GDML names (also addresses inside a name, as in DD4hep-based CMS dumps): a
  copy of the file with other addresses gives the same fingerprint;
- references in the file see the file's own definitions (issue #341): the
  material of the shell, named like a NIST material (conflicting and identical
  G4_Fe), a COCOA material (Liquid_Argon) or a NIST material COCOA does not
  use (G4_W), has the properties given in the file, in the Materials tree and
  in the X0 a geantino sees; a file whose world, solids and element have
  names of COCOA's or NIST's objects gives the same X0 as the original; a
  reference to a NIST material the file does not define uses that material,
  shared with COCOA; a material defined twice is accepted with identical
  properties and rejected with others;
- the order of the entries does not matter: a reference to a material, element
  or isotope defined further down, and two entries that differ in properties
  but only in the 0x... suffix of their names, are rejected in every order, as
  are a mixture of a material that Geant4 would take for an element, and an
  undefined element that Geant4 would find by the formula of another; a name
  that COCOA might use to hide its own objects is an ordinary name;
- unresolved material, element, solid, volume and world references and a
  truncated file stop the run with status 1, naming the file and the reference
  (issue #233), also if COCOA has an object of that name;
- the internal overlap check (Check_Geometry_overlap) finds two overlapping
  boxes inside an imported volume, and RunInfo records the numbers of checked
  and overlapping placements (issue #341): 2 and 2 there, 0 overlapping for
  Holder, -1 without the check;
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
from concurrent.futures import ThreadPoolExecutor
import contextlib
import hashlib
import io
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

# uproot's default file source can stall in LCG_109 (#259); read local files directly.
LOCAL = uproot.source.file.MultithreadedFileSource

PREFIX = "T_"
N_GEANTINOS = 2000

# fixtures/synthetic_tracker.gdml. Holder: a vacuum cylinder holding the lead
# shell (r 300-310 mm, half length 1000 mm) 100 mm below its centre. Placed at z = +200 mm rotated by 180
# degrees about x (shell centre at z = +300) and at z = -2000 mm (shell centre
# at z = -2100). Arm: a vacuum ring holding a lead slab at x = +600 mm; placed
# rotated by 90 degrees about z, so that the slab is found at y = -600 mm
# (Geant4 and TGeo read a GDML rotation as the inverse of the object rotation).
# The swapped composition order would put the first shell at z = +100. The
# shell's solid has a DD4hep-style name with two addresses. Big sticks out of
# the tracker volume, Dup is ambiguous, Crowd holds two overlapping boxes.
SYNTHETIC_GDML = (Path(__file__).resolve().parent / "fixtures/synthetic_tracker.gdml").read_text()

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
    with uproot.open(folder / "events.root", handler=LOCAL) as f:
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

    # --- Reflected placements (issue #228) --------------------------------------
    # HolderB mirrored in z: the shell sits 100 mm above the holder centre,
    # i.e. at z = -1900 mm instead of -2100 mm (half length 1000 mm). The
    # reader makes reflected copies Holder_refl and Shell_refl of their own;
    # they used to be dropped silently next to the ordinary HolderA copy.
    reflected_gdml = output / "synthetic_reflected.gdml"
    mirrored = SYNTHETIC_GDML.replace(
        '<position name="p6" x="0" y="0" z="-2000" unit="mm"/>',
        '<position name="p6" x="0" y="0" z="-2000" unit="mm"/><scale name="mirror" x="1" y="1" z="-1"/>')
    assert mirrored != SYNTHETIC_GDML
    reflected_gdml.write_text(mirrored)

    def global_z(folder, logical_names):
        dump = json.loads(next(folder.glob("*.geometry.json")).read_text())
        return sorted((volume["global_translation_mm"][2], volume["logical_name"]) for volume in dump["volumes"]
                      if volume["logical_name"] in logical_names)

    # A listed volume placed directly with and without a reflection.
    config = variant(lambda g: g["Tracker_gdml"].update(file=str(reflected_gdml), volumes=["Holder"]))
    config["Save_geometry_json"] = True
    folder, text = run("reflected_listed", config)
    assert "Tracker_gdml: imported" in text and "2 placement(s) of 1 volume(s)" in text, \
        re.findall(r"Tracker_gdml: imported.*", text)
    placed = global_z(folder, {PREFIX + "Holder", PREFIX + "Holder_refl"})
    assert [(round(z, 6), name) for z, name in placed] == [(-2000, PREFIX + "Holder_refl"), (200, PREFIX + "Holder")], placed
    print(f"PASS reflected_listed: ordinary and reflected copies imported ({placed})", flush=True)

    # A listed volume below a reflected mother: transport, export and names.
    config = variant(lambda g: g["Tracker_gdml"].update(file=str(reflected_gdml)))
    config.update(Save_geometry_gdml=True, Save_geometry_json=True, Type_of_running="Detector_Geantino",
                  Save_truth_particle_graph=False)
    folder, _ = run("reflected_inside", config, scan_macro)
    with uproot.open(folder / "events.root", handler=LOCAL) as f:
        events = f["Out_Tree"].arrays(["geantino_init_eta", "geantino_init_phi", "geantino_radiation_length_layers"],
                                      library="np")
        names = set(f["Volumes"]["name"].array(library="np"))
    scanned = np.array([layers[0] for layers in events["geantino_radiation_length_layers"]])
    directions = list(zip(events["geantino_init_eta"], events["geantino_init_phi"]))
    for label, source, kwargs in (
            ("input", reflected_gdml, dict(material_name=lambda name: PREFIX + name, only_volumes={"Shell", "Slab"})),
            ("exported", folder / "events.geometry.gdml", {})):
        traced = trace_x0(source, x0, directions, z_max=z_max, **kwargs)
        difference = np.abs(scanned - traced) / np.maximum(traced, 1e-3)
        assert np.median(difference) < 1e-5 and np.mean(difference > 1e-4) <= 0.01, \
            (label, np.median(difference), np.mean(difference > 1e-4), difference.max())
    shell_z = 300 * np.sinh(events["geantino_init_eta"])
    # Only the reflected copy reaches -1100 < z < -900, only the ordinary one -3100 < z < -2900.
    assert np.sum((scanned > 0.5) & (shell_z > -1080) & (shell_z < -920)) > 10
    assert not np.any((scanned > 0.5) & (shell_z > -3080) & (shell_z < -2920))
    placed = global_z(folder, {PREFIX + "Shell", PREFIX + "Shell_refl"})
    assert [(round(z, 6), name) for z, name in placed] == [(-1900, PREFIX + "Shell_refl"), (300, PREFIX + "Shell")], placed
    assert {PREFIX + "Holder_refl", PREFIX + "Shell_refl"} <= names and not any("0x" in name for name in names), names
    print("PASS reflected_inside: X0 matches TGeo traces of the input and the exported GDML; the reflected shell "
          f"is at z = -1900 mm ({placed})", flush=True)

    run("reflected_copy_listed",
        variant(lambda g: g["Tracker_gdml"].update(file=str(reflected_gdml), volumes=["Holder_refl"])),
        expected=1, message="is a reflected copy made by the GDML reader")

    # --- Fingerprint independent of the addresses in the names -----------------
    other = output / "synthetic_other_addresses.gdml"
    # Every address (0x + hex digits up to the next 0x) in name/ref attributes
    # gets other digits of the same length.
    shift = lambda m: "0x" + "".join("0123456789abcdef"[(int(d, 16) + 1) % 16] for d in m.group(1))
    readdress = lambda value: re.sub(r"0x([0-9a-f]+?)(?=0x|[^0-9a-f]|$)", shift, value)
    other.write_text(re.sub(r'((?:name|ref)=")([^"]*)"', lambda m: m.group(1) + readdress(m.group(2)) + '"',
                            SYNTHETIC_GDML))
    assert other.read_text() != SYNTHETIC_GDML

    def fingerprint(name, path):
        config = copy.deepcopy(base)
        config["Geometry_definition"]["Tracker_gdml"]["file"] = str(path)
        folder, _ = run(name, config, "/generator/select particleGun\n/run/beamOn 1\n")
        with uproot.open(folder / "events.root", handler=LOCAL) as f:
            return f["RunInfo"]["geometry_fingerprint"].array(library="np")[0]
    assert fingerprint("fingerprint_a", gdml) == fingerprint("fingerprint_b", other)
    print("PASS fingerprint: independent of the addresses in the GDML names", flush=True)

    # --- Internal overlap check --------------------------------------------------
    def crowd(geometry):
        geometry["Tracker_gdml"]["volumes"] = ["Crowd"]
        geometry["Check_Geometry_overlap"] = True
        geometry["Check_Geometry_overlap_only"] = True
    _, text = run("internal_overlap", variant(crowd))
    found = re.search(r"overlap check inside the imported volumes: (\d+) of (\d+) placements overlap", text)
    assert found and int(found.group(1)) >= 1 and found.group(2) == "2", found and found.group(0)
    print(f"PASS internal_overlap: {found.group(0)}", flush=True)

    # RunInfo has the result of the check (issue #341).
    def overlap_counts(case):
        name, volumes, check = case
        def change(geometry):
            geometry["Tracker_gdml"]["volumes"] = volumes
            geometry["Check_Geometry_overlap"] = check
        folder, _ = run(name, variant(change), "/generator/select particleGun\n/run/beamOn 1\n")
        with uproot.open(folder / "events.root", handler=LOCAL) as f:
            info = f["RunInfo"].arrays(library="np")
        return name, int(info["tracker_gdml_placements_checked"][0]), int(info["tracker_gdml_placements_overlapping"][0])

    with ThreadPoolExecutor(3) as pool:
        counts = {name: found for name, *found in pool.map(overlap_counts, (
            ("overlaps_found", ["Crowd"], True), ("overlaps_none", ["Holder"], True),
            ("overlaps_unchecked", ["Crowd"], False)))}
    # The validator checks and reports them.
    sys.path.insert(0, str(cocoa / "util"))
    import validate_output
    reports = {name: subprocess.run([sys.executable, str(cocoa / "util/validate_output.py"), str(output / name / "events.root")],
                                    capture_output=True, text=True).stdout for name in counts}
    assert all(" checks passed, 0 failed" in report for report in reports.values()), reports
    noted = [name for name, report in reports.items() if "note: 2 of 2 placements inside the imported tracker overlap" in report]
    assert noted == ["overlaps_found"], noted
    good = {"tracker_gdml_placements_checked": np.array([2, -1]), "tracker_gdml_placements_overlapping": np.array([1, -1]),
            "tracker_gdml_file": np.array(["a.gdml", ""], dtype=object)}
    on, off = ({"Geometry_definition": {"Check_Geometry_overlap": check}} for check in (True, False))
    problems = lambda info, *configs: validate_output.overlap_problems(info, list(configs))
    for configs in ((on, off), (on, on), (None, None), ({"Geometry_definition": {"Check_Geometry_overlap_only": True}}, off)):
        assert problems(good, *configs) == [], configs   # row 1 has no imported tracker: never checked
    imported = {**good, "tracker_gdml_file": np.array(["a.gdml", "b.gdml"], dtype=object)}
    assert problems(imported, on, off) == []
    for configs, rows in (((off, off), [0]), ((on, on), [1]), ((off, on), [0, 1]), ((None, on), [1])):
        found = problems(imported, *configs)
        assert len(found) == len(rows) and all(f"in row {row}, but its" in text for row, text in zip(rows, found)), (configs, found)
    # The same through the validator, on the files of this test with changed counts.
    for name, value in (("overlaps_found", -1), ("overlaps_unchecked", 2)):
        data = validate_output.load(output / name / "events.root")
        for field in validate_output.OVERLAP_FIELDS:
            data.run_info[field] = np.full_like(data.run_info[field], value)
        with contextlib.redirect_stdout(io.StringIO()):
            failures = validate_output.run_checks(data).failures
        assert len(failures) == 1 and "but its Check_Geometry_overlap is" in failures[0], (name, failures)
    for field, value in (("overlapping", [3, -1]), ("overlapping", [-1, -1]), ("checked", [-1, -1]), ("overlapping", [1, 0]),
                         ("checked", [2, 4]), ("overlapping", [1., -1.]), ("overlapping", None), ("checked", None)):
        bad = {k: v for k, v in good.items() if k != f"tracker_gdml_placements_{field}"}
        if value is not None:
            bad[f"tracker_gdml_placements_{field}"] = np.array(value)
        assert problems(bad, None, None), (field, value)
    without_import = {**good, "tracker_gdml_file": np.array(["", ""], dtype=object)}
    assert problems(without_import, on, on), "checked placements without an import"
    assert counts == {"overlaps_found": [2, 2], "overlaps_none": [1, 0], "overlaps_unchecked": [-1, -1]}, counts
    print(f"PASS internal_overlap: RunInfo has [checked, overlapping] = {counts}", flush=True)

    # --- References see the file's own definitions (issue #341) ----------------
    def edited(name, *changes):
        text = SYNTHETIC_GDML
        for old, new in changes:
            assert old in text, (name, old)
            text = text.replace(old, new)
        path = output / f"{name}.gdml"
        path.write_text(text)
        return path

    def shell(case):
        """Material of the shell and X0 of one geantino through it."""
        name, path = case
        config = variant(lambda g: g.update(Tracker_gdml={"file": str(path), "volumes": ["Shell"], "name_prefix": PREFIX}))
        config.update(Type_of_running="Detector_Geantino", Save_truth_particle_graph=False)
        folder, _ = run(name, config, "/generator/select particleGun\n/generator/geantino/eta 0.1 0.1\n"
                                      "/generator/geantino/phi 0 0\n/run/beamOn 1\n")
        with uproot.open(folder / "events.root", handler=LOCAL) as f:
            layers = ak.to_list(f["Out_Tree"]["geantino_radiation_length_layers"].array()[0])
            materials, volumes = (f[tree].arrays(library="np") for tree in ("Materials", "Volumes"))
        index = int(volumes["material_idx"][list(volumes["name"]).index(PREFIX + "Shell")])
        return name, {"x0": layers[0], "all_names": list(materials["name"]), "index": index,
                      "volumes_with_it": set(volumes["name"][volumes["material_idx"] == index]),
                      **{key: materials[key][index] for key in ("name", "density_g_cm3", "x0_mm", "z_eff")}}

    lead = '<material name="Lead0x21" state="solid"><D value="11.35"/><fraction n="1" ref="Pb0x11"/></material>'
    iron = '<material name="{}" Z="26" state="solid"><D value="{}"/><atom value="55.845"/></material>'
    use = ('<volume name="Shell0x41"><materialref ref="Lead0x21"/>', '<volume name="Shell0x41"><materialref ref="{}"/>')
    def with_iron(name, material, density):
        return name, edited(name, (lead, lead + iron.format(material, density)), (use[0], use[1].format(material)))
    def referring(name, material):
        return name, edited(name, (use[0], use[1].format(material)))
    collisions = edited("collisions", ("Lead0x21", "Galactic"), ("Vacuum0x22", "G4_Si"), ("Pb0x11", "Fe"), ("H0x12", "Si"),
                        ("World0x40", "EXP_HALL_LV"), ("HolderTube0x33", "Inner_det"),
                        ("ShellTube_shape_0x7f8a03a97a800x32", "EXP_HALL"), ("Holder0x42", "Inner_LV"))
    cases = [("shell_reference", gdml), ("collisions", collisions),
             ("lead_repeated", edited("lead_repeated", (lead, lead + lead.replace("Lead0x21", "Lead0x99")))),
             with_iron("iron_unique_name", "FixtureIron", 1.0), with_iron("iron_nist_conflict", "G4_Fe", 1.0),
             with_iron("iron_nist_identical", "G4_Fe", 7.874), with_iron("iron_nist_unused", "G4_W", 1.0),
             with_iron("iron_cocoa_name", "Liquid_Argon", 1.0),
             referring("external_shared", "G4_Fe"), referring("external_new", "G4_W")]
    # A mixture as shell material: entries before it, its component, entries after it.
    mixture = '<material name="Mix0x23" state="solid"><D value="8"/><fraction n="1" ref="{}"/></material>'
    def mixed(name, before, component, after=""):
        return name, edited(name, (lead, lead + before + mixture.format(component) + after),
                            (use[0], use[1].format("Mix0x23")))
    oxygen = '<material name="{}" Z="8" state="solid"><D value="8"/><atom value="16"/></material>'
    element = '<element name="{}" formula="{}" Z="{}"><atom value="{}"/></element>'
    sensor_lead, sensor_iron = element.format("Sensor0x11", "Pb", 82, 207.2), element.format("Sensor0x99", "Fe", 26, 55.845)
    nuclide = '<isotope name="{}" Z="{}" N="{}"><atom value="{}"/></isotope>'
    isotope_lead, isotope_iron = nuclide.format("Iso0x11", 82, 208, 207.98), nuclide.format("Iso0x99", 26, 56, 55.93)
    of_isotope = '<element name="Ref0x12" formula="Ref"><fraction n="1" ref="Iso0x99"/></element>'
    tungsten = '<material name="Other0x24" state="solid"><D value="8"/><fraction n="1" ref="G4_W"/></material>'
    accepted = [(mixed("local_before_use", oxygen.format("G4_Fe"), "G4_Fe"), 8),
                (mixed("elements_apart", sensor_iron.replace("Sensor", "Iron") + sensor_lead, "Iron0x99"), 26),
                (mixed("element_repeated", sensor_iron + sensor_iron.replace("0x99", "0x11"), "Sensor0x11"), 26),
                (mixed("isotope_alone", isotope_iron + of_isotope, "Ref0x12"), 26),
                # G4_W builds a NIST element W, which must not hide the file's.
                (mixed("nist_element_before", tungsten + element.format("W0x99", "Fe", 26, 55.845), "W0x99"), 26),
                # A material of one element is as good as the element of its name.
                (mixed("material_like_element", iron.format("Fe", 7.874), "Fe"), 26),
                (("reserved_name", edited("reserved_name", ("Lead0x21", "(COCOA) Liquid_Argon"))), 82)]
    cases += [case for case, _ in accepted]
    with ThreadPoolExecutor(5) as pool:
        shells = dict(pool.map(shell, cases))
    path_length = 10 * math.cosh(0.1)
    for name, found in shells.items():
        assert abs(found["x0"] / (path_length / found["x0_mm"]) - 1) < 1e-3, (name, found)
        prefixed = found["name"].startswith(PREFIX)
        assert prefixed != name.startswith("external"), (name, found["name"])
        assert found["all_names"].count(found["name"]) == 1 + (name == "lead_repeated"), (name, found["name"], found["all_names"])
    for name, material, density in (("iron_unique_name", "FixtureIron", 1.0), ("iron_nist_conflict", "G4_Fe", 1.0),
                                    ("iron_nist_identical", "G4_Fe", 7.874), ("iron_nist_unused", "G4_W", 1.0),
                                    ("iron_cocoa_name", "Liquid_Argon", 1.0)):
        found = shells[name]
        assert found["name"] == PREFIX + material and abs(found["density_g_cm3"] / density - 1) < 1e-5 \
            and abs(found["z_eff"] - 26) < 1e-3, (name, found)
        assert abs(found["x0"] / (shells["iron_unique_name"]["x0"] * density) - 1) < 1e-4, (name, found)
    assert shells["collisions"]["name"] == PREFIX + "Galactic"
    assert abs(shells["collisions"]["x0"] / shells["shell_reference"]["x0"] - 1) < 1e-6 \
        and abs(shells["collisions"]["z_eff"] - 82) < 1e-3, (shells["collisions"], shells["shell_reference"])
    for (name, _), z in accepted:
        assert abs(shells[name]["z_eff"] - z) < 1e-3, (name, z, shells[name])
    assert shells["reserved_name"]["x0"] == shells["shell_reference"]["x0"]
    assert shells["lead_repeated"]["x0"] == shells["shell_reference"]["x0"]
    # The iron of COCOA's calorimeter gap and of the shell are one material.
    assert shells["external_shared"]["name"] == "G4_Fe" and "LV_ironGap_barrel_forward" in shells["external_shared"]["volumes_with_it"], \
        shells["external_shared"]
    assert shells["external_new"]["name"] == "G4_W" and abs(shells["external_new"]["density_g_cm3"] - 19.3) < 1e-3
    print("PASS definitions: the file's materials, element, solids and volumes are used whatever COCOA or NIST objects "
          "have their names; X0 of the shell: " + ", ".join(f"{name} {found['x0']:.4f}" for name, found in shells.items()),
          flush=True)

    # --- Errors in the file (issue #233) ------------------------------------------
    # Galactic, EXP_HALL and EXP_HALL_LV exist in COCOA, but not in the file.
    shell_solid = '<solidref ref="ShellTube_shape_0x7f8a03a97a800x32"/>'
    broken = (("unresolved_material", "Referenced material 'NoSuchMaterial' was not found", (use[0], use[1].format("NoSuchMaterial"))),
              ("unresolved_material_cocoa", "Referenced material 'Galactic' was not found", (use[0], use[1].format("Galactic"))),
              ("unresolved_element", "Referenced material/element 'NoSuchElement' was not found",
               ('<fraction n="1" ref="Pb0x11"/>', '<fraction n="1" ref="NoSuchElement"/>')),
              ("unresolved_solid", "Referenced solid 'NoSuchSolid' was not found",
               (shell_solid, '<solidref ref="NoSuchSolid"/>')),
              ("unresolved_solid_cocoa", "Referenced solid 'EXP_HALL' was not found", (shell_solid, '<solidref ref="EXP_HALL"/>')),
              ("unresolved_volume", "Referenced volume 'NoSuchVolume' was not found",
               ('<volumeref ref="Shell0x41"/>', '<volumeref ref="NoSuchVolume"/>')),
              ("unresolved_volume_cocoa", "Referenced volume 'EXP_HALL_LV' was not found",
               ('<volumeref ref="Shell0x41"/>', '<volumeref ref="EXP_HALL_LV"/>')),
              ("unresolved_world", "Referenced volume 'NoSuchWorld' was not found",
               ('<world ref="World0x40"/>', '<world ref="NoSuchWorld"/>')),
              # Geant4 drops the address, so that two dumped materials of one name collide.
              ("repeated_material", "with different properties; Geant4 looks both up as 'Lead'", (lead, lead + iron.format("Lead0x99", 1.0))),
              ("truncated", "has no world volume", (SYNTHETIC_GDML[SYNTHETIC_GDML.index('<physvol name="Arm0x57">'):], "")))

    def broken_mixture(name, message, *entries):
        return name, message, mixed(name, *entries)[1]
    forward = "uses '{}' before defining it"
    conflict = "with different properties; Geant4 looks both up as '{}'"
    broken += (
        *(broken_mixture(f"forward_{material}", forward.format(material), "", material, oxygen.format(material))
          for material in ("G4_Fe", "G4_Si", "G4_W")),   # COCOA has built the first two, not the third
        broken_mixture("forward_element", forward.format("Fe"), "", "Fe", element.format("Fe", "O", 8, 16)),
        broken_mixture("forward_same_lookup", forward.format("Sensor0x99"), sensor_lead, "Sensor0x99", sensor_iron),
        broken_mixture("elements_lead_first", conflict.format("Sensor"), sensor_lead + sensor_iron, "Sensor0x99"),
        broken_mixture("elements_iron_first", conflict.format("Sensor"), sensor_iron + sensor_lead, "Sensor0x99"),
        broken_mixture("isotopes_lead_first", conflict.format("Iso"), isotope_lead + isotope_iron + of_isotope, "Ref0x12"),
        broken_mixture("isotopes_iron_first", conflict.format("Iso"), isotope_iron + isotope_lead + of_isotope, "Ref0x12"),
        broken_mixture("forward_isotope", forward.format("Iso0x99"), isotope_lead + of_isotope + isotope_iron, "Ref0x12"),
        broken_mixture("material_as_element", "but Geant4 takes the element 'Fe' instead", oxygen.format("Fe"), "Fe"),
        broken_mixture("undefined_by_formula", "uses the undefined element 'W'", element.format("Heavy0x99", "W", 74, 200), "W"),
        ("reserved_undefined", "Referenced material '(COCOA) Galactic' was not found", (use[0], use[1].format("(COCOA) Galactic"))))

    def rejected(case):
        name, message, change = case
        path = change if isinstance(change, Path) else edited(name, change)
        folder, text = run(name, variant(lambda g: g["Tracker_gdml"].update(file=str(path), volumes=["Shell"])),
                           expected=1, message=message)
        lines = [line for line in text.splitlines() if message in line and str(path) in line]
        assert lines, f"{name}: no line with the message and the file; see {folder}"
    with ThreadPoolExecutor(5) as pool:
        list(pool.map(rejected, broken))

    # --- Transport does not depend on names (issue #161) -----------------------
    # Imported names that look like COCOA's calorimeter cells (ECAL...) or iron
    # gap (...ironGap at offset 3) must not change anything: COCOA recognises
    # its own volumes by identity.
    def out_tree(folder):
        with uproot.open(folder / "events.root", handler=LOCAL) as f:
            return f["Out_Tree"].arrays(library="ak")

    def same_physics(a, b):
        """Every Out_Tree field identical, NaN equal to NaN, jagged structure included.
        run_key (#124) identifies the run's inputs, so it differs with the configuration."""
        if a.fields != b.fields:
            return False
        for field in a.fields:
            if field == "run_key":
                continue
            if ak.to_list(ak.num(a[field], axis=-1)) != ak.to_list(ak.num(b[field], axis=-1)) \
                    if a[field].ndim > 1 else len(a[field]) != len(b[field]):
                return False
            x, y = (np.asarray(ak.flatten(array, axis=None)) for array in (a[field], b[field]))
            if not np.array_equal(x, y, equal_nan=x.dtype.kind == "f"):
                return False
        return True

    renamed = output / "renamed.gdml"
    renamed.write_text(SYNTHETIC_GDML.replace("Shell0x41", "CAL1_1_shell0x41"))
    hepmc = output / "photons.hepmc"
    with hepmc.open("w") as f:   # one 10 GeV photon along +x per event, into the shell at r = 300 mm
        f.write("HepMC::Version 2.06.11\nHepMC::IO_GenEvent-START_EVENT_LISTING\n")
        for event in range(12):
            f.write(f"E {event} -1 -1.0 -1.0 -1.0 0 0 1 0 0 0 0\nU MEV MM\nV -1 0 0 0 0 0 0 1 0\n"
                    "P 10001 22 1.0000000000e+04 0 0 1.0000000000e+04 0 1 0 0 0 0\n")
        f.write("HepMC::IO_GenEvent-END_EVENT_LISTING\n")
    photon_macro = f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {hepmc}\n/run/beamOn 12\n"
    photons = {}
    for prefix in ("X", "E"):   # with E, the shell's name becomes ECAL1_1_shell
        def change(g, prefix=prefix):
            g.update(SamplingFraction_ECAL=1.0, SamplingFraction_HCAL=1.0, Calorimeter_cell_volumes=False,
                     Kill_particles_entering_calorimeter=True)
            g["Tracker_gdml"] = {"file": str(renamed), "volumes": ["CAL1_1_shell"], "name_prefix": prefix}
        folder, _ = run(f"names_photons_{prefix}", variant(change), photon_macro)
        photons[prefix] = out_tree(folder)
    assert same_physics(photons["X"], photons["E"]), "an ECAL-like imported name changed transport"
    assert ak.sum(photons["X"]["particle_end_in_tracker"][:, 0] == 0) > 0, "no photon reached the calorimeter"
    print("PASS names: an imported volume named ECAL1_1_shell is not a calorimeter cell (identical events)", flush=True)

    one_geantino = "/generator/select particleGun\n/generator/geantino/eta 0.1 0.1\n/generator/geantino/phi 0 0\n/run/beamOn 1\n"
    layers = {}
    for prefix in ("T_", "ABCironGap_"):   # the second puts ironGap at offset 3
        config = variant(lambda g, prefix=prefix: g.update(
            Tracker_gdml={"file": str(gdml), "volumes": ["Shell"], "name_prefix": prefix}))
        config["Type_of_running"] = "Detector_Geantino"
        config["Save_truth_particle_graph"] = False
        folder, _ = run(f"names_geantino_{prefix.rstrip('_')}", config, one_geantino)
        layers[prefix] = ak.to_list(out_tree(folder)["geantino_radiation_length_layers"][0])
    assert layers["T_"] == layers["ABCironGap_"], layers
    assert layers["T_"][0] > 1.5, layers["T_"]   # the shell (~1.8 X0) is tracker material
    print(f"PASS names: an imported 'ironGap' name keeps its material in the tracker slot ({layers['T_'][0]:.4f} X0)",
          flush=True)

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
        with uproot.open(folder / "events.root", handler=LOCAL) as f:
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

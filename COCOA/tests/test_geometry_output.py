"""Full-executable geometry, truth-output and reproducibility regressions.

Run in the COCOA runtime: python COCOA/tests/test_geometry_output.py EXECUTABLE
Requires uproot, awkward and numpy. Retains artifacts in a temporary directory.
"""

import copy
import functools
import json
import re
from pathlib import Path
import resource
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

import awkward as ak
import numpy as np
import uproot

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "util"))
from gdml_viewer import placement_matrix

SENSOR, BACKING = "Inner_Cone_Gap", "Inner_trkPix_LV_iron"
# Gap between an endcap disk and its backing (mm): 350 um from the disk centre
# to the centre of a 350 um backing. A thicker backing extends outwards only.
BACKING_GAP = {"pixel": 0.100, "strip": 0.015}
GAP_TOLERANCE = 0.001


def bare_name(name):
    """Name without the pointer that Geant4 appends in GDML."""
    return re.sub(r"0x[0-9a-fA-F]+$", "", name)


def declared_disk_positions(cocoa):
    """|z| of the endcap disks declared in DetectorGeometryDefinitions.hh, in mm."""
    header = (cocoa / "include/DetectorGeometryDefinitions.hh").read_text()
    return {kind: sorted(float(z) for z in re.findall(rf"pos_EndCap_trk{tag}\d+\s*=\s*([0-9.]+)\s*\*\s*mm", header))
            for kind, tag in (("pixel", "Pix"), ("strip", "Str"))}


def placed_volumes(root, names):
    """Every placement of the volumes with these names, as (bare name, volume,
    matrix to the world frame), through all levels of the hierarchy."""
    volumes = {v.get("name"): v for v in root.find("structure").iter("volume")}
    definitions = {d.get("name"): d for d in root.iterfind("define/*")}
    placed = []

    def visit(volume, matrix):
        for placement in volume.findall("physvol"):
            daughter = volumes[placement.find("volumeref").get("ref")]
            if not contains(daughter.get("name")):
                continue
            assert placement.find("scale") is None and placement.find("scaleref") is None, \
                f"scaled placement {placement.get('name')} is not supported"
            world = matrix @ np.array(placement_matrix(placement, definitions))
            if bare_name(daughter.get("name")) in names:
                placed.append((bare_name(daughter.get("name")), daughter, world))
            visit(daughter, world)

    @functools.lru_cache(maxsize=None)
    def contains(name):
        return bare_name(name) in names or any(contains(p.find("volumeref").get("ref"))
                                               for p in volumes[name].findall("physvol"))

    visit(volumes[root.find("setup/world").get("ref")], np.eye(4))
    return placed


def check_endcap_silicon(gdml, declared):
    """Endcap silicon disks (#40, #190, #305): every placed disk is G4_Si, 150 um
    (pixel) or 320 um (strip) thick, centred on and perpendicular to the beam
    axis, one disk at each declared position on each side. Each has exactly one
    backing of its own: on the axis, with the same radii, on the side away from
    the interaction point, at the expected gap. Raises AssertionError naming
    the disk."""
    root = ET.parse(gdml).getroot()
    solids = {s.get("name"): s for s in root.find("solids")}
    sensors, backings = [], []
    for name, volume, matrix in placed_volumes(root, (SENSOR, BACKING)):
        tube = solids[volume.find("solidref").get("ref")]
        if tube.tag != "tube" or float(tube.get("z")) >= 20:
            continue   # barrel backings are long tubes
        assert tube.get("lunit") == "mm" and tube.get("aunit") == "deg", (name, tube.attrib)
        disk = dict(centre=matrix[:3, 3], axis=matrix[:3, 2], z=float(matrix[2, 3]), phi=float(tube.get("deltaphi")),
                    rmin=float(tube.get("rmin")), rmax=float(tube.get("rmax")), length=float(tube.get("z")),
                    material=bare_name(volume.find("materialref").get("ref")))
        # Strip disks start at r_inn_trkStr0 = 405 mm, pixel disks at <= 271 mm.
        disk["kind"] = "strip" if disk["rmin"] >= 405 else "pixel"
        (sensors if name == SENSOR else backings).append(disk)
    describe = lambda d: f"{d['kind']} disk at z = {d['z']:+.3f} mm"
    vector = lambda v: "(" + ", ".join(f"{x:.6g}" for x in v) + ")"

    def placement_problem(disk):
        """A rotation about z or by 180 degrees leaves a disk unchanged."""
        if np.hypot(*disk["centre"][:2]) > 1e-6 or np.hypot(*disk["axis"][:2]) > 1e-6:
            return f"off the beam axis or tilted: centre {vector(disk['centre'])} mm, axis {vector(disk['axis'])}"
        if abs(disk["phi"] - 360) > 1e-9:
            return f"not a full disk: deltaphi = {disk['phi']} deg"
        return None

    for disk in sensors:
        assert disk["material"] == "G4_Si", f"{describe(disk)} is {disk['material']}, not G4_Si"
        expected = 0.150 if disk["kind"] == "pixel" else 0.320
        assert abs(disk["length"] - expected) < 1e-9, f"{describe(disk)} is {disk['length']} mm thick, not {expected}"
        problem = placement_problem(disk)
        assert problem is None, f"{describe(disk)} is {problem}"
    for kind, positions in declared.items():
        placed = sorted(round(d["z"], 6) for d in sensors if d["kind"] == kind)
        expected = sorted([-z for z in positions] + positions)
        assert placed == expected, (f"{kind} disks at z = {placed} mm, declared +-{positions} mm "
                                    f"(missing {sorted(set(expected) - set(placed))}, "
                                    f"extra or duplicate {sorted(z for z in placed if placed.count(z) > expected.count(z))})")

    # Every backing belongs to the nearest disk of its kind (the disks are at
    # least 70 mm apart), so none serves two disks and none is left over.
    matches = [[] for _ in sensors]
    for backing in backings:
        nearest = min((i for i, d in enumerate(sensors) if d["kind"] == backing["kind"]),
                      key=lambda i: abs(sensors[i]["z"] - backing["z"]))
        matches[nearest].append(backing)
    gaps = {"pixel": [], "strip": []}
    problems = []
    for disk, own in zip(sensors, matches):
        if len(own) != 1:
            problems.append(f"{describe(disk)} has {len(own)} backings, not 1"
                            + (f" (at z = {[round(b['z'], 6) for b in own]} mm)" if own else ""))
            continue
        backing, = own
        distance = np.sign(disk["z"]) * (backing["z"] - disk["z"])   # > 0: behind the disk
        gap = distance - (backing["length"] + disk["length"]) / 2
        gaps[disk["kind"]].append(gap)
        name = f"the backing of the {describe(disk)}, at z = {backing['z']:+.3f} mm,"
        problem = placement_problem(backing)
        if problem:
            problems.append(f"{name} is {problem}")
        if max(abs(backing[r] - disk[r]) for r in ("rmin", "rmax")) > 1e-6:
            problems.append(f"{name} covers r = {backing['rmin']}-{backing['rmax']} mm, "
                            f"the disk {disk['rmin']}-{disk['rmax']} mm")
        if distance <= 0:
            problems.append(f"{name} is in front of the disk")
        elif abs(gap - BACKING_GAP[disk["kind"]]) > GAP_TOLERANCE:
            problems.append(f"{name} has a gap of {gap * 1e3:.1f} um, "
                            f"not {BACKING_GAP[disk['kind']] * 1e3:.0f} +- {GAP_TOLERANCE * 1e3:.0f} um")
    assert not problems, "; ".join(problems)
    print(f"PASS endcap silicon: {len(gaps['pixel'])} pixel disks 150 um, {len(gaps['strip'])} strip disks 320 um, "
          f"all G4_Si, on the beam axis, one per declared z on each side, each with its own backing "
          f"({'/'.join(sorted({b['material'] for b in backings}))}, "
          + ", ".join(f"{kind} gap {min(g) * 1e3:.1f}-{max(g) * 1e3:.1f} um" for kind, g in gaps.items()) + ")",
          flush=True)


def check_endcap_corruptions(gdml, declared, output):
    """Each corruption of the export must be rejected, naming the disk (#190,
    #305); placements that leave the disk unchanged must be accepted."""

    def find(root, name, z, kind="pixel"):
        """(mother, placement, volume, solid) of the disk of this kind nearest to z."""
        volumes = {v.get("name"): v for v in root.find("structure").iter("volume")}
        solids = {s.get("name"): s for s in root.find("solids")}
        found = []
        for mother in volumes.values():
            for placement in mother.findall("physvol"):
                volume = volumes[placement.find("volumeref").get("ref")]
                solid = solids[volume.find("solidref").get("ref")]
                if bare_name(volume.get("name")) == name and placement.find("position") is not None \
                        and (float(solid.get("rmin")) >= 405) == (kind == "strip"):
                    found.append((mother, placement, volume, solid))
        return min(found, key=lambda f: abs(float(f[1].find("position").get("z")) - z))

    def move(name, z, kind="pixel", /, **shift):
        def change(root):
            position = find(root, name, z, kind)[1].find("position")
            for axis, value in shift.items():
                position.set(axis, repr(float(position.get(axis)) + value))
        return change

    def rotate(name, z, /, **angles):
        return lambda root: ET.SubElement(find(root, name, z)[1], "rotation", unit="deg",
                                          **{axis: str(angles.get(axis, 0)) for axis in "xyz"})

    def resize(name, z, kind="pixel", /, **size):
        return lambda root: find(root, name, z, kind)[3].attrib.update({k: str(v) for k, v in size.items()})

    def sensor_material(root):
        backing = find(root, BACKING, -350)[2].find("materialref").get("ref")
        find(root, SENSOR, -350)[2].find("materialref").set("ref", backing)

    def remove_backing(root):
        mother, placement, *_ = find(root, BACKING, -350)
        mother.remove(placement)

    def duplicate_backing(root):
        mother, placement, *_ = find(root, BACKING, -350)
        mother.append(copy.deepcopy(placement))

    def shift_mother(root):
        mother = find(root, SENSOR, -350)[0].get("name")
        placement = next(p for p in root.find("structure").iter("physvol")
                         if p.find("volumeref").get("ref") == mother)
        assert placement.find("position") is None, "the mother volume is not at the origin"
        ET.SubElement(placement, "position", unit="mm", x="1", y="0", z="0")

    def backing_in_front(root):
        find(root, BACKING, -350)[1].find("position").set("z", "-349")

    pixel = "pixel disk at z = -350.000 mm"
    corruptions = {
        "strip thickness 150 um": (resize(SENSOR, -1300, "strip", z=0.15), "strip disk at z = -1300.000 mm is 0.15 mm thick"),
        "sensor of the backing material": (sensor_material, "not G4_Si"),
        "strip disk at z = 2650 mm moved to 1300 mm": (move(SENSOR, 2650, "strip", z=-1350), "duplicate [1300.0, 1300.0]"),
        "sensor displaced by 200 mm": (move(SENSOR, -350, x=200), f"{pixel} is off the beam axis or tilted: centre (200, 0, -350)"),
        "sensor tilted by 5 degrees": (rotate(SENSOR, -350, x=5), f"{pixel} is off the beam axis or tilted"),
        "half a sensor": (resize(SENSOR, -350, deltaphi=180), f"{pixel} is not a full disk"),
        "mother volume displaced by 1 mm": (shift_mother, "is off the beam axis or tilted: centre (1, 0, "),
        "backing removed": (remove_backing, f"{pixel} has 0 backings"),
        "backing duplicated": (duplicate_backing, f"{pixel} has 2 backings"),
        "backing in front of the sensor": (backing_in_front, "at z = -349.000 mm, is in front of the disk"),
        "backing outer radius 40 mm": (resize(BACKING, -350, rmax=40), "covers r = 39.0-40.0 mm"),
        "backing displaced by 200 mm": (move(BACKING, -350, x=200), "is off the beam axis or tilted: centre (200, 0, "),
        "backing tilted by 5 degrees": (rotate(BACKING, -350, y=5), "is off the beam axis or tilted"),
        "pixel gap 150 um": (move(BACKING, -350, z=-0.05), "has a gap of 150.0 um, not 100 +- 1 um"),
        "strip gap 65 um": (move(BACKING, 1300, "strip", z=0.05), "has a gap of 65.0 um, not 15 +- 1 um"),
    }
    equivalents = {
        "sensor rotated by 37 degrees about z": rotate(SENSOR, -350, z=37),
        "sensor rotated by 180 degrees about x": rotate(SENSOR, -350, x=180),
        "backing rotated by 180 degrees about y": rotate(BACKING, -350, y=180),
    }

    def write(name, change):
        tree = ET.parse(gdml)
        before = ET.tostring(tree.getroot())
        change(tree.getroot())
        assert ET.tostring(tree.getroot()) != before, f"change '{name}' did not apply"
        path = output / f"changed_{name.replace(' ', '_')}.gdml"
        tree.write(path)
        return path

    for name, (change, message) in corruptions.items():
        path = write(name, change)
        try:
            check_endcap_silicon(path, declared)
        except AssertionError as error:
            assert message in str(error) and "disk" in str(error), (name, str(error))
            print(f"PASS endcap silicon check rejects {name}: {error}", flush=True)
        else:
            raise AssertionError(f"endcap silicon check accepts {name}")
    for name, change in equivalents.items():
        check_endcap_silicon(write(name, change), declared)
        print(f"PASS endcap silicon check accepts {name}", flush=True)


def check_rail_plates(folder, dr=0.0, dy=0.0):
    """Rail plates of the pixel support tube: two carbon plates, 193 mm x 3.5 mm,
    at phi = 90 and 270 degrees, moving with the tube."""
    root = ET.parse(folder / "events.geometry.gdml").getroot()
    bare = lambda name: re.sub(r"0x[0-9a-fA-F]+$", "", name)
    volume = next(v for v in root.find("structure").iter("volume")
                  if bare(v.get("name")) == "Inner_Detailed_PixelSupportTubeRail_LV")
    solid = next(s for s in root.find("solids") if s.get("name") == volume.find("solidref").get("ref"))
    size = [float(solid.get(axis)) for axis in "xyz"]
    assert solid.tag == "box" and solid.get("lunit") == "mm" and np.allclose(size, [193, 3.5, 2300]), solid.attrib
    assert bare(volume.find("materialref").get("ref")) == "G4_C", volume.find("materialref").attrib
    placements = [p.find("position") for p in root.find("structure").iter("physvol")
                  if p.find("volumeref").get("ref") == volume.get("name")]
    centres = sorted((float(p.get("x", 0)), float(p.get("y", 0))) for p in placements)
    assert np.allclose(centres, [(0, -295 - dr + dy), (0, 295 + dr + dy)], atol=1e-6), centres
    print(f"PASS rail plates of {folder.name} at (x, y) = {centres} mm", flush=True)


def check_uniform_scale(nominal, scaled):
    """B4: 10 % more density in every inner-detector volume except the beam pipe
    (it anchors the photon flux) and the silicon sensors; the calorimeter, the
    cavities and the magnetic-field volume stay nominal."""
    def densities(folder):
        volumes = json.loads((folder / "events.geometry.json").read_text())["volumes"]
        # Layers share logical names, so the key includes the size.
        result = {}
        for v in volumes:
            key = v["logical_name"], v["cubic_volume_mm3"]
            value = v["material"]["name"], v["material"]["density_g_per_cm3"]
            assert result.setdefault(key, value) == value, (key, value, result[key])
        return result
    before, after = densities(nominal), densities(scaled)
    assert before.keys() == after.keys()
    changed = {name for name in before if not np.isclose(after[name][1], before[name][1], rtol=1e-9, atol=0)}
    for name in changed:
        assert np.isclose(after[name][1] / before[name][1], 1.10, rtol=1e-9, atol=0), (name, before[name], after[name])
    expected = {name for name, (material, density) in before.items()
                if name[0].startswith("Inner_") and density > 1e-6   # not vacuum
                and material not in ("G4_Si", "G4_Be")}
    assert changed == expected, f"scaled but should not be: {changed - expected}; not scaled: {expected - changed}"
    assert "Inner_trkPix_LV_iron" in {name for name, _ in changed}
    assert any(material == "G4_Si" for material, _ in before.values())
    assert "Inner_Detailed_BeamPipe_LV" in {name for name, _ in before.keys() - changed}
    print(f"PASS B4 scales {len(changed)} inner-detector volumes, not the beam pipe or the sensors", flush=True)


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-geometry-output-"))
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    base = json.loads((cocoa / "config/config_minbias.json").read_text())
    for system in ("ECAL", "HCAL"):
        base["Geometry_definition"]["Detector_granularity"]["Number_of_pixels_" + system] = [8, 8, 8]

    def run(name, variation=None, beamspot=False, change=None, expected=0, macro_path=None, timeout=240):
        folder = output / name
        folder.mkdir()
        for asset in ("tracking_configuration", "pflow_configuration", "macro"):
            (folder / asset).symlink_to(cocoa / asset, target_is_directory=True)
        config = copy.deepcopy(base)
        config["Output_file_path"] = str(folder / "unused.root")
        config["Save_geometry_json"] = config["Save_geometry_gdml"] = True
        if change:
            change(config)
        (folder / "config.json").write_text(json.dumps(config))
        macro = folder / "input.mac"
        macro.write_text(
            f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {cocoa / 'tests/fixtures/photon.hmc'}\n/run/beamOn 1\n"
        )
        if beamspot:
            macro = cocoa / "macro/Pythia8/minimum_bias_beamspot.in"
        if macro_path:
            macro = cocoa / macro_path
        command = [str(executable), "-c", str(folder / "config.json"), "-m", str(macro),
                   "-s", "123", "-n", "10" if beamspot else "1", "-o", str(folder / "events.root")]
        if isinstance(variation, dict):
            (folder / "variation.json").write_text(json.dumps(variation))
            variation = folder / "variation.json"
        if variation:
            command += ["-g", str(variation)]
        with (folder / "run.log").open("w") as log:
            result = subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT, timeout=timeout)
        if expected:
            assert result.returncode != 0, f"{name}: invalid variation accepted"
            assert result.returncode not in (-11, 139), f"{name}: segmentation fault"
            print(f"PASS {name}: rejected", flush=True)
            return None
        assert result.returncode == 0, f"{name}: exit {result.returncode}; see {folder}"
        assert (folder / "events.geometry.json").is_file()
        assert (folder / "events.geometry.gdml").is_file()
        assert not (folder / "unused.geometry.json").exists(), "sidecar ignored output override"
        with (folder / "validation.log").open("w") as log:
            tree = "Low_Tree" if config.get("Use_high_granularity") else "Out_Tree"
            subprocess.run([sys.executable, str(cocoa / "util/validate_output.py"), str(folder / "events.root"), "--tree", tree],
                           stdout=log, stderr=subprocess.STDOUT, check=True, timeout=60)
        print(f"PASS {name}: output validated", flush=True)
        return folder

    def compare(first, second, ignore=()):
        with (second / "comparison.log").open("w") as log:
            subprocess.run([sys.executable, str(cocoa / "util/compare_outputs.py"),
                            str(first / "events.root"), str(second / "events.root"), *(["--ignore", *ignore] if ignore else [])],
                           stdout=log, stderr=subprocess.STDOUT, check=True, timeout=60)

    nominal = run("nominal")
    declared = declared_disk_positions(cocoa)
    # The nominal backing is 4.25 mm of carbon; without these keys it is 350 um
    # of iron. The gap to the disk is the same.
    iron = run("iron_backing", change=lambda c: [c["Geometry_definition"].pop(key) for key in
                                                 ("Layer_backing_material", "Layer_backing_thickness_mm")])
    for folder in (nominal, iron):
        check_endcap_silicon(folder / "events.geometry.gdml", declared)
        check_endcap_corruptions(folder / "events.geometry.gdml", declared, folder)
    variants = {}
    for variation in sorted((cocoa / "config/geometry_variations").glob("*.json")):
        variants[variation.stem] = run(variation.stem, variation)
    check_rail_plates(nominal)
    check_rail_plates(variants["B2_displaced_support"], dr=15.0)
    check_rail_plates(variants["B3_complex"], dy=-8.0)
    # Same geometry (the fingerprint is compared), different variation label.
    compare(nominal, variants["B0_nominal"],
            ["geometry_variation_name", "geometry_variation_source", "geometry_variation_json",
             "run_key"])   # the variation is an input of the run key (issue #124)

    check_uniform_scale(nominal, variants["B4_uniform_scale"])
    # Without the detailed material there is no beam pipe to anchor the flux.
    run("B4_not_detailed", cocoa / "config/geometry_variations/B4_uniform_scale.json", expected=1,
        change=lambda c: c["Geometry_definition"].update(Use_detailed_tracker_material=False))
    assert "Use_detailed_tracker_material" in (output / "B4_not_detailed/run.log").read_text()

    # config_minbias has no ID-support iron (issue #82); switch it on to test
    # its density scaling.
    precision = run("density_precision", {"name": "precision", "density_scale": {
        "layer_backing": 1.10001, "id_support": 1.10002}},
        change=lambda c: c["Geometry_definition"].update(Use_ID_support=True))
    def iron_densities(folder):
        volumes = json.loads((folder / "events.geometry.json").read_text())["volumes"]
        return {v["logical_name"]: v["material"]["density_g_per_cm3"] for v in volumes}
    with_support = run("with_id_support", change=lambda c: c["Geometry_definition"].update(Use_ID_support=True))
    original, scaled = iron_densities(with_support), iron_densities(precision)
    for name, factor in (("Inner_trkPix_LV_iron", 1.10001), ("Iron_gap_barrel_ID_LV", 1.10002)):
        assert np.isclose(scaled[name] / original[name], factor, rtol=1e-12, atol=0), name

    first, second = run("beamspot", beamspot=True), run("beamspot_repeat", beamspot=True)
    compare(first, second)
    source = uproot.source.file.MultithreadedFileSource
    with uproot.open(first / "events.root", handler=source) as f:
        a = f["Out_Tree"].arrays(["particle_prod_x", "particle_prod_z"], library="ak")
        assert float(ak.std(a["particle_prod_z"])) > 10, "longitudinal beamspot missing"
        assert float(ak.std(a["particle_prod_x"])) > 0.001, "transverse beamspot missing"
    with uproot.open(nominal / "events.root", handler=source) as f:
        fingerprint = f["RunInfo"]["geometry_fingerprint"].array(library="np")[0]
    fingerprints = []
    for name, folder in variants.items():
        with uproot.open(folder / "events.root", handler=source) as f:
            info = f["RunInfo"].arrays(library="np")
            fingerprints.append(info["geometry_fingerprint"][0])
            assert info["geometry_variation_name"][0] == name
            assert (info["geometry_fingerprint"][0] == fingerprint) == (name == "B0_nominal")
    assert len(set(fingerprints)) == len(fingerprints), "geometry fingerprints collided"

    run("superclustering", change=lambda c: c.update(Do_superclustering=True))
    run("no_graph", change=lambda c: c.update(Save_truth_particle_graph=False))
    run("no_secondary", change=lambda c: c["Truth_record"].update(
        Record_secondary_conversions=False, Record_secondary_nuclear_interactions=False))
    def high_granularity(config):
        config["Use_high_granularity"] = True
        config["Geometry_definition"]["High_Granularity_detector"] = {
            "Number_of_pixels_ECAL": [[16], [16], [16]],
            "Number_of_pixels_HCAL": [[16], [16], [16]],
            "Width_of_ECAL_layers_in_X0": [[4], [16], [2]],
            "Width_of_HCAL_layers_in_Lambda_int": [[1.5], [4.1], [1.8]],
        }
    run("high_granularity", change=high_granularity)
    # One ttbar or photon+jet event can take several minutes on a busy node.
    run("ttbar", macro_path="macro/Pythia8/ttbar.in", timeout=1200)
    run("gjet", macro_path="macro/Pythia8/gjet.in", timeout=1200)
    run("bad_key", {"name": "bad", "typo": True}, expected=1)
    run("bad_density", {"name": "bad", "density_scale": {"all": -1}}, expected=1)
    run("bad_export", change=lambda c: c.update(Geometry_json_path=str(output / "missing" / "geometry.json")), expected=1)
    run("overlap", {"name": "bad", "extra_volumes": [{"name": "overlap", "material": "G4_Al",
        "r_min_mm": 30, "r_max_mm": 100, "z_min_mm": -100, "z_max_mm": 100}]}, expected=1)
    print("PASS: geometry, density precision, metadata, beamspot and reproducibility checks", flush=True)


if __name__ == "__main__":
    main()

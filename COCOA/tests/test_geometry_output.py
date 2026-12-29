"""Full-executable geometry, truth-output and reproducibility regressions.

Run in the COCOA runtime: python COCOA/tests/test_geometry_output.py EXECUTABLE
Requires uproot, awkward and numpy. Retains artifacts in a temporary directory.
"""

import copy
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


def declared_disk_positions(cocoa):
    """|z| of the endcap disks declared in DetectorGeometryDefinitions.hh, in mm."""
    header = (cocoa / "include/DetectorGeometryDefinitions.hh").read_text()
    return {kind: sorted(float(z) for z in re.findall(rf"pos_EndCap_trk{tag}\d+\s*=\s*([0-9.]+)\s*\*\s*mm", header))
            for kind, tag in (("pixel", "Pix"), ("strip", "Str"))}


def check_endcap_silicon(gdml, declared):
    """Endcap silicon disks (#40, #190): every placed disk is G4_Si, 150 um (pixel)
    or 320 um (strip) thick, one disk at each declared position on each side,
    and a backing behind it with a positive gap. Raises AssertionError naming
    the disk."""
    root = ET.parse(gdml).getroot()
    bare = lambda name: re.sub(r"0x[0-9a-fA-F]+$", "", name)
    solids = {s.get("name"): s for s in root.find("solids")}
    volumes = {v.get("name"): v for v in root.find("structure").iter("volume")}
    sensors, backings = [], []
    for mother in volumes.values():
        for placement in mother.findall("physvol"):
            volume = volumes[placement.find("volumeref").get("ref")]
            name = bare(volume.get("name"))
            if name not in ("Inner_Cone_Gap", "Inner_trkPix_LV_iron"):
                continue
            tube = solids[volume.find("solidref").get("ref")]
            if tube.tag != "tube" or float(tube.get("z")) >= 20:
                continue   # barrel backings are long tubes
            assert tube.get("lunit") == "mm", (name, tube.attrib)
            position = placement.find("position")
            assert position is None or position.get("unit") in (None, "mm"), position.attrib
            disk = dict(z=float(position.get("z", 0)) if position is not None else 0.0,
                        rmin=float(tube.get("rmin")), rmax=float(tube.get("rmax")), length=float(tube.get("z")),
                        material=bare(volume.find("materialref").get("ref")))
            # Strip disks start at r_inn_trkStr0 = 405 mm, pixel disks at <= 271 mm.
            disk["kind"] = "strip" if disk["rmin"] >= 405 else "pixel"
            (sensors if name == "Inner_Cone_Gap" else backings).append(disk)
    describe = lambda d: f"{d['kind']} disk at z = {d['z']:+.3f} mm"
    for disk in sensors:
        assert disk["material"] == "G4_Si", f"{describe(disk)} is {disk['material']}, not G4_Si"
        expected = 0.150 if disk["kind"] == "pixel" else 0.320
        assert abs(disk["length"] - expected) < 1e-9, f"{describe(disk)} is {disk['length']} mm thick, not {expected}"
    for kind, positions in declared.items():
        placed = sorted(round(d["z"], 6) for d in sensors if d["kind"] == kind)
        expected = sorted([-z for z in positions] + positions)
        assert placed == expected, (f"{kind} disks at z = {placed} mm, declared +-{positions} mm "
                                    f"(missing {sorted(set(expected) - set(placed))}, "
                                    f"extra or duplicate {sorted(z for z in placed if placed.count(z) > expected.count(z))})")
    gaps = {"pixel": [], "strip": []}
    for disk in sensors:
        behind = [b for b in backings if b["kind"] == disk["kind"] and abs(b["rmin"] - disk["rmin"]) < 1e-6
                  and np.sign(b["z"]) == np.sign(disk["z"]) and abs(b["z"]) > abs(disk["z"])]
        assert behind, f"{describe(disk)} has no backing behind it"
        nearest = min(behind, key=lambda b: abs(b["z"] - disk["z"]))
        gap = abs(nearest["z"] - disk["z"]) - (nearest["length"] + disk["length"]) / 2
        assert gap > 0, f"{describe(disk)} overlaps its backing (gap {gap * 1e3:.1f} um)"
        gaps[disk["kind"]].append(gap)
    print(f"PASS endcap silicon: {sum(d['kind'] == 'pixel' for d in sensors)} pixel disks 150 um, "
          f"{sum(d['kind'] == 'strip' for d in sensors)} strip disks 320 um, all G4_Si, one per declared z on each side, "
          f"backing gaps {min(gaps['pixel']) * 1e3:.0f} um (pixel) and {min(gaps['strip']) * 1e3:.0f} um (strip)",
          flush=True)

def check_endcap_corruptions(gdml, declared, output):
    """Each corruption of the export must be rejected, naming the disk (#190)."""
    text = gdml.read_text()
    strip_tube = re.search(r'<tube[^>]*rmin="405"[^>]*z="0\.32"[^>]*/>', text).group(0)
    material_si = re.search(r'<materialref ref="(G4_Si[^"]*)"/>', text).group(1)
    # Another material for a sensor: iron if the export has it, else the backing's.
    other = re.search(r'<material [^>]*name="(G4_Fe[^"]*)"', text) or \
        re.search(r'<volume name="Inner_trkPix_LV_iron[^"]*">\s*<materialref ref="([^"]*)"/>', text)
    sensor_volume = re.search(r'<volume name="Inner_Cone_Gap[^"]*">\s*<materialref ref="G4_Si[^"]*"/>', text).group(0)
    corruptions = {
        "strip thickness 150 um": (text.replace(strip_tube, strip_tube.replace('z="0.32"', 'z="0.15"')), "thick"),
        "first disk at z = 2650 mm moved to 1300 mm": (re.sub(r'(<physvol[^>]*>\s*<volumeref ref="Inner_Cone_Gap[^"]*"/>\s*'
                                                 r'<position [^>]*z=")2650(")', r"\g<1>1300\g<2>", text, count=1),
                                          "duplicate"),
    }
    corruptions[f"sensor of {re.sub(r'0x[0-9a-fA-F]+$', '', other.group(1))}"] = (
        text.replace(sensor_volume, sensor_volume.replace(material_si, other.group(1))), "not G4_Si")
    for name, (corrupted, message) in corruptions.items():
        assert corrupted != text, f"corruption '{name}' did not apply"
        path = output / f"corrupted_{name.replace(' ', '_')}.gdml"
        path.write_text(corrupted)
        try:
            check_endcap_silicon(path, declared)
        except AssertionError as error:
            assert message in str(error) and "disk" in str(error), (name, str(error))
            print(f"PASS endcap silicon check rejects {name}: {error}", flush=True)
        else:
            raise AssertionError(f"endcap silicon check accepts {name}")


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
    gdml = nominal / "events.geometry.gdml"
    declared = declared_disk_positions(cocoa)
    check_endcap_silicon(gdml, declared)
    check_endcap_corruptions(gdml, declared, output)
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

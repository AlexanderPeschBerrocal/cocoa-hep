"""Full-executable geometry, truth-output and reproducibility regressions.

Run in the COCOA runtime: python COCOA/tests/test_geometry_output.py EXECUTABLE
Requires uproot, awkward and numpy. Retains artifacts in a temporary directory.
"""

import copy
import json
from pathlib import Path
import resource
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

import awkward as ak
import numpy as np
import uproot


def check_endcap_silicon(gdml):
    """Endcap silicon disks use the declared thicknesses: 150 um pixels, 320 um strips (#40)."""
    root = ET.parse(gdml).getroot()
    solids = {s.get("name"): s for s in root.find("solids")}
    thickness = {"pixel": [], "strip": []}
    for volume in root.find("structure").iter("volume"):
        if not volume.get("name").startswith("Inner_Cone_Gap"):
            continue
        tube = solids[volume.find("solidref").get("ref")]
        assert tube.tag == "tube" and tube.get("lunit") == "mm", volume.get("name")
        # Strip disks start at r_inn_trkStr0 = 405 mm, pixel disks at <= 271 mm.
        kind = "strip" if float(tube.get("rmin")) >= 405 else "pixel"
        thickness[kind].append(float(tube.get("z")))  # GDML z is the full length
    assert len(thickness["pixel"]) == 20 and len(thickness["strip"]) == 10, \
        {kind: len(values) for kind, values in thickness.items()}
    assert np.allclose(thickness["pixel"], 0.150, rtol=0, atol=1e-9), thickness["pixel"]
    assert np.allclose(thickness["strip"], 0.320, rtol=0, atol=1e-9), thickness["strip"]
    print("PASS endcap silicon: 20 pixel disks 150 um, 10 strip disks 320 um", flush=True)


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
    check_endcap_silicon(nominal / "events.geometry.gdml")
    variants = {}
    for variation in sorted((cocoa / "config/geometry_variations").glob("*.json")):
        variants[variation.stem] = run(variation.stem, variation)
    # Same geometry (the fingerprint is compared), different variation label.
    compare(nominal, variants["B0_nominal"],
            ["geometry_variation_name", "geometry_variation_source", "geometry_variation_json"])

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

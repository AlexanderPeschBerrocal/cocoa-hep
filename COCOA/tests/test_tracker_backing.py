"""Full-executable regressions for the tracker iron and layer backing (issue #82).

Run in the COCOA runtime: python COCOA/tests/test_tracker_backing.py EXECUTABLE
Requires uproot and numpy. Retains artifacts in a temporary directory.

Checks (reduced calorimeter segmentation):
- config_minbias.json (paper 1): no ID-support iron volumes; every backing
  volume is G4_C, 4.25 mm thick in the exported GDML, with the same X0 per
  layer as 350 um of iron (within 0.1 %); RunInfo records the choice;
- config_default.json: the nominal geometry, 350 um G4_Fe backing and the
  ID-support iron;
- a geantino scan with the same rays through the paper geometry and through
  the same geometry with the nominal iron backing gives the same tracker X0
  per |eta| bin within 2 %;
- invalid Layer_backing_* values stop the run with status 1: also an explicit
  null (issue #204: it silently fell back to the old default, e.g. iron) and
  a thickness below 1 um (issue #205: Geant4 aborted); so does a backing too
  thick for the detailed tracker (moved volumes overlap);
- each key alone overrides only itself, and the 1 um lower bound builds;
  with the other key omitted it takes its default, 350 um or G4_Fe (#281),
  in RunInfo and in the 39 backing volumes of the exported GDML;
- RunInfo reports the backing COCOA built, after a variation's material
  override and density scale; without an inner detector, and with an imported
  GDML tracker, none (empty, 0 mm), even if an imported volume is named like
  the backing (issue #202).
"""

import copy
import json
from pathlib import Path
import re
import resource
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

import numpy as np
import uproot

# uproot's default file source can stall in LCG_109 (#259); read local files directly.
LOCAL = uproot.source.file.MultithreadedFileSource


def load_config(path):
    return json.loads(re.sub(r"^\s*//.*$", "", path.read_text(), flags=re.M))


def backing_solids(gdml):
    """Thickness (mm) and material of every backing volume in the exported GDML."""
    root = ET.parse(gdml).getroot()
    solids = {s.get("name"): s for s in root.find("solids")}
    out = []
    for volume in root.find("structure").iter("volume"):
        if not volume.get("name").startswith("Inner_trkPix_LV_iron"):
            continue
        solid = solids[volume.find("solidref").get("ref")]
        material = re.sub(r"0x[0-9a-f]+$", "", volume.find("materialref").get("ref"))
        assert solid.get("lunit") == "mm", solid.attrib
        assert solid.tag == "tube", solid.tag
        if float(solid.get("z")) < 20:
            thickness = float(solid.get("z"))  # endcap disk: GDML z is the full length
        else:
            thickness = float(solid.get("rmax")) - float(solid.get("rmin"))  # barrel layer
        out.append((thickness, material))
    return out


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-tracker-backing-"))
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    photon = (f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {cocoa / 'tests/fixtures/photon.hmc'}\n"
              "/run/beamOn 1\n")

    def run(name, config, macro_text, expected=0, message=None):
        folder = output / name
        folder.mkdir()
        for asset in ("tracking_configuration", "pflow_configuration", "macro"):
            (folder / asset).symlink_to(cocoa / asset, target_is_directory=True)
        config = copy.deepcopy(config)
        for system in ("ECAL", "HCAL"):
            config["Geometry_definition"]["Detector_granularity"]["Number_of_pixels_" + system] = [8, 8, 8]
        config["Output_file_path"] = str(folder / "unused.root")
        config["Save_geometry_gdml"] = True
        (folder / "config.json").write_text(json.dumps(config))
        (folder / "input.mac").write_text(macro_text)
        command = [str(executable), "-c", str(folder / "config.json"), "-m", str(folder / "input.mac"),
                   "-s", "4", "-o", str(folder / "events.root")]
        with (folder / "run.log").open("w") as log:
            result = subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT, timeout=600)
        if expected:
            text = (folder / "run.log").read_text(errors="replace")
            assert result.returncode == 1, f"{name}: exit {result.returncode}; see {folder}"
            assert "COCOA: fatal error" in text and message in text, name
            print(f"PASS {name}: rejected", flush=True)
            return None
        assert result.returncode == 0, f"{name}: exit {result.returncode}; see {folder}"
        return folder

    def run_info(folder):
        with uproot.open(folder / "events.root", handler=LOCAL) as f:
            info = {k: v[0] for k, v in f["RunInfo"].arrays(library="np").items()}
            x0 = dict(zip(*[f["Materials"][k].array(library="np") for k in ("name", "x0_mm")]))
            volumes = list(f["Volumes"]["name"].array(library="np"))
        return info, x0, volumes

    # --- Paper geometry -------------------------------------------------------
    paper_config = load_config(cocoa / "config/config_minbias.json")
    paper = run("paper", paper_config, photon)
    info, x0, volumes = run_info(paper)
    assert info["use_id_support"] == 0 and info["layer_backing_material"] == "G4_C", info
    assert np.isclose(info["layer_backing_thickness_mm"], 4.25), info
    assert not any(v.startswith(("Iron_gap_barrel", "Iron_ID_cone")) for v in volumes), \
        [v for v in volumes if v.startswith("Iron")]
    solids = backing_solids(paper / "events.geometry.gdml")
    assert len(solids) == 9 + 30, len(solids)  # 9 barrel layers, 30 endcap disks
    assert all(material == "G4_C" for _, material in solids), set(m for _, m in solids)
    assert np.allclose([t for t, _ in solids], 4.25, atol=1e-9), sorted(set(t for t, _ in solids))
    per_layer = 4.25 / x0["G4_C"]
    nominal_per_layer = 0.35 / 17.574934  # 350 um G4_Fe (X0 from Geant4 11.4)
    assert abs(per_layer / nominal_per_layer - 1) < 1e-3, (per_layer, nominal_per_layer)
    print(f"PASS paper: no ID-support iron, 39 backing volumes of 4.25 mm G4_C, "
          f"X0 per layer {per_layer:.5f} (iron: {nominal_per_layer:.5f})", flush=True)

    # --- Default geometry is unchanged ----------------------------------------
    default = run("default", load_config(cocoa / "config/config_default.json"), photon)
    info, x0, volumes = run_info(default)
    assert info["use_id_support"] == 1 and info["layer_backing_material"] == "G4_Fe", info
    assert np.isclose(info["layer_backing_thickness_mm"], 0.35), info
    assert any(v.startswith("Iron_gap_barrel") for v in volumes) and any(v.startswith("Iron_ID_cone") for v in volumes)
    solids = backing_solids(default / "events.geometry.gdml")
    assert all(material == "G4_Fe" for _, material in solids)
    assert np.allclose([t for t, _ in solids], 0.35, atol=1e-9), sorted(set(t for t, _ in solids))
    print("PASS default: 350 um G4_Fe backing and ID-support iron", flush=True)

    # --- Same tracker X0 with carbon as with iron ------------------------------
    scan_config = load_config(cocoa / "config/config_geantino_scan_minbias_geometry.json")
    iron_config = copy.deepcopy(scan_config)
    for key in ("Layer_backing_material", "Layer_backing_thickness_mm"):
        iron_config["Geometry_definition"].pop(key)
    scan = "/generator/select particleGun\n/generator/geantino/eta -2.5 2.5\n/run/beamOn 2000\n"
    tracker_x0 = {}
    for name, config in (("scan_carbon", scan_config), ("scan_iron", iron_config)):
        folder = run(name, config, scan)
        with uproot.open(folder / "events.root", handler=LOCAL) as f:
            a = f["Out_Tree"].arrays(library="np")
        tracker_x0[name] = (np.abs(a["geantino_init_eta"]),
                            np.array([layers[0] for layers in a["geantino_radiation_length_layers"]]))
    eta_c, x_c = tracker_x0["scan_carbon"]
    eta_i, x_i = tracker_x0["scan_iron"]
    assert np.array_equal(eta_c, eta_i), "the two scans must use the same rays"
    for low, high in ((0.0, 0.5), (0.5, 1.0), (1.0, 1.5), (1.5, 2.0), (2.0, 2.5)):
        sel = (eta_c >= low) & (eta_c < high)
        ratio = x_c[sel].mean() / x_i[sel].mean()
        assert abs(ratio - 1) < 0.02, (low, high, ratio)
        print(f"PASS tracker X0 |eta| {low}-{high}: carbon {x_c[sel].mean():.4f}, iron {x_i[sel].mean():.4f} "
              f"(ratio {ratio:.4f})", flush=True)

    # --- Invalid values -------------------------------------------------------
    for name, key, value in (("bad_material", "Layer_backing_material", "G4_Unobtainium"),
                             ("bad_thickness_zero", "Layer_backing_thickness_mm", 0),
                             ("bad_thickness_large", "Layer_backing_thickness_mm", 20),
                             ("bad_thickness_text", "Layer_backing_thickness_mm", "4 mm")):
        config = copy.deepcopy(paper_config)
        config["Geometry_definition"][key] = value
        run(name, config, photon, expected=1, message=key)
    for name, key, value, message in (
            ("null_material", "Layer_backing_material", None, "'Geometry_definition.Layer_backing_material' is null"),
            ("null_thickness", "Layer_backing_thickness_mm", None, "'Geometry_definition.Layer_backing_thickness_mm' is null"),
            ("bad_thickness_tiny", "Layer_backing_thickness_mm", 1e-15, "Layer_backing_thickness_mm must be a number in [0.001, 9]"),
            ("bad_thickness_below_bound", "Layer_backing_thickness_mm", 0.0009, "Layer_backing_thickness_mm must be a number in [0.001, 9]")):
        config = copy.deepcopy(paper_config)
        config["Geometry_definition"][key] = value
        run(name, config, photon, expected=1, message=message)
    # Explicit null elsewhere is rejected the same way, with its path.
    config = copy.deepcopy(paper_config)
    config["Geometry_definition"]["Noise_in_ECAL"][1] = None
    run("null_in_array", config, photon, expected=1, message="'Geometry_definition.Noise_in_ECAL[1]' is null")

    # Each key alone changes only itself; the lower bound builds. An omitted
    # key takes its own default (350 um, G4_Fe) whatever the other key says
    # (issue #281: config_minbias.json sets both keys, so the override cases
    # alone did not test the defaults).
    for name, change, omit, material, thickness in (
            ("only_material", {"Layer_backing_material": "G4_Al"}, None, "G4_Al", 4.25),
            ("only_thickness", {"Layer_backing_thickness_mm": 2.0}, None, "G4_C", 2.0),
            ("thickness_lower_bound", {"Layer_backing_thickness_mm": 0.001}, None, "G4_C", 0.001),
            ("material_default_thickness", {"Layer_backing_material": "G4_Al"}, "Layer_backing_thickness_mm",
             "G4_Al", 0.35),
            ("thickness_default_material", {"Layer_backing_thickness_mm": 2.0}, "Layer_backing_material",
             "G4_Fe", 2.0)):
        config = copy.deepcopy(paper_config)
        config["Geometry_definition"].update(change)
        if omit:
            del config["Geometry_definition"][omit]
            assert omit not in config["Geometry_definition"]
        folder = run(name, config, photon)
        info, _, _ = run_info(folder)
        assert info["layer_backing_material"] == material and np.isclose(info["layer_backing_thickness_mm"], thickness), \
            (name, info["layer_backing_material"], info["layer_backing_thickness_mm"])
        # The built volumes too: RunInfo has its own fallback for the thickness.
        solids = backing_solids(folder / "events.geometry.gdml")
        assert len(solids) == 39 and all(m == material for _, m in solids), (name, set(m for _, m in solids))
        assert np.allclose([t for t, _ in solids], thickness, atol=1e-9), (name, sorted(set(t for t, _ in solids)))
        print(f"PASS {name}: RunInfo and 39 built volumes {material}, {thickness} mm", flush=True)

    # RunInfo reports the material actually built, after the variation.
    config = copy.deepcopy(paper_config)
    config["Geometry_definition"]["Tracker_geometry_variation"] = {
        "name": "backing_override", "material_override": {"layer_backing": "G4_Al"},
        "density_scale": {"layer_backing": 1.1}}
    info, _, _ = run_info(run("variation_override", config, photon))
    assert info["layer_backing_material"] == "G4_Al_x1p1000" and np.isclose(info["layer_backing_thickness_mm"], 4.25), info
    print("PASS variation_override: RunInfo G4_Al_x1p1000, 4.25 mm", flush=True)

    # Imported GDML tracker: COCOA builds no backing, also when an imported
    # volume gets the backing's name from prefix + source name (#202).
    fixture = (cocoa / "tests/fixtures/synthetic_tracker.gdml").read_text()
    for name, text, volume, prefix in (("gdml_ordinary", fixture, "Shell", "GDML_"),
                                       ("gdml_backing_name", fixture.replace("Shell0x41", "ner_trkPix_LV_iron0x41"),
                                        "ner_trkPix_LV_iron", "In")):
        gdml = output / f"{name}.gdml"
        gdml.write_text(text)
        config = copy.deepcopy(paper_config)
        geometry = config["Geometry_definition"]
        for key in ("Layer_backing_material", "Layer_backing_thickness_mm", "Use_inner_detector", "Use_ID_support",
                    "Use_detailed_tracker_material", "Tracker_geometry_variation"):
            geometry.pop(key, None)
        geometry["Tracker_gdml"] = {"file": str(gdml), "volumes": [volume], "name_prefix": prefix}
        info, _, volumes = run_info(run(name, config, photon))
        assert info["layer_backing_material"] == "" and info["layer_backing_thickness_mm"] == 0, \
            (name, info["layer_backing_material"], info["layer_backing_thickness_mm"])
        assert (prefix + volume) in volumes, (name, prefix + volume)
        print(f"PASS {name}: imported {prefix + volume}, RunInfo backing empty, 0 mm", flush=True)

    # Thicker than the clearance to the cable bundle (r = 1010 mm) with the
    # detailed tracker: the moved volumes are overlap-checked and the run stops.
    config = copy.deepcopy(paper_config)
    config["Geometry_definition"]["Layer_backing_thickness_mm"] = 6
    run("overlap_6mm_detailed", config, photon, expected=1, message="overlap other volumes")

    # Without an inner detector there is no backing: RunInfo says so.
    config = copy.deepcopy(paper_config)
    config["Geometry_definition"]["Use_inner_detector"] = False
    info, _, _ = run_info(run("no_inner_detector", config, photon))
    assert info["layer_backing_material"] == "" and info["layer_backing_thickness_mm"] == 0, info
    print("PASS no_inner_detector: RunInfo backing empty, 0 mm", flush=True)
    print("PASS: tracker backing", flush=True)


if __name__ == "__main__":
    main()

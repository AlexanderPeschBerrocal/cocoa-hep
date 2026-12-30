"""Full-executable regressions for the geantino material scan (issue #49).

Run in the COCOA runtime: python COCOA/tests/test_geantino_scan.py EXECUTABLE
Requires uproot, awkward, numpy and PyROOT (TGeo). Retains artifacts in a
temporary directory.

Checks, for both shipped scan configs (config_geantino_scan.json and
config_geantino_scan_minbias_geometry.json, with reduced calorimeter
segmentation):
- the scan builds the same geometry (RunInfo.geometry_fingerprint) as its
  physics config (config_default.json, config_minbias.json);
- geantino directions cover the requested eta and phi ranges, both signs of
  eta and the full azimuth;
- for every event, X0 and lambda per scan layer agree with an independent ray
  trace through the exported GDML along the recorded (eta, phi). A label
  shifted by 0.001 in eta (the old off-by-one) fails this comparison;
- invalid /generator/geantino ranges stop the run with status 1, also with a
  unit, a third value or text after the bounds (issue #199: they were dropped
  silently, "1 1 deg" scanned 1 rad), a trailing "!" or a single bound
  (issue #287: "1 1 !" was accepted), or |phi| above 2 pi by any amount
  (issue #287: a tolerance of 1e-9 rad), or one malformed token in place of
  two numbers ("0.1.3" was read as 0.1 and .3); an inline comment, phi = +-2 pi and
  values just inside are accepted;
- 100 rays within 4e-8 of eta = 1.5 (a barrel/endcap transition) are stored
  with 100 distinct directions in double precision; the calorimeter material
  switches once along the stored eta, and replaying the rays next to the
  switch from their stored direction gives the same material (issue #198:
  as float all 100 were stored as 1.5);
- with Calorimeter_time_cut_ns or Kill_particles_entering_calorimeter set, a
  fixed-direction ray gets the same X0 and lambda per layer as without (issue
  #200: geantinos were cut and the layers behind written as 0);
- util/validate_output.py passes on both scans, accepts a ray without material
  and reports each missing column, invalid directions, a wrong number of
  layers and lengths that are negative or not finite (issue #363).
"""

import contextlib
import copy
import dataclasses
import importlib.util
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

# Keys in which a scan config may differ from its physics config.
RUN_SETTINGS = {"Type_of_running", "Macro_file_path", "Output_file_path", "Save_truth_particle_graph",
                "Save_geometry_json", "Save_geometry_gdml", "Geometry_json_path", "Geometry_gdml_path",
                "Truth_record", "Fiducial_cuts", "Graph_construction", "TopoClustering", "Particle_flow",
                "Jet_parameters", "Skip_unuseable_tracks", "Do_superclustering"}
PAIRS = (("config_geantino_scan.json", "config_default.json"),
         ("config_geantino_scan_minbias_geometry.json", "config_minbias.json"))
N_EVENTS = 300
ETA_RANGE = (-2.8, 2.8)
PHI_RANGE = (-math.pi, math.pi)


def load_config(path):
    """JSON with // comment lines, as accepted by COCOA."""
    return json.loads(re.sub(r"^\s*//.*$", "", path.read_text(), flags=re.M))


def geometry(config):
    geometry = dict(config["Geometry_definition"])
    if geometry.get("Tracker_geometry_variation", "") == "":
        geometry.pop("Tracker_geometry_variation", None)
    return geometry


def scan_layers(config):
    """Calorimeter layer LV name -> index in the per-layer vectors, as in SteppingAction."""
    granularity = config["Geometry_definition"]["Detector_granularity"]
    layers, index = {}, 0
    for system in ("ECAL", "HCAL"):
        # Standard granularity: one sublayer per layer (names ECAL<layer>_1_...).
        for low in range(len(granularity[f"Number_of_pixels_{system}"])):
            for suffix in ("_forward_LV", "_back_LV", "_Endcap_forward_LV", "_Endcap_back_LV"):
                layers[f"{system}{low + 1}_1{suffix}"] = index + 1
            index += 1
        index += 1
    return layers, len(granularity["Number_of_pixels_ECAL"]) + 1


def trace_closure(root_file, gdml, layers, iron_gap_index):
    """Largest relative difference per event between the scan and a TGeo ray trace."""
    import ROOT
    ROOT.gErrorIgnoreLevel = ROOT.kWarning
    with uproot.open(root_file, handler=LOCAL) as f:
        materials = f["Materials"].arrays(library="np")
        events = f["Out_Tree"].arrays(library="np")
    x0 = dict(zip(materials["name"], materials["x0_mm"]))
    lam = dict(zip(materials["name"], materials["lambda_mm"]))
    geo = ROOT.TGeoManager.Import(str(gdml))
    nav = geo.GetCurrentNavigator() or geo.AddNavigator()
    strip = lambda name: re.sub(r"0x[0-9a-f]+$", "", name)
    worst = []
    for eta, phi, scan_x0, scan_lam in zip(events["geantino_init_eta"], events["geantino_init_phi"],
                                           events["geantino_radiation_length_layers"],
                                           events["geantino_interaction_length_layers"]):
        theta = 2 * math.atan(math.exp(-eta))
        nav.InitTrack(0, 0, 0, math.sin(theta) * math.cos(phi), math.sin(theta) * math.sin(phi), math.cos(theta))
        traced_x0, traced_lam = np.zeros(len(scan_x0)), np.zeros(len(scan_x0))
        for _ in range(1000000):
            node = nav.GetCurrentNode()
            if node is None:
                break
            volume = strip(node.GetVolume().GetName())
            material = strip(node.GetVolume().GetMaterial().GetName())
            nav.FindNextBoundaryAndStep()
            step = nav.GetStep() * 10  # cm -> mm
            if volume != "EXP_HALL_LV":
                layer = layers.get(volume, iron_gap_index if volume[3:10] == "ironGap" else 0)
                traced_x0[layer] += step / x0[material]
                traced_lam[layer] += step / lam[material]
            if nav.IsOutside():
                break
        scan_x0, scan_lam = np.asarray(scan_x0), np.asarray(scan_lam)
        worst.append(max(np.max(np.abs(traced_x0 - scan_x0) / np.maximum(scan_x0, 1e-3)),
                         np.max(np.abs(traced_lam - scan_lam) / np.maximum(scan_lam, 1e-3))))
    return np.array(worst)


def check_validator(cocoa, scans):
    """util/validate_output.py knows what a material scan contains (#363)."""
    spec = importlib.util.spec_from_file_location("validate_output", cocoa / "util/validate_output.py")
    validate = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = validate   # dataclasses look up their module while it executes
    spec.loader.exec_module(validate)

    def failures(data, **columns):
        arrays = data.a
        for name, values in columns.items():
            arrays = ak.without_field(arrays, name) if values is None else ak.with_field(arrays, values, name)
        with contextlib.redirect_stdout(io.StringIO()):
            c = validate.run_checks(dataclasses.replace(data, a=arrays, keys=list(arrays.fields)))
        return c.failures + c.known

    for scan in scans:
        data = validate.load(str(scan / "events.root"))
        assert not failures(data), (scan, failures(data))
    a = data.a
    x0, lam = "geantino_radiation_length_layers", "geantino_interaction_length_layers"
    n_layers = len(a[x0][0])
    assert n_layers == 8, n_layers
    def changed(column, value):
        """The value in event 3 (of its layer 2)."""
        rows = ak.to_list(a[column])
        if isinstance(rows[3], list):
            rows[3][2] = value
        else:
            rows[3] = value
        return {column: ak.Array(rows)}
    zeros = ak.Array([[0.0] * n_layers] * len(a))
    assert not failures(data, **{x0: zeros, lam: zeros}), "ray without material rejected"
    for column in validate.MODE_COLUMNS["Detector_Geantino"]:
        assert failures(data, **{column: None}) == [f"columns of Detector_Geantino present (missing: {column})"], column
    for column in (x0, lam):
        for value in (-0.1, float("nan"), float("inf")):
            assert failures(data, **changed(column, value)) == [f"{column} finite and >= 0 (first at event 3, row 2)"], (column, value)
        assert failures(data, **{column: a[column][:, :-1]}) == [f"{column} has 8 values (first at event 0)"], column
        assert failures(data, **{column: a[column][:, 0]}) == [
            f"columns of Detector_Geantino have one value or one list per event (not: {column})"], column
    for column, limit, bad in (("geantino_init_eta", "10", 10.1), ("geantino_init_phi", "2 pi", 6.3)):
        for value in (bad, -bad, float("nan")):
            assert failures(data, **changed(column, value)) == [f"|{column}| <= {limit} (first at event 3)"], (column, value)
    print("PASS validator: accepts the scans and a ray without material, reports missing columns, "
          "invalid directions, layer counts and lengths (#363)", flush=True)


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-geantino-scan-"))
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))

    def run(name, config, macro_text, expected=0):
        folder = output / name
        folder.mkdir()
        for asset in ("tracking_configuration", "pflow_configuration", "macro"):
            (folder / asset).symlink_to(cocoa / asset, target_is_directory=True)
        config = copy.deepcopy(config)
        for system in ("ECAL", "HCAL"):
            config["Geometry_definition"]["Detector_granularity"]["Number_of_pixels_" + system] = [8, 8, 8]
        config["Output_file_path"] = str(folder / "unused.root")
        (folder / "config.json").write_text(json.dumps(config))
        (folder / "input.mac").write_text(macro_text)
        command = [str(executable), "-c", str(folder / "config.json"), "-m", str(folder / "input.mac"),
                   "-s", "3", "-o", str(folder / "events.root")]
        with (folder / "run.log").open("w") as log:
            result = subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT, timeout=600)
        if expected:
            text = (folder / "run.log").read_text(errors="replace")
            assert result.returncode == 1, f"{name}: exit {result.returncode}; see {folder}"
            assert "COCOA: fatal error" in text and "/generator/geantino/" in text, name
            assert "Event 0 starts" not in text, f"{name}: rejected only after events started"
            print(f"PASS {name}: rejected", flush=True)
            return None
        assert result.returncode == 0, f"{name}: exit {result.returncode}; see {folder}"
        return folder

    scan_macro = (f"/generator/select particleGun\n/generator/geantino/eta {ETA_RANGE[0]} {ETA_RANGE[1]}\n"
                  f"/generator/geantino/phi {PHI_RANGE[0]} {PHI_RANGE[1]}\n/run/beamOn {N_EVENTS}\n")
    physics_macro = (f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {cocoa / 'tests/fixtures/photon.hmc'}\n"
                     "/run/beamOn 1\n")
    scans = []
    for scan_name, physics_name in PAIRS:
        scan_config = load_config(cocoa / "config" / scan_name)
        physics_config = load_config(cocoa / "config" / physics_name)
        different = sorted(k for k in set(scan_config) | set(physics_config)
                           if k not in RUN_SETTINGS and k != "Geometry_definition"
                           and scan_config.get(k) != physics_config.get(k))
        assert not different, f"{scan_name} differs from {physics_name} in {different}"
        assert geometry(scan_config) == geometry(physics_config), f"{scan_name}: Geometry_definition differs"

        stem = scan_name.removesuffix(".json")
        scan = run(stem, scan_config, scan_macro)
        scans.append(scan)
        physics = run(stem + "_physics", physics_config, physics_macro)
        with uproot.open(scan / "events.root", handler=LOCAL) as f, uproot.open(physics / "events.root", handler=LOCAL) as g:
            assert f["RunInfo"]["geometry_fingerprint"].array(library="np")[0] == \
                g["RunInfo"]["geometry_fingerprint"].array(library="np")[0], f"{scan_name}: geometry differs"
            events = f["Out_Tree"].arrays(["geantino_init_eta", "geantino_init_phi"], library="np")
        eta, phi = events["geantino_init_eta"], events["geantino_init_phi"]
        assert len(eta) == N_EVENTS
        assert ETA_RANGE[0] <= eta.min() < -2 and 2 < eta.max() <= ETA_RANGE[1], (eta.min(), eta.max())
        assert PHI_RANGE[0] <= phi.min() < -2.8 and 2.8 < phi.max() <= PHI_RANGE[1], (phi.min(), phi.max())
        assert len(np.unique(eta)) == N_EVENTS, "eta not drawn per event"
        print(f"PASS {stem}: same geometry as {physics_name}; eta/phi cover the requested ranges", flush=True)

        layers, iron_gap = scan_layers(scan_config)
        worst = trace_closure(scan / "events.root", scan / "events.geometry.gdml", layers, iron_gap)
        assert np.median(worst) < 1e-5 and np.mean(worst > 1e-4) <= 0.01, \
            (np.median(worst), np.mean(worst > 1e-4), worst.max())
        print(f"PASS {stem}: X0/lambda per layer match a GDML ray trace along the recorded direction "
              f"(median {np.median(worst):.1e}, worst {worst.max():.1e})", flush=True)

    check_validator(cocoa, scans)

    base = load_config(cocoa / "config/config_geantino_scan.json")
    run("bad_eta_order", base, "/generator/select particleGun\n/generator/geantino/eta 2 1\n/run/beamOn 1\n", expected=1)
    run("bad_eta_large", base, "/generator/select particleGun\n/generator/geantino/eta -20 1\n/run/beamOn 1\n", expected=1)
    run("bad_phi_large", base, "/generator/select particleGun\n/generator/geantino/phi -7 1\n/run/beamOn 1\n", expected=1)
    run("bad_phi_text", base, "/generator/select particleGun\n/generator/geantino/phi abc 1\n/run/beamOn 1\n", expected=1)
    for name, command in (("bad_phi_unit", "phi 1 1 deg"), ("bad_phi_third_value", "phi 1 1 3"),
                          ("bad_eta_trailing_text", "eta 0.3 0.3 garbage"),
                          # #287: a trailing "!" was taken as the default of an optional parameter.
                          ("bad_phi_trailing_bang", "phi 1 1 !"), ("bad_eta_trailing_bang", "eta 0.3 0.3 !"),
                          ("bad_phi_bang_only", "phi !"), ("bad_eta_one_bound", "eta 0.3"),
                          # #287: |phi| <= 2 pi is exact; 6.283185308 passed the old 1e-9 tolerance.
                          ("bad_phi_above_2pi", "phi 6.283185308 6.283185308"),
                          ("bad_phi_below_minus_2pi", "phi -6.283185308 -6.283185308"),
                          ("bad_phi_just_above_2pi", "phi 0 6.2831853071795872"),
                          # One malformed token must not supply both bounds ("0.1.3" was 0.1 and .3).
                          *((f"bad_{axis}_token_{k}", f"{axis} {token}") for axis in ("eta", "phi")
                            for k, token in enumerate(("0+1", "0.1.3", "-1-0.1", "0.1 0.3x")))):
        run(name, base, f"/generator/select particleGun\n/generator/geantino/{command}\n/run/beamOn 1\n", expected=1)

    def fixed(name, config, eta_range, phi, n):
        folder = run(name, config, f"/generator/select particleGun\n/generator/geantino/eta {eta_range}\n"
                                   f"/generator/geantino/phi {phi} {phi}\n/run/beamOn {n}\n")
        with uproot.open(folder / "events.root", handler=LOCAL) as f:
            a = f["Out_Tree"].arrays(["geantino_init_eta", "geantino_init_phi", "geantino_radiation_length_layers",
                                      "geantino_interaction_length_layers"], library="np")
            info = f["RunInfo"].arrays(library="np")
        return a, info

    # #199: an inline comment after the bounds is allowed.
    a, _ = fixed("comment_after_bounds", base, "0.3 0.3 # fixed direction", 0.7, 1)
    assert a["geantino_init_eta"][0] == 0.3 and a["geantino_init_phi"][0] == 0.7
    print("PASS inline comment after the bounds accepted", flush=True)

    # #287: the phi bound is exactly 2 pi, both signs; values just inside pass.
    for name, phi in (("phi_plus_2pi", 2 * math.pi), ("phi_minus_2pi", -2 * math.pi),
                      ("phi_just_inside", 6.2831853071795)):
        a, _ = fixed(name, base, "0.3 0.3", repr(phi), 1)
        assert a["geantino_init_phi"][0] == phi, (name, a["geantino_init_phi"][0])
    print("PASS phi = +-2 pi and just inside accepted, stored exactly", flush=True)

    # #198: directions in double precision across a transition.
    a, _ = fixed("narrow_eta", base, "1.49999996 1.50000004", 0.7, 100)
    eta = a["geantino_init_eta"]
    assert eta.dtype == np.float64 and len(np.unique(eta)) == 100, (eta.dtype, len(np.unique(eta)))
    calo = np.array([x[1:].sum() for x in a["geantino_radiation_length_layers"]])
    order = np.argsort(eta)
    hit = calo[order] > 1.0
    assert 0 < hit.sum() < 100 and int(np.sum(hit[1:] != hit[:-1])) == 1, \
        "the calorimeter material must switch exactly once along the stored eta"
    switch = int(np.argmax(hit[1:] != hit[:-1]))
    for k in (switch, switch + 1):
        stored = float(eta[order][k])
        b, _ = fixed(f"replay_{k}", base, f"{stored!r} {stored!r}", 0.7, 1)
        assert b["geantino_init_eta"][0] == stored
        assert np.allclose(b["geantino_radiation_length_layers"][0], a["geantino_radiation_length_layers"][order[k]],
                           rtol=1e-6, atol=1e-9), f"replay of eta {stored!r} differs"
    print(f"PASS narrow eta: 100 distinct stored directions, one material switch at eta "
          f"{float(eta[order][switch]):.10f} / {float(eta[order][switch + 1]):.10f}, both rays replay", flush=True)

    # #200: calorimeter transport cuts do not truncate a geantino.
    reference, _ = fixed("cuts_none", base, "0.3 0.3", 0.7, 1)
    assert reference["geantino_radiation_length_layers"][0][1:].sum() > 50, "reference ray must cross the calorimeter"
    for name, change, counter in (("cuts_time", {"Calorimeter_time_cut_ns": 1}, "n_tracks_killed_time"),
                                  ("cuts_entry", {"Kill_particles_entering_calorimeter": True},
                                   "n_tracks_killed_calorimeter_entry")):
        config = copy.deepcopy(base)
        config["Geometry_definition"].update(change)
        a, info = fixed(name, config, "0.3 0.3", 0.7, 1)
        for column in ("geantino_radiation_length_layers", "geantino_interaction_length_layers"):
            assert np.allclose(a[column][0], reference[column][0], rtol=1e-6, atol=1e-9), (name, column)
        assert info[counter][0] == 0, (name, counter, info[counter][0])
        print(f"PASS {name}: X0 and lambda per layer unchanged, no geantino killed", flush=True)
    print("PASS: geantino scan", flush=True)


if __name__ == "__main__":
    main()

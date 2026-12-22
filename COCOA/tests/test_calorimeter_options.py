"""Full-executable regressions for the calorimeter geometry and transport options.

Run in the COCOA runtime: python COCOA/tests/test_calorimeter_options.py EXECUTABLE
Requires uproot, awkward and numpy. Retains artifacts in a temporary directory.

Checks:
- Geometry: a geantino scan (400 geantinos, |eta| < 3, the granularity of
  config_minbias.json) sees the same radiation and interaction lengths per
  calorimeter layer with one volume per cell (the default) and with one
  volume per eta ring (Calorimeter_cell_volumes = false).
- Transport cuts (with eta rings, to keep the test fast): a 20 GeV pi+ is
  simulated without cuts, with
  Calorimeter_neutron_ekin_cut_mev = 1 and Calorimeter_time_cut_ns = 500, and
  with Kill_particles_entering_calorimeter = true. The cuts act outside the
  tracker region only, so the primary's tracker truth and calorimeter-face
  columns are bit-identical; RunInfo records the settings and counts the
  killed tracks. With the calorimeter kill the calorimeter tables are empty
  (no noise either), and the pion ends outside the tracker with its
  calorimeter extrapolation at the entry point.
- Invalid values (negative cut, non-boolean switch) stop the run with status 1.
"""

import copy
import json
import math
from pathlib import Path
import resource
import subprocess
import sys
import tempfile

import awkward as ak
import numpy as np
import uproot

# uproot's default file source can stall in LCG_109 (#259); read local files directly.
LOCAL = uproot.source.file.MultithreadedFileSource

PION_MASS = 139.57039  # MeV
PRIMARY_COLUMNS = ["particle_x0_tracker", "particle_lambda_tracker", "particle_n_scatters_tracker",
                   "particle_calo_reached", "particle_calo_e",
                   "particle_calo_x", "particle_calo_y", "particle_calo_z"]


def write_hepmc(path):
    """One 20 GeV pi+ from the origin at eta 0.3, phi 0.7 (barrel calorimeter)."""
    p = 20000.0
    theta = 2.0 * math.atan(math.exp(-0.3))
    px, py, pz = p * math.sin(theta) * math.cos(0.7), p * math.sin(theta) * math.sin(0.7), p * math.cos(theta)
    energy = math.sqrt(p * p + PION_MASS * PION_MASS)
    path.write_text("HepMC::Version 2.06.11\nHepMC::IO_GenEvent-START_EVENT_LISTING\n"
                    "E 0 -1 -1.0 -1.0 -1.0 0 0 1 0 0 0 0\nU MEV MM\nV -1 0 0 0 0 0 0 1 0\n"
                    f"P 10001 211 {px:.10e} {py:.10e} {pz:.10e} {energy:.10e} {PION_MASS} 1 0 0 0 0\n"
                    "HepMC::IO_GenEvent-END_EVENT_LISTING\n")


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-calorimeter-options-"))
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    hepmc = output / "pion.hmc"
    write_hepmc(hepmc)

    def run(name, config_file, geometry, macro_text, expected=0, message=None):
        folder = output / name
        folder.mkdir()
        for asset in ("tracking_configuration", "pflow_configuration", "macro"):
            (folder / asset).symlink_to(cocoa / asset, target_is_directory=True)
        config = json.loads((cocoa / "config" / config_file).read_text())
        config["Geometry_definition"].update(geometry)
        config["Fiducial_cuts"]["pt_min_gev"] = 0.0
        config["Save_geometry_json"] = config["Save_geometry_gdml"] = False
        config["Output_file_path"] = str(folder / "unused.root")
        (folder / "config.json").write_text(json.dumps(config))
        macro = folder / "input.mac"
        macro.write_text(macro_text)
        command = [str(executable), "-c", str(folder / "config.json"), "-m", str(macro),
                   "-s", "3", "-o", str(folder / "events.root")]
        with (folder / "run.log").open("w") as log:
            result = subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT, timeout=900)
        log_text = (folder / "run.log").read_text(errors="replace")
        if expected:
            assert result.returncode == 1, f"{name}: exit {result.returncode}; see {folder}"
            assert "COCOA: fatal error" in log_text and message in log_text, f"{name}: see {folder}"
            print(f"PASS {name}: rejected", flush=True)
            return None
        assert result.returncode == 0, f"{name}: exit {result.returncode}; see {folder}"
        return folder / "events.root"

    # --- Geometry: eta rings and cell volumes hold the same material.
    scan = "/generator/select particleGun\n/generator/geantino/eta -3 3\n/generator/geantino/phi 0 6.283185307179586\n/run/beamOn 400\n"
    lengths = {}
    for name, cells in (("geantino_rings", False), ("geantino_cells", True)):
        path = run(name, "config_geantino_scan_minbias_geometry.json", {"Calorimeter_cell_volumes": cells}, scan)
        with uproot.open(path, handler=LOCAL) as f:
            tree = f["Out_Tree"].arrays(["geantino_init_eta", "geantino_radiation_length_layers",
                                         "geantino_interaction_length_layers"])
            assert f["RunInfo"]["calorimeter_cell_volumes"].array(library="np")[0] == int(cells)
        lengths[name] = {key: np.array(ak.to_list(tree[key])) for key in tree.fields}
    rings, cells = lengths["geantino_rings"], lengths["geantino_cells"]
    assert np.array_equal(rings["geantino_init_eta"], cells["geantino_init_eta"])
    for key in ("geantino_radiation_length_layers", "geantino_interaction_length_layers"):
        a, b = rings[key], cells[key]
        # The cells approximate the projective eta boundaries by planes, which
        # differ from the cones by at most 1 - cos(d_phi / 2) (1e-4 here).
        differing = (np.abs(a - b) > 1e-3 * np.maximum(np.abs(b), 1e-6)).any(axis=1).sum()
        assert differing <= 4, f"{key}: {differing} of {len(a)} geantinos differ"
        assert np.allclose(a.sum(axis=0), b.sum(axis=0), rtol=2e-3), (a.sum(axis=0), b.sum(axis=0))
    print("PASS geometry: cell volumes and eta rings give the same X0 and lambda per layer", flush=True)

    # --- Transport cuts.
    pion = f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {hepmc}\n/run/beamOn 1\n"
    results = {}
    for name, geometry in (("default", {}),
                           ("cuts", {"Calorimeter_neutron_ekin_cut_mev": 1, "Calorimeter_time_cut_ns": 500}),
                           ("tracker_only", {"Kill_particles_entering_calorimeter": True})):
        path = run(name, "config_minbias.json", {"Calorimeter_cell_volumes": False, **geometry}, pion)
        with uproot.open(path, handler=LOCAL) as f:
            info = {key: value[0] for key, value in f["RunInfo"].arrays(library="np").items()}
            event = f["Out_Tree"].arrays(PRIMARY_COLUMNS + ["cell_che", "cell_nue", "cell_e", "topo_e",
                                                            "particle_end_in_tracker", "particle_eta_extrap_calo"])
        results[name] = (info, event)

    default_info, default_event = results["default"]
    assert default_info["calorimeter_cell_volumes"] == 0
    for key in ("n_tracks_killed_neutron_ekin", "n_tracks_killed_time", "n_tracks_killed_calorimeter_entry"):
        assert default_info[key] == 0, (key, default_info[key])
    assert ak.sum(default_event.cell_che + default_event.cell_nue) > 0
    assert default_event.particle_calo_reached[0][0] == 1, "premise: with seed 3 the pion reaches the calorimeter"

    for name in ("cuts", "tracker_only"):
        info, event = results[name]
        for column in PRIMARY_COLUMNS:
            same = ak.to_list(event[column]) == ak.to_list(default_event[column])
            assert same, f"{name}: {column} differs from the default run"
    info, event = results["cuts"]
    assert info["calorimeter_neutron_ekin_cut_mev"] == 1 and info["calorimeter_time_cut_ns"] == 500, info
    assert info["n_tracks_killed_neutron_ekin"] > 0 and info["killed_neutron_ekin_ekin_mev"] > 0, info
    assert info["n_tracks_killed_calorimeter_entry"] == 0, info
    print(f"PASS cuts: {info['n_tracks_killed_neutron_ekin']} slow neutrons and "
          f"{info['n_tracks_killed_time']} late tracks killed, primary truth unchanged", flush=True)
    info, event = results["tracker_only"]
    assert info["kill_particles_entering_calorimeter"] == 1, info
    assert info["n_tracks_killed_calorimeter_entry"] >= 1, info
    assert ak.sum(event.cell_che + event.cell_nue) == 0, "no deposit in the calorimeter"
    assert ak.sum(ak.num(event.cell_e)) == 0 and ak.sum(ak.num(event.topo_e)) == 0, "no noise cells or clusters"
    # The pion ends at the calorimeter face, outside the tracker, like in the
    # default run; its calorimeter extrapolation is the entry point.
    assert ak.to_list(event.particle_end_in_tracker) == ak.to_list(default_event.particle_end_in_tracker) == [[0]]
    face = (event.particle_calo_x[0][0], event.particle_calo_y[0][0], event.particle_calo_z[0][0])
    face_eta = math.asinh(face[2] / math.hypot(face[0], face[1]))
    assert abs(event.particle_eta_extrap_calo[0][0] - face_eta) < 1e-5, (event.particle_eta_extrap_calo[0][0], face_eta)
    print(f"PASS tracker_only: {info['n_tracks_killed_calorimeter_entry']} particles killed at the "
          "calorimeter face, calorimeter-face truth unchanged, end state and calorimeter extrapolation at the "
          "face, no cells or clusters", flush=True)

    # --- Invalid values.
    run("negative_cut", "config_minbias.json", {"Calorimeter_time_cut_ns": -5}, pion,
        expected=1, message="Calorimeter_time_cut_ns")
    run("string_cut", "config_minbias.json", {"Calorimeter_neutron_ekin_cut_mev": "1 MeV"}, pion,
        expected=1, message="Calorimeter_neutron_ekin_cut_mev")
    run("not_boolean", "config_minbias.json", {"Calorimeter_cell_volumes": "yes"}, pion,
        expected=1, message="Calorimeter_cell_volumes")
    print("PASS: calorimeter options", flush=True)


if __name__ == "__main__":
    main()

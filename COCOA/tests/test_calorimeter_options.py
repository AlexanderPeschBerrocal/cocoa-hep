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
- Tracks that start inside the calorimeter (issue #222), with
  Kill_particles_entering_calorimeter: ten 100 keV neutrons and a muon that
  start on the inner face of the barrel ECAL and move outwards are stopped
  where they start and counted in n_tracks_killed_calorimeter_start. A muon
  from the origin, and one from the same face that moves inwards and crosses
  the tracker, are counted in n_tracks_killed_calorimeter_entry. There is no
  deposit. (Vertices beyond the face are outside the tracker region, where
  the generator interface accepts no particle without an ancestor inside.)
- Thresholds are recorded as applied (issue #223): 1e-50, 1e40 and ordinary
  values of the calorimeter, fiducial and truth-record thresholds.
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


def write_particles(path, events):
    """One particle (pdg, p, mass, vertex) per event, MeV and mm."""
    with path.open("w") as f:
        f.write("HepMC::Version 2.06.11\nHepMC::IO_GenEvent-START_EVENT_LISTING\n")
        for i, (pdg, p, mass, (x, y, z)) in enumerate(events):
            energy = math.sqrt(sum(c * c for c in p) + mass * mass)
            f.write(f"E {i} -1 -1.0 -1.0 -1.0 0 0 1 0 0 0 0\nU MEV MM\nV -1 0 {x} {y} {z} 0 0 1 0\n"
                    f"P 10001 {pdg} {p[0]:.16e} {p[1]:.16e} {p[2]:.16e} {energy:.16e} {mass} 1 0 0 0 0\n")
        f.write("HepMC::IO_GenEvent-END_EVENT_LISTING\n")


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-calorimeter-options-"))
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    hepmc = output / "pion.hmc"
    write_hepmc(hepmc)

    def run(name, config_file, geometry, macro_text, expected=0, message=None, sections=None):
        folder = output / name
        folder.mkdir()
        for asset in ("tracking_configuration", "pflow_configuration", "macro"):
            (folder / asset).symlink_to(cocoa / asset, target_is_directory=True)
        config = json.loads((cocoa / "config" / config_file).read_text())
        config["Geometry_definition"].update(geometry)
        config["Fiducial_cuts"]["pt_min_gev"] = 0.0
        for section, values in (sections or {}).items():
            config[section].update(values)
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

    # --- Tracks that start inside the calorimeter (issue #222).
    small = {"Calorimeter_cell_volumes": False, "SamplingFraction_ECAL": 1.0, "SamplingFraction_HCAL": 1.0}
    neutron = (2112, (13.708504079730947, 0, 0), 939.56542052, (1500, 0, 100))
    muon = lambda px, x, z: (13, (px, 300, 1000), 105.6583755, (x, 0, z))
    starting = [neutron] * 10 + [muon(4000, 1500, 100)]
    events = starting + [muon(4000, 0, 0), muon(-4000, 1500, 100)]
    starts = output / "starts.hmc"
    write_particles(starts, events)
    path = run("starts_in_calorimeter", "config_minbias.json", {**small, "Kill_particles_entering_calorimeter": True},
               f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {starts}\n/run/beamOn {len(events)}\n",
               sections={"Fiducial_cuts": {"eta_max": 4.0}})
    with uproot.open(path, handler=LOCAL) as f:
        info = {key: value[0] for key, value in f["RunInfo"].arrays(library="np").items()}
        volumes = f["Volumes"]["name"].array(library="np")
        a = f["Out_Tree"].arrays(filter_name=["particle_*", "cell_e", "topo_e"])
    assert info["n_tracks_killed_calorimeter_start"] == 11, info
    # The muons from the origin and inwards from the face; more only for secondaries.
    assert info["n_tracks_killed_calorimeter_entry"] >= 2, info
    muon_ekin = math.sqrt(4000**2 + 300**2 + 1000**2 + 105.6583755**2) - 105.6583755
    assert abs(info["killed_calorimeter_start_ekin_mev"] - (muon_ekin + 10 * 0.1)) < 1e-2, info
    assert ak.sum(ak.num(a.cell_e)) == 0 and ak.sum(ak.num(a.topo_e)) == 0, "deposits of stopped tracks"
    for event, (pdg, p, mass, vertex) in enumerate(starting):
        row = {column: a[column][event][0] for column in a.fields if column.startswith("particle_")}
        assert (row["particle_calo_reached"], row["particle_end_in_tracker"], row["particle_track_length"],
                row["particle_end_process_type"], row["particle_end_process_subtype"]) == (0, 0, 0, -1, -1), row
        assert all(abs(row[f"particle_end_{axis}"] - v) < 1e-3 for axis, v in zip("xyz", vertex)), row
        assert all(abs(row[f"particle_end_p{axis}"] - v) < 1e-2 for axis, v in zip("xyz", p)), row
        assert abs(row["particle_end_e"] - math.sqrt(sum(c * c for c in p) + mass**2)) < 1e-2, row
        assert volumes[row["particle_end_volume_idx"]].startswith("ECAL"), row
        assert abs(row["particle_eta_extrap_calo"] - math.asinh(vertex[2] / math.hypot(*vertex[:2]))) < 1e-5, row
    for event, length in ((len(starting), 1500), (len(starting) + 1, 2900)):
        last = a[event]
        assert last.particle_calo_reached[0] == 1 and last.particle_end_process_type[0] == 1, last.tolist()
        assert last.particle_track_length[0] > length, last.tolist()
    print("PASS starts_in_calorimeter: 11 tracks stopped where they start, 2 muons killed on entry, no deposits", flush=True)

    # The summed energy of the run does not overflow (a float holds 3.4e38).
    huge = output / "huge.hmc"
    write_particles(huge, [(22, (2e38, 0, 0), 0.0, (1500, 0, 100))] * 2)
    path = run("starts_in_calorimeter_huge", "config_minbias.json",
               {**small, "Kill_particles_entering_calorimeter": True},
               f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {huge}\n/run/beamOn 2\n")
    with uproot.open(path, handler=LOCAL) as f:
        info = {key: value[0] for key, value in f["RunInfo"].arrays(library="np").items()}
    assert info["n_tracks_killed_calorimeter_start"] == 2, info
    assert abs(info["killed_calorimeter_start_ekin_mev"] / 4e38 - 1) < 1e-9, info
    for field in ("field_length", "step_limit", "neutron_ekin", "time", "calorimeter_entry", "calorimeter_start"):
        assert info[f"killed_{field}_ekin_mev"].dtype == np.float64, field
    print("PASS starts_in_calorimeter_huge: 4e38 MeV summed in double precision", flush=True)

    # --- Thresholds are recorded as applied (issue #223).
    muons = output / "muons.hmc"
    write_particles(muons, [muon(4000, 0, 0)])
    macro = f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {muons}\n/run/beamOn 1\n"
    for name, value, n_primaries in (("tiny", 1e-50, 1), ("huge", 1e40, 0), ("ordinary", 0.1, 1), ("off", 0.0, 1)):
        path = run(f"thresholds_{name}", "config_minbias.json",
                   {**small, "Calorimeter_neutron_ekin_cut_mev": value, "Calorimeter_time_cut_ns": value}, macro,
                   sections={"Fiducial_cuts": {"pt_min_gev": value, "e_min_gev": value, "eta_max": 4.0},
                             "Truth_record": {"Conversion_secondary_photon_e_min_mev": value,
                                              "Nuclear_secondary_hadron_ekin_min_mev": value,
                                              "Nuclear_daughter_ekin_min_mev": value}})
        with uproot.open(path, handler=LOCAL) as f:
            info = {key: array[0] for key, array in f["RunInfo"].arrays(library="np").items()}
            n = int(ak.num(f["Out_Tree"]["particle_e"].array())[0])
        for field in ("calorimeter_neutron_ekin_cut_mev", "calorimeter_time_cut_ns", "fiducial_pt_min_gev",
                      "fiducial_e_min_gev", "truth_record_conversion_secondary_photon_e_min_mev",
                      "truth_record_nuclear_secondary_hadron_ekin_min_mev", "truth_record_nuclear_daughter_ekin_min_mev"):
            assert info[field] == value and info[field].dtype == np.float64, (name, field, info[field])
        assert info["fiducial_eta_max"] == 4.0 and info["fiducial_dr_cut"] == -1.0, info
        assert n == n_primaries, (name, n)
        assert (info["n_tracks_killed_time"] > 0) == (name in ("tiny", "ordinary")), (name, info["n_tracks_killed_time"])
    print("PASS thresholds: 1e-50, 1e40, 0.1 and 0 recorded in double precision as applied", flush=True)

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

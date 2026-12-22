"""Full-executable regressions for the truth record (conv_*, nucl_*, particle_x0_tracker).

Run in the COCOA runtime: python COCOA/tests/test_truth_record.py EXECUTABLE
Requires uproot, awkward and numpy. Retains artifacts in a temporary directory.

Checks:
- conversion legs leaving through the |eta| > max_eta_endcap opening into the hall
  are not flagged as having reached the calorimeter, while legs in the endcap
  acceptance are;
- no nuclear vertex without daughters (inelastic steps that leave the hadron
  untouched are not recorded);
- primary electrons inside the calorimeter acceptance reach it with
  0 < particle_calo_e <= particle_e, those beyond |eta| > max_eta_endcap do not
  (particle_calo_*, NaN when not reached);
- util/validate_output.py passes, including its link and acceptance invariants.
"""

import copy
import json
import math
from pathlib import Path
import random
import resource
import subprocess
import sys
import tempfile

import awkward as ak
import numpy as np
import uproot

# uproot's default file source can stall in LCG_109 (#259); read local files directly.
LOCAL = uproot.source.file.MultithreadedFileSource


def write_hepmc(path, pdg, energy, windows, n_events, n_per_event, seed):
    """HepMC2 events with n_per_event particles from the origin, directions uniform in (phi, eta) windows."""
    rng = random.Random(seed)
    mass = {22: 0.0, 11: 0.51099895, 2212: 938.272088}[pdg]
    momentum = math.sqrt(energy * energy - mass * mass)
    with open(path, "w") as f:
        f.write("HepMC::Version 2.06.11\nHepMC::IO_GenEvent-START_EVENT_LISTING\n")
        for event in range(n_events):
            f.write(f"E {event} -1 -1.0 -1.0 -1.0 0 0 1 0 0 0 0\nU MEV MM\nV -1 0 0 0 0 0 0 {n_per_event} 0\n")
            for k in range(n_per_event):
                eta_lo, eta_hi = windows[k % len(windows)]
                eta = rng.uniform(eta_lo, eta_hi)
                phi = rng.uniform(0.0, 2.0 * math.pi)
                theta = 2.0 * math.atan(math.exp(-eta))
                px = momentum * math.sin(theta) * math.cos(phi)
                py = momentum * math.sin(theta) * math.sin(phi)
                pz = momentum * math.cos(theta)
                f.write(f"P {10001 + k} {pdg} {px:.10e} {py:.10e} {pz:.10e} {energy:.10e} {mass} 1 0 0 0 0\n")
        f.write("HepMC::IO_GenEvent-END_EVENT_LISTING\n")


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-truth-record-"))
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))

    base = json.loads((cocoa / "config/config_minbias.json").read_text())
    geometry = base["Geometry_definition"]
    for system in ("ECAL", "HCAL"):
        geometry["Detector_granularity"]["Number_of_pixels_" + system] = [8, 8, 8]
    geometry["Use_detailed_tracker_material"] = True
    # Without the ID-support iron, endcap conversion legs reach the calorimeter
    # with most of their energy, so "reached" and "escaped" are cleanly separated.
    geometry["Use_ID_support"] = False
    base["Fiducial_cuts"]["eta_max"] = 4.0
    base["Fiducial_cuts"]["pt_min_gev"] = 0.0

    def run(name, hepmc, n_events, seed):
        folder = output / name
        folder.mkdir()
        for asset in ("tracking_configuration", "pflow_configuration", "macro"):
            (folder / asset).symlink_to(cocoa / asset, target_is_directory=True)
        config = copy.deepcopy(base)
        config["Output_file_path"] = str(folder / "unused.root")
        (folder / "config.json").write_text(json.dumps(config))
        macro = folder / "input.mac"
        macro.write_text(f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {hepmc}\n/run/beamOn {n_events}\n")
        command = [str(executable), "-c", str(folder / "config.json"), "-m", str(macro),
                   "-s", str(seed), "-o", str(folder / "events.root")]
        with (folder / "run.log").open("w") as log:
            result = subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT, timeout=1200)
        assert result.returncode == 0, f"{name}: exit {result.returncode}; see {folder}"
        with (folder / "validation.log").open("w") as log:
            subprocess.run([sys.executable, str(cocoa / "util/validate_output.py"), str(folder / "events.root")],
                           stdout=log, stderr=subprocess.STDOUT, check=True, timeout=300)
        print(f"PASS {name}: output validated", flush=True)
        return uproot.open(folder / "events.root", handler=LOCAL)

    # --- Conversion legs at the edge of the calorimeter acceptance -------------
    photons = output / "photons.hmc"
    # Forward photons beyond the calorimeter reach and endcap photons inside it.
    write_hepmc(photons, 22, 10000.0, [(3.1, 3.6), (-3.6, -3.1), (2.0, 2.7), (-2.7, -2.0)], 60, 8, 11)
    f = run("photons", photons, 60, 21)
    eta_max = float(geometry["Max_eta_of_endcap_region"])
    a = f["Out_Tree"].arrays(["conv_el_px", "conv_el_py", "conv_el_pz", "conv_el_e", "conv_el_calo_reached",
                              "conv_el_vtx_idx", "conv_vtx_in_particle_idx"])
    primary_leg = a["conv_vtx_in_particle_idx"][a["conv_el_vtx_idx"]] >= 0
    pt = np.hypot(a["conv_el_px"], a["conv_el_py"])
    eta = np.arcsinh(a["conv_el_pz"] / pt)
    energetic = a["conv_el_e"] > 1000.0
    forward = primary_leg & energetic & (abs(eta) > eta_max + 0.15)
    endcap = primary_leg & energetic & (abs(eta) > 2.1) & (abs(eta) < 2.6)
    n_forward, n_endcap = int(ak.sum(forward)), int(ak.sum(endcap))
    assert n_forward >= 20 and n_endcap >= 20, f"too few legs to test (forward {n_forward}, endcap {n_endcap})"
    reached_forward = int(ak.sum(a["conv_el_calo_reached"][forward]))
    reached_endcap = float(ak.mean(a["conv_el_calo_reached"][endcap]))
    assert reached_forward == 0, f"{reached_forward} of {n_forward} legs beyond |eta| = {eta_max} flagged as reaching the calorimeter"
    assert reached_endcap > 0.9, f"only {reached_endcap:.2f} of endcap legs reach the calorimeter"
    print(f"PASS calo_reached: 0 of {n_forward} forward legs, {reached_endcap:.2f} of {n_endcap} endcap legs", flush=True)
    recorded = f["RunInfo"].keys()
    assert "calorimeter_max_abs_eta" in recorded, "RunInfo.calorimeter_max_abs_eta missing"
    assert abs(float(f["RunInfo"]["calorimeter_max_abs_eta"].array(library="np")[0]) - eta_max) < 1e-6
    print("PASS RunInfo.calorimeter_max_abs_eta", flush=True)

    # --- Nuclear vertices -------------------------------------------------------
    protons = output / "protons.hmc"
    write_hepmc(protons, 2212, 10000.0, [(-2.5, 2.5)], 150, 10, 12)
    f = run("protons", protons, 150, 22)
    n_dau = f["Out_Tree"]["nucl_vtx_n_dau_total"].array()
    n_vertices = int(ak.sum(ak.num(n_dau)))
    assert n_vertices >= 50, f"too few nuclear vertices ({n_vertices})"
    assert int(ak.sum(n_dau == 0)) == 0, "nuclear vertex without daughters recorded"
    print(f"PASS nuclear vertices: {n_vertices} vertices, none without daughters", flush=True)

    # --- Primary electrons at the calorimeter face (particle_calo_*, #118) ----
    electrons = output / "electrons.hmc"
    # Barrel and endcap electrons inside the calorimeter reach, forward ones beyond it.
    write_hepmc(electrons, 11, 10000.0, [(0.2, 0.4), (-0.4, -0.2), (2.0, 2.5), (3.1, 3.6), (-3.6, -3.1)], 60, 5, 13)
    f = run("electrons", electrons, 60, 23)
    a = f["Out_Tree"].arrays(["particle_pdgid", "particle_eta", "particle_e", "particle_calo_reached",
                              "particle_calo_e", "particle_calo_x", "particle_calo_y", "particle_calo_z"])
    electron = a["particle_pdgid"] == 11
    inside = electron & (abs(a["particle_eta"]) < 2.6)
    beyond = electron & (abs(a["particle_eta"]) > eta_max + 0.05)
    n_inside, n_beyond = int(ak.sum(inside)), int(ak.sum(beyond))
    assert n_inside >= 150 and n_beyond >= 100, (n_inside, n_beyond)
    reached = a["particle_calo_reached"][inside] == 1
    fraction = float(ak.mean(reached))
    assert fraction > 0.95, f"only {fraction:.3f} of electrons inside the acceptance reach the calorimeter"
    e, calo_e = a["particle_e"][inside][reached], a["particle_calo_e"][inside][reached]
    assert ak.all((calo_e > 0) & (calo_e <= e * (1 + 1e-6))), "particle_calo_e outside (0, particle_e]"
    ratio = ak.to_numpy(ak.flatten(calo_e / e))
    assert 0.5 < np.median(ratio) < 1.0, np.median(ratio)
    assert int(ak.sum(a["particle_calo_reached"][beyond])) == 0, "electrons beyond the calorimeter reach flagged as reaching it"
    assert ak.all(np.isnan(a["particle_calo_e"][beyond])), "particle_calo_e not NaN for electrons that did not reach"
    print(f"PASS particle_calo_*: {fraction:.3f} of {n_inside} electrons inside the acceptance reach the calorimeter "
          f"(median calo_e/e {np.median(ratio):.3f}), 0 of {n_beyond} beyond |eta| = {eta_max}", flush=True)


if __name__ == "__main__":
    main()

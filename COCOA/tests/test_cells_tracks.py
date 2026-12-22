"""Regressions for calorimeter-edge binning, smeared-track charge and the Phoenix helix (issues #103, #101, #88).

Run in the COCOA runtime: python COCOA/tests/test_cells_tracks.py EXECUTABLE
Requires uproot, awkward and numpy (and pandas, matplotlib, tqdm for the
Phoenix module, as in the LCG view). Retains artifacts in a temporary directory.

#103: twenty 50 GeV positrons and pi+ at 2.86 < |eta| < 3 with
config_default.json shower across the |eta| = 3 edge of the endcap. Every
deposit in a calorimeter cell volume is stored in a cell:
RunInfo.n_calo_deposits_outside_cells is 0 (before the fix this sample lost
246 deposits, 0.96 GeV, through acos rounding and the bin index at eta = +3).

#101: 32 mu- and 32 mu+ with pT = 500 GeV at eta = 2.2 in
PFlow_debug_E_p_template mode (smeared tracks, unusable ones kept). Smearing
flips the sign of q/p for some of them and puts others close to q/p = 0.
Relative to the measured phi at the perigee, the extrapolated track at the
last calorimeter layer bends one way for q/p > 0 and the other way for
q/p < 0, whatever the truth charge: the helix follows the measured charge, and
all layer coordinates are finite. Tracks with p > 50 TeV are nearly straight
(their bend is below the smeared-d0 offset) and are not compared. Before the fix the tracks bent according to
the truth charge and the flipped ones had a negative momentum.
Below the first edge of the resolution tables (100 MeV), 16 pi+/pi- with
pT = 60 MeV in a 0.1 T field (so that they reach the calorimeter) get smeared
parameters (before: sigma = 0, the truth values).

#88: TrackHelix keeps z0, and for a vertex with x != y the fallback perigee
circle passes through the vertex (it used the vertex x for the centre's y).
"""

import importlib.util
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


def write_hepmc(path, events):
    """events: lists of (pdg, pT MeV, mass MeV, eta, phi)."""
    lines = ["HepMC::Version 2.06.11", "HepMC::IO_GenEvent-START_EVENT_LISTING"]
    for i, particles in enumerate(events):
        lines += [f"E {i} -1 -1 -1 -1 0 0 1 0 0 0 0", "U MEV MM", f"V -1 0 0 0 0 0 0 {len(particles)} 0"]
        for k, (pdg, pt, mass, eta, phi) in enumerate(particles):
            pz = pt * math.sinh(eta)
            energy = math.sqrt(pt * pt + pz * pz + mass * mass)
            lines.append(f"P {10001 + k} {pdg} {pt * math.cos(phi):.17g} {pt * math.sin(phi):.17g} {pz:.17g} "
                         f"{energy:.17g} {mass} 1 0 0 0 0")
    lines.append("HepMC::IO_GenEvent-END_EVENT_LISTING")
    Path(path).write_text("\n".join(lines) + "\n")


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-cells-tracks-"))
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    base = json.loads(re.sub(r"^\s*//.*$", "", (cocoa / "config/config_default.json").read_text(), flags=re.M))
    base["Save_truth_particle_graph"] = False

    def simulate(name, config, events, seed):
        folder = output / name
        folder.mkdir()
        for asset in ("tracking_configuration", "pflow_configuration"):
            (folder / asset).symlink_to(cocoa / asset, target_is_directory=True)
        (folder / "config.json").write_text(json.dumps(config))
        write_hepmc(folder / "events.hmc", events)
        (folder / "input.mac").write_text(f"/generator/select hepmcAscii\n/generator/hepmcAscii/open "
                                          f"{folder / 'events.hmc'}\n/run/beamOn {len(events)}\n")
        with (folder / "run.log").open("w") as log:
            result = subprocess.run([str(executable), "-c", "config.json", "-m", "input.mac", "-s", str(seed),
                                     "-o", "events.root"], cwd=folder, stdout=log, stderr=subprocess.STDOUT,
                                    timeout=1800)
        assert result.returncode == 0, f"{name}: exit {result.returncode}; see {folder}"
        return uproot.open(folder / "events.root", handler=LOCAL)

    # ---- #103 -----------------------------------------------------------------
    events = []
    for i in range(20):
        eta = (2.86 + 0.007 * i) * (1 if i % 2 else -1)
        pdg, mass = (-11, 0.511) if i % 4 < 2 else (211, 139.57039)
        events.append([(pdg, 50000.0 / math.cosh(eta), mass, eta, 0.3 * i)])
    run_info = simulate("endcap_edge", base, events, 103)["RunInfo"].arrays(library="np")
    lost, energy = int(run_info["n_calo_deposits_outside_cells"][0]), float(run_info["calo_deposits_outside_cells_mev"][0])
    assert lost == 0 and energy == 0, f"{lost} calorimeter deposits ({energy:.1f} MeV) outside every cell"
    print("PASS #103: all deposits of 20 showers at the |eta| = 3 edge are stored in cells", flush=True)

    # ---- #101 -----------------------------------------------------------------
    config = dict(base, Type_of_running="PFlow_debug_E_p_template", Skip_unuseable_tracks=False)
    muons = [[(13 if i % 2 else -13, 500000.0, 105.6583755, 2.2, 0.4)] for i in range(64)]
    f = simulate("smeared_tracks", config, muons, 13447)
    a = f["Out_Tree"].arrays(["track_qoverp", "track_phi", "track_pdgid", "track_x_layer_5", "track_y_layer_5"])
    qoverp = ak.to_numpy(ak.flatten(a["track_qoverp"]))
    truth_charge = -np.sign(ak.to_numpy(ak.flatten(a["track_pdgid"])))  # mu- is 13
    x5, y5 = ak.to_numpy(ak.flatten(a["track_x_layer_5"])), ak.to_numpy(ak.flatten(a["track_y_layer_5"]))
    assert len(qoverp) == 64, f"expected 64 tracks, got {len(qoverp)}"
    assert np.all(np.isfinite(x5)) and np.all(np.isfinite(y5)), "non-finite extrapolated track coordinates"
    bend = np.sign(np.angle(np.exp(1j * (np.arctan2(y5, x5) - ak.to_numpy(ak.flatten(a["track_phi"]))))))
    # For |q/p| < 2e-8 / MeV (p > 50 TeV) the bending angle at the last layer
    # (< 1e-4 rad) can be smaller than the offset from the smeared d0
    # (|d0| / r ~ 2e-5 rad): its sign does not measure the charge.
    curved = np.abs(qoverp) >= 2e-8
    for q in (-1, 1):
        positive = bend[curved & (truth_charge == q) & (qoverp > 0)]
        negative = bend[curved & (truth_charge == q) & (qoverp < 0)]
        assert len(positive) and len(negative), \
            f"truth charge {q:+d}: need both signs of q/p (q/p > 0: {len(positive)}, < 0: {len(negative)})"
        assert len(set(positive)) == 1 and len(set(negative)) == 1 and positive[0] == -negative[0], \
            f"truth charge {q:+d}: bending does not follow q/p: {positive.tolist()} / {negative.tolist()}"
    assert len(set(bend[curved & (qoverp > 0)])) == 1, "mu+ and mu- tracks with q/p > 0 bend differently"
    flipped = int(np.sum(np.sign(qoverp) != truth_charge))
    print(f"PASS #101: smeared mu+/mu- tracks bend with the sign of q/p ({flipped} of 64 flipped, "
          f"{int(np.sum(~curved))} nearly straight with p > 50 TeV not compared), coordinates finite", flush=True)

    # 0.1 T: a 60 MeV track (radius 2 m) reaches the calorimeter and gets helix
    # parameters; in 3.8 T it would curl up and only get the -1e7 placeholders.
    low = dict(config, Fiducial_cuts=dict(base["Fiducial_cuts"], pt_min_gev=0.0),
               Geometry_definition=dict(base["Geometry_definition"], Magnetic_field=0.1))
    pions = [[(211 if i % 2 else -211, 60.0, 139.57039, 0.5, 0.2 * i)] for i in range(16)]
    a = simulate("low_pt_tracks", low, pions, 101)["Out_Tree"].arrays(["track_qoverp", "track_pdgid"])
    qoverp = ak.to_numpy(ak.flatten(a["track_qoverp"])).astype(float)
    truth = np.sign(ak.to_numpy(ak.flatten(a["track_pdgid"]))) / (60.0 * math.cosh(0.5))
    assert len(qoverp) == 16, f"expected 16 low-pT tracks, got {len(qoverp)}"
    assert np.all(np.abs(qoverp) < 1), f"low-pT tracks without helix parameters: {qoverp.tolist()}"
    unsmeared = int(np.sum(np.abs(qoverp / truth - 1) < 1e-6))
    assert unsmeared == 0, f"{unsmeared} of 16 tracks with pT = 60 MeV are not smeared (sigma = 0)"
    print("PASS #101: all 16 tracks below the first resolution bin (pT = 60 MeV) are smeared", flush=True)

    # ---- #88 ------------------------------------------------------------------
    spec = importlib.util.spec_from_file_location("dump_phoenix_eventdata",
                                                  cocoa / "phoenix/event/dump_phoenix_eventdata.py")
    phoenix = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(phoenix)
    vertex = (30.0, -50.0, 20.0)
    helix = phoenix.TrackHelix(2.0, 100.0, 1.0, 0.3, 1e-4, vertex)
    assert (helix.d0, helix.z0) == (2.0, 100.0), (helix.d0, helix.z0)
    helix = phoenix.TrackHelix(-10000000, -10000000, 1.0, 0.3, 1e-4, vertex)
    # Centre of the circle through the vertex with direction phi0 (independent of TrackHelix).
    x0 = vertex[0] + helix.q * helix.rho * math.sin(helix.phi0)
    y0 = vertex[1] - helix.q * helix.rho * math.cos(helix.phi0)
    assert math.isclose(abs(helix.d0), abs(math.hypot(x0, y0) - helix.rho), rel_tol=1e-12), (helix.d0, x0, y0)
    print(f"PASS #88: TrackHelix keeps z0; fallback d0 = {helix.d0:.3f} mm from the circle through the vertex",
          flush=True)
    print("PASS: cells and tracks", flush=True)


if __name__ == "__main__":
    main()

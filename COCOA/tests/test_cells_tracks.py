"""Regressions for calorimeter-edge binning, smeared-track charge and the Phoenix helix (issues #103, #101, #88).

Run in the COCOA runtime: python COCOA/tests/test_cells_tracks.py EXECUTABLE
Requires uproot, awkward and numpy (and pandas, matplotlib, tqdm for the
Phoenix module, as in the LCG view). Retains artifacts in a temporary directory.

#103: twenty 50 GeV positrons and pi+ at 2.86 < |eta| < 3 with
config_default.json shower across the |eta| = 3 edge of the endcap. Every
deposit in a calorimeter cell volume is stored in a cell:
RunInfo.n_calo_deposits_outside_cells is 0 (before the fix this sample lost
246 deposits, 0.96 GeV, through acos rounding and the bin index at eta = +3).

#101: 32 mu- with pT = 500 GeV at eta = 2.2 in PFlow_debug_E_p_template mode
(smeared tracks, unusable ones kept). Smearing flips the sign of q/p for some
of them. Relative to the measured phi at the perigee, the extrapolated track
at the last calorimeter layer bends one way for q/p > 0 and the other way for
q/p < 0: the helix follows the measured charge. Before the fix all tracks bent
the same way (truth charge) and the flipped tracks had a negative momentum.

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
        return uproot.open(folder / "events.root")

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
    f = simulate("smeared_tracks", config, [[(13, 500000.0, 105.6583755, 2.2, 0.4)] for _ in range(32)], 13447)
    a = f["Out_Tree"].arrays(["track_qoverp", "track_phi", "track_x_layer_5", "track_y_layer_5"])
    qoverp = ak.to_numpy(ak.flatten(a["track_qoverp"]))
    bend = np.sign(np.arctan2(ak.to_numpy(ak.flatten(a["track_y_layer_5"])), ak.to_numpy(ak.flatten(a["track_x_layer_5"])))
                   - ak.to_numpy(ak.flatten(a["track_phi"])))
    flipped, kept = bend[qoverp > 0], bend[qoverp < 0]
    assert len(flipped) and len(kept), f"need both signs of q/p (q/p > 0: {len(flipped)}, < 0: {len(kept)})"
    assert len(set(flipped)) == 1 and len(set(kept)) == 1 and flipped[0] == -kept[0], \
        f"bending does not follow q/p: {flipped.tolist()} for q/p > 0, {kept.tolist()} for q/p < 0"
    print(f"PASS #101: {len(flipped)} of {len(qoverp)} smeared mu- tracks have q/p > 0 and bend the other way",
          flush=True)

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

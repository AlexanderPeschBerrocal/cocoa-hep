"""Full-executable regressions for per-event output buffers (issues #8, #26).

Run in the COCOA runtime: python COCOA/tests/test_output_buffers.py EXECUTABLE
Requires uproot, awkward and numpy. Retains artifacts in a temporary directory.

#8: six events alternate a 10 GeV pi+ (one track) and a 10 GeV photon (no
track) at eta 0.4 with config_default.json. In every event each of the
track_{x,y,z}_layer_* branches has one entry per track row; in an event
without tracks they are empty. Before the fix they repeated the previous
event's coordinates.

#26: 200 events with a 20 GeV electron and two 20 GeV photons each, with
config_minbias.json (detailed tracker, conversions), superclustering and
particle flow:
- supercluster_topos has one row per supercluster (before: one row per
  constituent cluster, the extra rows empty), and row i lists
  supercluster_N[i] clusters;
- supercluster_conv_track is -1 (no conversion partner) or a track row, both
  occur, and it is the same in a second run with the same seed (before: an
  uninitialised value; in this sample 17 of 26 were outside the track table,
  e.g. 4607498, and none was -1);
- a conversion partner is the track of another leg of the same conversion
  (#314);
- the validator reports missing seeds, self-links, partners of another
  conversion, wrong supercluster_N and missing columns (#314);
- util/validate_output.py reports no failure, now without the #8, #25 and #26
  exemptions.
"""

from concurrent.futures import ThreadPoolExecutor
import contextlib
import dataclasses
import importlib.util
import io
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

LAYER_BRANCHES = [f"track_{a}_layer_{i}" for a in "xyz" for i in range(6)]


def write_hepmc(path, events):
    """events: list of lists of (pdg, energy MeV, mass MeV, eta, phi)."""
    lines = ["HepMC::Version 2.06.11", "HepMC::IO_GenEvent-START_EVENT_LISTING"]
    for i, particles in enumerate(events):
        lines += [f"E {i} -1 -1 -1 -1 0 0 1 0 0 0 0", "U MEV MM", f"V -1 0 0 0 0 0 0 {len(particles)} 0"]
        for k, (pdg, energy, mass, eta, phi) in enumerate(particles):
            pt = math.sqrt(energy ** 2 - mass ** 2) / math.cosh(eta)
            lines.append(f"P {10001 + k} {pdg} {pt * math.cos(phi):.17g} {pt * math.sin(phi):.17g} "
                         f"{pt * math.sinh(eta):.17g} {energy} {mass} 1 0 0 0 0")
    lines.append("HepMC::IO_GenEvent-END_EVENT_LISTING")
    Path(path).write_text("\n".join(lines) + "\n")


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-output-buffers-"))
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    spec = importlib.util.spec_from_file_location("validate_output", cocoa / "util/validate_output.py")
    validate = importlib.util.module_from_spec(spec)
    sys.modules["validate_output"] = validate
    spec.loader.exec_module(validate)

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
        data = validate.load(str(folder / "events.root"))
        checks = validate.run_checks(data)
        assert not checks.failures, f"{name}: validator failures {checks.failures}"
        print(f"PASS {name}: validator {checks.passed} checks, no failure (known: {checks.known or 'none'})", flush=True)
        samples[name] = data
        return data.a

    samples = {}

    def load(path):
        return json.loads((cocoa / path).read_text())

    # ---- #8 -------------------------------------------------------------------
    config = load("config/config_default.json")
    for system in ("ECAL", "HCAL"):
        config["Geometry_definition"]["Detector_granularity"]["Number_of_pixels_" + system] = [8, 8, 8]
    config["Save_truth_particle_graph"] = False
    pion, photon = (211, 10000.0, 139.57039, 0.4, 0.3), (22, 10000.0, 0.0, 0.4, 0.3)
    a = simulate("tracks", config, [[pion], [photon]] * 3, 8)
    n_tracks = ak.to_list(ak.num(a["track_d0"], axis=1))
    assert any(n == 0 for n in n_tracks[1:]) and any(n > 0 for n in n_tracks), n_tracks
    for event, n in enumerate(n_tracks):
        lengths = {b: len(a[b][event]) for b in LAYER_BRANCHES}
        assert all(length == n for length in lengths.values()), (event, n, lengths)
    print(f"PASS #8: track rows per event {n_tracks}; all {len(LAYER_BRANCHES)} layer-coordinate branches match, "
          "empty without tracks", flush=True)

    # ---- #26 ------------------------------------------------------------------
    config = load("config/config_minbias.json")
    geometry = config["Geometry_definition"]
    geometry["Detector_granularity"]["Number_of_pixels_ECAL"] = [32, 32, 16]
    geometry["Detector_granularity"]["Number_of_pixels_HCAL"] = [16, 16, 8]
    config["Particle_flow"] = load("config/config_Wlep.json")["Particle_flow"]
    config["Do_superclustering"] = True
    config["Save_truth_particle_graph"] = False
    # About one supercluster with two clusters per 40 events: use enough events that
    # the sample has one whatever the random sequence (it changes with the geometry).
    events = [[(11, 20000.0, 0.511, -1.2 + 0.06 * (i % 40), 0.5 * i), (22, 20000.0, 0.0, 1.0 - 0.05 * (i % 40), 0.5 * i + 2.1),
               (22, 20000.0, 0.0, -0.3 + 0.03 * (i % 40), 0.5 * i + 4.2)] for i in range(200)]
    with ThreadPoolExecutor(2) as pool:
        runs = list(pool.map(lambda k: simulate(f"superclusters_{k}", config, events, 26), range(2)))
    a = runs[0]
    n_super = ak.to_numpy(ak.num(a["supercluster_e"], axis=1))
    assert ak.sum(a["supercluster_N"] >= 2) > 0, "no supercluster with two clusters: the row count is not tested"
    assert np.array_equal(ak.to_numpy(ak.num(a["supercluster_topos"], axis=1)), n_super), \
        (ak.to_list(ak.num(a["supercluster_topos"], axis=1)), n_super.tolist())
    assert ak.all(ak.num(a["supercluster_topos"], axis=2) == a["supercluster_N"]), "row lengths differ from supercluster_N"
    conv = a["supercluster_conv_track"]
    n_track = ak.num(a["track_d0"], axis=1)
    assert ak.all((conv >= -1) & (conv < n_track)), ak.to_list(conv)
    assert ak.to_list(conv) == ak.to_list(runs[1]["supercluster_conv_track"]), "conversion-track index not reproducible"
    flat = ak.to_numpy(ak.flatten(conv))
    assert np.any(flat == -1) and np.any(flat >= 0), f"need both -1 and a track row: {sorted(set(flat))}"
    print(f"PASS #26: {n_super.sum()} superclusters, one supercluster_topos row each; supercluster_conv_track "
          f"{int(np.sum(flat == -1))} x -1, {int(np.sum(flat >= 0))} x a track row, same in a second run", flush=True)

    # ---- #314 -----------------------------------------------------------------
    pairs = 0
    for event in range(len(a)):
        n, parent = len(a["particle_e"][event]), ak.to_list(a["track_parent_idx"][event])
        vertex = ak.to_list(a["conv_el_vtx_idx"][event])
        for seed, partner in zip(a["supercluster_track"][event], a["supercluster_conv_track"][event]):
            if partner >= 0:
                legs = [parent[seed] - n, parent[partner] - n]
                assert min(legs) >= 0 and legs[0] != legs[1] and vertex[legs[0]] == vertex[legs[1]], (event, legs, vertex)
                pairs += 1
    data = samples["superclusters_0"]
    seed = a["supercluster_track"]
    # Another conversion with two tracked legs is needed for a wrong partner: move the partner's leg instead.
    event, row = next((e, i) for e, r in enumerate(ak.to_list(conv)) for i, x in enumerate(r) if x >= 0)
    leg = int(a["track_parent_idx"][event][conv[event][row]]) - len(a["particle_e"][event])
    vertices = ak.to_list(a["conv_el_vtx_idx"])
    vertices[event][leg] += 1
    first = f"(first at event {event}, row {row})"
    lengths = "supercluster_N is the number of supercluster_topos entries"
    partners = "supercluster_track and supercluster_conv_track are different legs of one conversion"
    seeds = "supercluster_track -> track_* (always set)"
    electron = next((e, i) for e, r in enumerate(ak.to_list(conv)) for i, x in enumerate(r) if x < 0)
    rows = ak.to_list(conv)
    rows[electron[0]][electron[1]] = int(seed[electron[0]][electron[1]])
    any_row = next(e for e, n in enumerate(n_super) if n)
    for name, changed, expected in (
            ("self-linked partners", ak.with_field(a, ak.where(conv >= 0, seed, conv), "supercluster_conv_track"), f"{partners} {first}"),
            ("electron with a partner", ak.with_field(a, ak.Array(rows), "supercluster_conv_track"),
             f"{partners} (first at event {electron[0]}, row {electron[1]})"),
            ("partner of another conversion", ak.with_field(a, ak.Array(vertices), "conv_el_vtx_idx"), f"{partners} {first}"),
            ("no seed tracks", ak.with_field(a, 0 * seed - 1, "supercluster_track"), seeds),
            ("supercluster_N + 1", ak.with_field(a, a["supercluster_N"] + 1, "supercluster_N"), f"{lengths} (first at event {any_row}, row 0)"),
            ("empty supercluster_topos", ak.with_field(a, a["supercluster_topos"][:, :, :0], "supercluster_topos"),
             f"{lengths} (first at event {any_row}, row 0)"),
            ("no supercluster_N", ak.without_field(a, "supercluster_N"), "required columns present (missing: supercluster_N)"),
            ("no supercluster_topos", ak.without_field(a, "supercluster_topos"), "required columns present (missing: supercluster_topos)"),
            ("no partners", ak.with_field(a, 0 * conv - 1, "supercluster_conv_track"), None)):
        with contextlib.redirect_stdout(io.StringIO()):
            failures = validate.run_checks(dataclasses.replace(data, a=changed, keys=list(changed.fields))).failures
        assert expected in failures if expected else not failures, (name, failures)
    print(f"PASS #314: {pairs} conversion partners are the other leg; the validator reports broken supercluster links and counts", flush=True)
    print("PASS: output buffers", flush=True)


if __name__ == "__main__":
    main()

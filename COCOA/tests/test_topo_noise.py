"""Full-executable regression: topo-clusters take in noise of both signs (issue #28).

Run in the COCOA runtime: python COCOA/tests/test_topo_noise.py EXECUTABLE
Requires uproot and numpy. Retains artifacts in a temporary directory.

Thirty events with four 10 GeV photons each (|eta| < 0.7, well separated in phi)
are simulated with config_default.json. The clusters around the showers have a
large positive energy, so the removal of clusters with net energy <= 0 does
not select on their noise. A clustered cell without any deposit
(cell_che = cell_nue = 0) holds only electronic noise; whether it is taken
into a cluster depends on its neighbours, not on its own noise, so:
- these noise-only cells average 0 sigma and about half are negative. Before
  the fix only cells with E/sigma > 0 passed the neighbour and perimeter
  thresholds: none was negative and the mean was about +0.8 sigma;
- every cluster still has a positive seed (E/sigma above the seed threshold),
  as cluster_negative_energy_cells is false.
Only clusters around a shower (a member cell with cell_che or cell_nue > 0)
are used: clusters of pure noise survive only if their net energy is > 0, a
selection on the cluster sum that keeps positive fluctuations. Before issue
#279 every zero-deposit cell was used, also those of pure-noise clusters; they
are now reported separately. A synthetic event checks that adding a
pure-noise cluster leaves the shower statistic unchanged.
"""

import json
import math
from pathlib import Path
import re
import resource
import subprocess
import sys
import tempfile

import numpy as np
import uproot

# uproot's default file source can stall in LCG_109 (#259); read local files directly.
LOCAL = uproot.source.file.MultithreadedFileSource

N_EVENTS = 30
PHOTONS_PER_EVENT = 4
ENERGY_MEV = 10000.


def shower_noise_cells(significance, label, che, nue):
    """E/sigma of the zero-deposit cells in clusters around a shower, and of
    the cells of pure-noise clusters, for one event (labels are 1-based)."""
    deposit = (che != 0) | (nue != 0)
    shower = np.unique(label[(label > 0) & deposit])
    in_shower = np.isin(label, shower)
    pure_noise = (label > 0) & ~in_shower
    return significance[in_shower & ~deposit], significance[pure_noise]


def check_selection():
    """Issue #279: a pure-noise cluster must not change the shower statistic."""
    # Cluster 1: charged shower; cluster 3: neutral-only shower (one deposit
    # in cell_nue, one zero-deposit neighbour); cluster 2: pure noise; label 0:
    # unclustered.
    significance = np.array([5.0, 1.2, -0.7, 0.4, 4.4, -0.3, 3.1, 2.8, 0.9, -1.5])
    label = np.array([1, 1, 1, 1, 3, 3, 2, 2, 0, 0])
    che = np.array([900.0, 0, 0, 0, 0, 0, 0, 0, 0, 0])
    nue = np.array([0, 0, 0, 0, 700.0, 0, 0, 0, 0, 0])
    shower, noise = shower_noise_cells(significance, label, che, nue)
    assert np.array_equal(shower, [1.2, -0.7, 0.4, -0.3]) and np.array_equal(noise, [3.1, 2.8]), (shower, noise)
    showers = np.r_[0:6]   # the same event without the pure-noise cluster and unclustered cells
    without, none = shower_noise_cells(significance[showers], label[showers], che[showers], nue[showers])
    assert np.array_equal(without, shower) and len(none) == 0, (without, none)
    print("PASS selection: charged and neutral showers selected, a pure-noise cluster leaves them unchanged",
          flush=True)


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-topo-noise-"))
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))

    hepmc = output / "photons.hepmc"
    with hepmc.open("w") as f:
        f.write("HepMC::Version 2.06.11\nHepMC::IO_GenEvent-START_EVENT_LISTING\n")
        for event in range(N_EVENTS):
            f.write(f"E {event} -1 -1.0 -1.0 -1.0 0 0 1 0 0 0 0\nU MEV MM\nV -1 0 0 0 0 0 0 {PHOTONS_PER_EVENT} 0\n")
            for k in range(PHOTONS_PER_EVENT):
                eta = -0.6 + 0.3 * ((event + k) % 5)
                phi = 0.3 * event + k * math.pi / 2
                pt = ENERGY_MEV / math.cosh(eta)
                f.write(f"P {10001 + k} 22 {pt * math.cos(phi):.10e} {pt * math.sin(phi):.10e} "
                        f"{pt * math.sinh(eta):.10e} {ENERGY_MEV:.10e} 0 1 0 0 0 0\n")
        f.write("HepMC::IO_GenEvent-END_EVENT_LISTING\n")
    config = json.loads(re.sub(r"^\s*//.*$", "", (cocoa / "config/config_default.json").read_text(), flags=re.M))
    config["Save_truth_particle_graph"] = False
    topo = config["TopoClustering"]
    assert topo["cluster_negative_energy_cells"] is False
    geometry = config["Geometry_definition"]
    noise = np.array(list(geometry["Noise_in_ECAL"]) + list(geometry["Noise_in_HCAL"]), dtype=float)

    for asset in ("tracking_configuration", "pflow_configuration", "macro"):
        (output / asset).symlink_to(cocoa / asset, target_is_directory=True)
    (output / "config.json").write_text(json.dumps(config))
    (output / "input.mac").write_text(f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {hepmc}\n"
                                      f"/run/beamOn {N_EVENTS}\n")
    command = [str(executable), "-c", str(output / "config.json"), "-m", str(output / "input.mac"),
               "-s", "28", "-o", str(output / "events.root")]
    with (output / "run.log").open("w") as log:
        result = subprocess.run(command, cwd=output, stdout=log, stderr=subprocess.STDOUT, timeout=900)
    assert result.returncode == 0, f"exit {result.returncode}; see {output / 'run.log'}"
    with uproot.open(output / "events.root", handler=LOCAL) as f:
        a = f["Out_Tree"].arrays(["cell_e", "cell_layer", "cell_topo_idx", "cell_che", "cell_nue"], library="np")

    check_selection()
    noise_only, pure_noise, maxima = [], [], []
    for e, layer, label, che, nue in zip(a["cell_e"], a["cell_layer"], a["cell_topo_idx"], a["cell_che"], a["cell_nue"]):
        s = e / noise[layer]
        shower, pure = shower_noise_cells(s, label, che, nue)
        noise_only.append(shower)
        pure_noise.append(pure)
        maxima += [s[label == x].max() for x in np.unique(label[label > 0])]   # 1-based cluster labels
    pure = np.concatenate(pure_noise)
    print(f"INFO pure-noise clusters: {len(pure)} cells, mean "
          f"{pure.mean() if len(pure) else float('nan'):+.3f} sigma (not used)", flush=True)
    s = np.concatenate(noise_only)
    assert len(s) > 500, f"only {len(s)} noise-only cells in shower clusters; the test needs more"
    mean, error = s.mean(), s.std() / np.sqrt(len(s))
    negative = np.mean(s < 0)
    assert abs(mean) < max(5 * error, 0.05), f"noise-only cells average {mean:+.3f} +- {error:.3f} sigma, expected 0"
    assert 0.45 < negative < 0.55, f"{negative:.2f} of the noise-only cells are negative, expected about half"
    print(f"PASS symmetric: {len(s)} noise-only cells in shower clusters average {mean:+.3f} +- {error:.3f} sigma, "
          f"{negative:.2f} negative", flush=True)
    seed = topo["sigma_threshold_for_seed_cells"]
    assert maxima and min(maxima) > seed, f"a cluster has no cell above {seed} sigma (min {min(maxima):.2f})"
    print(f"PASS seeds: all {len(maxima)} clusters have a positive seed above {seed} sigma", flush=True)
    print("PASS: topo-cluster noise", flush=True)


if __name__ == "__main__":
    main()

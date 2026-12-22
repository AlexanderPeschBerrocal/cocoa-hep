"""Full-executable regression: ROOT's gRandom follows --seed (issue #31).

Run in the COCOA runtime: python COCOA/tests/test_random_seed.py EXECUTABLE
Requires uproot, awkward and numpy. Retains artifacts in a temporary directory.

gRandom drives the calorimeter noise, the sampling-fraction decision per step
and track smearing. Three events with one 10 GeV electron neutrino each (no
interaction; COCOA drops neutrinos at input, so every written cell is noise)
are simulated with config_default.json, topo-cluster seed threshold 3 sigma,
and the seeds 101, 202 and 101 again:
- RunInfo.root_random_seed is set, differs between 101 and 202 and is the same
  for both runs with 101;
- the noise cells (cell_e, cell_eta, cell_phi) differ between 101 and 202;
- the two runs with 101 give identical events (every Out_Tree branch).
Before issue #31, all three runs gave the same noise cells.
"""

import json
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

N_EVENTS = 3


def load_config(path):
    return json.loads(re.sub(r"^\s*//.*$", "", path.read_text(), flags=re.M))


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-random-seed-"))
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))

    hepmc = output / "neutrinos.hepmc"
    with hepmc.open("w") as f:
        f.write("HepMC::Version 2.06.11\nHepMC::IO_GenEvent-START_EVENT_LISTING\n")
        for event in range(N_EVENTS):
            f.write(f"E {event} -1 -1.0 -1.0 -1.0 0 0 1 0 0 0 0\nU MEV MM\nV -1 0 0 0 0 0 0 1 0\n"
                    "P 10001 12 1.0000000000e+04 0 0 1.0000000000e+04 0 1 0 0 0 0\n")
        f.write("HepMC::IO_GenEvent-END_EVENT_LISTING\n")
    config = load_config(cocoa / "config/config_default.json")
    config["Save_truth_particle_graph"] = False
    # Cells are written only in topo-clusters; with a 3 sigma seed threshold,
    # pure noise forms clusters in every event.
    config["TopoClustering"]["sigma_threshold_for_seed_cells"] = 3.0

    def run(name, seed):
        folder = output / name
        folder.mkdir()
        for asset in ("tracking_configuration", "pflow_configuration", "macro"):
            (folder / asset).symlink_to(cocoa / asset, target_is_directory=True)
        (folder / "config.json").write_text(json.dumps(config))
        (folder / "input.mac").write_text(f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {hepmc}\n"
                                          f"/run/beamOn {N_EVENTS}\n")
        command = [str(executable), "-c", str(folder / "config.json"), "-m", str(folder / "input.mac"),
                   "-s", str(seed), "-o", str(folder / "events.root")]
        with (folder / "run.log").open("w") as log:
            result = subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT, timeout=900)
        assert result.returncode == 0, f"{name}: exit {result.returncode}; see {folder}"
        with uproot.open(folder / "events.root", handler=LOCAL) as f:
            return f["Out_Tree"].arrays(library="ak"), int(f["RunInfo"]["root_random_seed"].array(library="np")[0])

    events_a, seed_a = run("seed_101", 101)
    events_b, seed_b = run("seed_202", 202)
    events_c, seed_c = run("seed_101_again", 101)

    assert seed_a != 0 and seed_b != 0 and seed_a == seed_c and seed_a != seed_b, (seed_a, seed_b, seed_c)
    print(f"PASS RunInfo.root_random_seed: {seed_a} (101), {seed_b} (202), {seed_c} (101 again)", flush=True)

    noise = ["cell_e", "cell_eta", "cell_phi"]
    assert all(len(ak.flatten(events_a[b])) > 0 for b in noise), "no noise cells; test needs noisy cells"
    different = [b for b in noise if ak.to_list(events_a[b]) != ak.to_list(events_b[b])]
    assert different == noise, f"seeds 101 and 202 give the same {set(noise) - set(different)}"
    print(f"PASS noise: seeds 101 and 202 give different noise cells "
          f"({len(ak.flatten(events_a['cell_e']))} and {len(ak.flatten(events_b['cell_e']))} cells)", flush=True)

    assert events_a.fields == events_c.fields
    for field in events_a.fields:
        x, y = (np.asarray(ak.flatten(e[field], axis=None)) for e in (events_a, events_c))
        assert ak.to_list(ak.num(events_a[field], axis=1)) == ak.to_list(ak.num(events_c[field], axis=1)) \
            if events_a[field].ndim > 1 else len(x) == len(y), field
        assert np.array_equal(x, y, equal_nan=x.dtype.kind == "f"), f"{field} differs between two runs with seed 101"
    print("PASS reproducible: two runs with seed 101 give identical events", flush=True)
    print("PASS: random seed", flush=True)


if __name__ == "__main__":
    main()

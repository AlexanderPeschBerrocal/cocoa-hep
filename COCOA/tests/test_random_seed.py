"""Full-executable regression: ROOT's gRandom follows --seed (issues #31, #257).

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

Issue #257:
- the seeds 12158 and 16372, which gave the same ROOT seed and noise with
  mapping version 1, give different ones;
- RunInfo.root_random_seed is that of util/validate_output.py's mapping, which
  is written independently of the simulation's, also for the largest run seed
  that has a ROOT seed of its own (2^32 - 1) and for run seeds outside that
  range (0, -5, 2^32), which give a warning;
- the mapping can be inverted for run seeds 1 to 2^32 - 1, so no two of them
  share a ROOT seed (a million values, and the ends of the range);
- the validator accepts files of both mapping versions and files from before
  issue #31 (no ROOT seed, no run_key), and rejects a zero, wrong or missing
  ROOT seed, an unknown version, a version or seed that is not stored as an
  integer, and a field without a value for every row, in any RunInfo row.
"""

from concurrent.futures import ThreadPoolExecutor
import contextlib
import dataclasses
import importlib.util
import io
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


def check_mapping(validate):
    """Version 2 is one-to-one on 1 to 2^32 - 1, version 1 is the one of issue #31."""
    def inverse(z):
        z ^= z >> 16
        z = z * pow(0xC2B2AE35, -1, 2**32) % 2**32
        z ^= z >> 13 ^ z >> 26
        z = z * pow(0x85EBCA6B, -1, 2**32) % 2**32
        return z ^ z >> 16
    ends = [*range(1, 1000), *range(2**31 - 1000, 2**31 + 1000), *range(2**32 - 1000, 2**32)]
    for seed in ends + np.random.default_rng(1).integers(1, 2**32, 10**6).tolist():
        root = validate.root_random_seed(seed, 2)
        assert 0 < root < 2**32 and inverse(root) == seed, (seed, root)
    # Values recorded by COCOA before issue #257.
    assert [validate.root_random_seed(s, 1) for s in (101, 12158, 16372)] == [2087099720, 2837030843, 2837030843]
    print("PASS mapping: one-to-one for run seeds 1 to 2^32 - 1", flush=True)


def check_validator(validate, path):
    data = validate.load(str(path))
    def failures(rows=1, **changes):
        run_info = {k: np.repeat(v, rows) for k, v in data.run_info.items()}
        for name, value in changes.items():
            if value is None:
                del run_info[name]
            else:
                run_info[name] = run_info[name].copy()
                run_info[name][-1] = value
        with contextlib.redirect_stdout(io.StringIO()):
            return [f for f in validate.run_checks(dataclasses.replace(data, run_info=run_info)).failures if "root_random_seed" in f]
    right = validate.root_random_seed(101, 2)
    assert int(data.run_info["run_seed"][0]) == 101 and not failures() and not failures(rows=2)
    assert not failures(root_random_seed=2087099720, root_random_seed_version=None), "version 1"
    # run_key is newer than the ROOT seed: only a file without both predates issue #31.
    assert "root_random_seed missing" in failures(root_random_seed=None, root_random_seed_version=None)[0]
    old = ("root_random_seed", "root_random_seed_version", "run_key")
    before_31 = dataclasses.replace(data, a=data.a[[k for k in data.a.fields if k != "run_key"]], keys=[k for k in data.keys if k != "run_key"],
                                    run_info={k: v for k, v in data.run_info.items() if k not in old})
    with contextlib.redirect_stdout(io.StringIO()):
        assert not [f for f in validate.run_checks(before_31).failures if "root_random_seed" in f or "run_key" in f]
    for rows in (1, 2):
        for wrong in (0, 123, 2087099720):
            found = failures(rows, root_random_seed=wrong)
            assert len(found) == 1 and f"{wrong} instead of {right} for run seed 101 in row {rows - 1}, version 2" in found[0], found
        assert f"unknown root_random_seed_version 3 in row {rows - 1}" in failures(rows, root_random_seed_version=3)[0]
    assert "123 instead of 2087099720" in failures(root_random_seed=123, root_random_seed_version=None)[0]
    assert "root_random_seed missing" in failures(root_random_seed=None)[0]
    # Types are checked before any conversion, in every row; the other checks go on.
    def with_columns(rows=2, **columns):
        run_info = {**{k: np.repeat(v, rows) for k, v in data.run_info.items()}, **columns}
        run_info["schema_version"] = run_info["schema_version"] + 1   # an unrelated failure
        with contextlib.redirect_stdout(io.StringIO()):
            found = validate.run_checks(dataclasses.replace(data, run_info=run_info)).failures
        assert "RunInfo.schema_version == 2" in found, found
        return "; ".join(found)
    for name, values in (("root_random_seed_version", [2.0, 2.9]), ("root_random_seed_version", [2.0, float("nan")]),
                         ("root_random_seed", [float(right), float("inf")]), ("run_seed", [101.0, float("nan")])):
        found = with_columns(**{name: np.array(values)})
        for row, value in enumerate(values):
            assert f"{name} {value} in row {row} is float64, not an integer" in found, found
    # A short branch: the missing row is named, complete rows are still checked.
    seeds = np.array([right, 123], dtype=np.uint32)
    for name in ("root_random_seed_version", "root_random_seed", "run_seed"):
        columns = {"root_random_seed": seeds, name: (seeds if name == "root_random_seed" else data.run_info[name])[:1]}
        assert f"(missing: {name} in row 1)" in with_columns(**columns), name
    found = with_columns(rows=3, root_random_seed=np.array([right, 123, right], dtype=np.uint32),
                         root_random_seed_version=np.array([2, 2], dtype=np.int32))
    assert "(missing: root_random_seed_version in row 2)" in found and f"123 instead of {right} for run seed 101 in row 1" in found, found
    assert "missing: root_random_seed in row 0, root_random_seed in row 1" in "; ".join(
        validate.run_checks(dataclasses.replace(data, run_info={
            **{k: np.repeat(v, 2) for k, v in data.run_info.items()}, "root_random_seed": seeds[:0]})).failures)
    print("PASS validator: ROOT seed checked against the run seed in every row, for both mapping versions (#257)", flush=True)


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
            info = f["RunInfo"].arrays(["root_random_seed", "root_random_seed_version", "run_seed"], library="np")
            assert int(info["run_seed"][0]) == seed and int(info["root_random_seed_version"][0]) == 2, info
            root_seed = int(info["root_random_seed"][0])
            expected = validate.root_random_seed(seed, 2)
            assert root_seed == expected, f"{name}: ROOT seed {root_seed}, expected {expected}"
            warned = "COCOA: warning: run seed" in (folder / "run.log").read_text()
            assert warned == (not 1 <= seed < 2**32), f"{name}: warning {warned}"
            return f["Out_Tree"].arrays(library="ak"), root_seed

    spec = importlib.util.spec_from_file_location("validate_output", cocoa / "util/validate_output.py")
    validate = importlib.util.module_from_spec(spec)
    sys.modules["validate_output"] = validate
    spec.loader.exec_module(validate)
    check_mapping(validate)

    seeds = {"seed_101": 101, "seed_202": 202, "seed_101_again": 101, "seed_12158": 12158, "seed_16372": 16372,
             "seed_max": 2**32 - 1, "seed_beyond_max": 2**32, "seed_0": 0, "seed_negative": -5}
    with ThreadPoolExecutor(len(seeds)) as pool:
        results = dict(zip(seeds, pool.map(run, seeds, seeds.values())))
    events_a, seed_a = results["seed_101"]
    events_b, seed_b = results["seed_202"]
    events_c, seed_c = results["seed_101_again"]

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

    (events_d, seed_d), (events_e, seed_e) = results["seed_12158"], results["seed_16372"]
    assert seed_d != seed_e, seed_d
    same = [b for b in noise if ak.to_list(events_d[b]) == ak.to_list(events_e[b])]
    assert not same, f"seeds 12158 and 16372 give the same {same}"
    print(f"PASS seeds 12158 and 16372 give different ROOT seeds ({seed_d}, {seed_e}) and noise (#257)", flush=True)
    print("PASS RunInfo.root_random_seed follows the documented mapping, also outside its one-to-one range (#257)", flush=True)
    check_validator(validate, output / "seed_101/events.root")
    print("PASS: random seed", flush=True)


if __name__ == "__main__":
    main()

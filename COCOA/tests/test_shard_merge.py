"""Full-executable regression: event keys of shards and merging (issue #124).

Run in the COCOA runtime: python COCOA/tests/test_shard_merge.py EXECUTABLE
Requires PyROOT, uproot and numpy, and hadd on PATH. Retains artifacts in a
temporary directory.

Four single-photon events (12, 16, 22 and 28 GeV) in one HepMC file, simulated
with config_default.json at reduced calorimeter granularity as
- "whole": events 0-3, seed 41657;
- "a": events 0-1 and "b": events 2-3 (first_event 2), both with seed 41657,
  and "a_again", a rerun of "a";
- "no_graph": "b" with truth graph recording switched off;
- "varied": events 2-3, seed 41658, tracker density x1.1 (another geometry).

Checks:
- run_key is the same in RunInfo and in every event, equal for a rerun of a
  job (also with another Output_file_path in its configuration), and
  different for every other job. Before #124 "a" and "b" both had the
  keys (41657, 0) and (41657, 1), so the documented event key was not unique;
- util/merge_outputs.py merges "a" and "b": 4 events with the energies of
  "whole", 2 RunInfo rows, one copy of Materials and Volumes, and
  util/validate_output.py passes;
- "a" and "no_graph" merge and validate in either order;
- the merger rejects a plain hadd, a file with a short High_Tree, and files
  whose RunInfo fields or their types differ or that lack a value in a row (#257);
- it rejects "a" with "varied" (another geometry fingerprint), "a" with
  "a_again" (the same run twice) and "a" given twice, and writes nothing;
- util/validate_output.py rejects the plain hadd of "a" and "b" (Materials and
  Volumes repeated) and of "a" and "varied" (two geometries in one file);
- a muon and a pion job that stage different files as input.hmc in their own
  working directory have different run_key and merge; a rerun of either is
  still a duplicate, also if later events or other text were added to its file (issue #365:
  both jobs had the same run_key);
- RunInfo.hepmc_events_md5 is the MD5 of the records the job reads, empty for a
  particle gun and for a named pipe, which can be read only once.
"""

import copy
import hashlib
import json
import math
import os
from pathlib import Path
import resource
import shutil
import subprocess
import sys
import tempfile
import threading

import numpy as np
import uproot

ENERGIES = [12000, 16000, 22000, 28000]


def listing(events):
    """HepMC2 file with one particle (pdg, px, py, pz, energy, mass) per event."""
    lines = ["HepMC::Version 2.06.11", "HepMC::IO_GenEvent-START_EVENT_LISTING"]
    for i, (pdg, px, py, pz, energy, mass) in enumerate(events):
        lines += [f"E {701 + 137 * i} -1 -1 -1 -1 0 0 1 0 0 0 0", "U MEV MM", "V -1 0 0 0 0 0 0 1 0",
                  f"P 10001 {pdg} {px:.17g} {py:.17g} {pz:.17g} {energy!r} {mass} 1 0 0 0 0"]
    return "\n".join(lines + ["HepMC::IO_GenEvent-END_EVENT_LISTING"]) + "\n"


def events_md5(text, first, count):
    """RunInfo.hepmc_events_md5 as documented in docs/output_schema.md."""
    records = "".join(line.rstrip("\r") + "\n" for line in text.split("\n") if line.strip() and not line.startswith("HepMC::"))
    starts = [i for i in range(len(records)) if records.startswith("E ", i) and (i == 0 or records[i - 1] == "\n")] + [len(records)]
    return hashlib.md5(records[starts[first]:starts[first + count]].encode()).hexdigest()


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-shard-merge-"))
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))

    photons = []
    for energy in ENERGIES:
        eta, phi = 0.3, 0.35
        pt = energy / math.cosh(eta)
        px, py, pz = pt * math.cos(phi), pt * math.sin(phi), pt * math.sinh(eta)
        photons.append((22, px, py, pz, energy, 0))
    (output / "events.hmc").write_text(listing(photons))

    base = json.loads((cocoa / "config/config_default.json").read_text())
    for system, n in (("ECAL", 8), ("HCAL", 8)):
        base["Geometry_definition"]["Detector_granularity"]["Number_of_pixels_" + system] = [n, n, n]

    def run(name, first, count, seed, variation=None, graph=True, staged=None, macro=None, pipe=False):
        folder = output / name
        folder.mkdir()
        for asset in ("tracking_configuration", "pflow_configuration", "macro"):
            (folder / asset).symlink_to(cocoa / asset, target_is_directory=True)
        config = copy.deepcopy(base)
        # Another output path in every job: it does not enter run_key.
        config["Output_file_path"] = str(folder / "unused.root")
        config["Save_truth_particle_graph"] = graph
        if variation:
            config["Geometry_definition"]["Tracker_geometry_variation"] = variation
        (folder / "config.json").write_text(json.dumps(config))
        if pipe:
            os.mkfifo(folder / "input.hmc")
            threading.Thread(target=(folder / "input.hmc").write_text, args=(staged,), daemon=True).start()
        elif staged:
            (folder / "input.hmc").write_text(staged)
        (folder / "input.mac").write_text(macro or
            f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {output / 'events.hmc'}\n"
            f"/generator/hepmcAscii/first_event {first}\n/run/beamOn {count}\n")
        # The same output file name in every job, as in a batch system.
        command = [str(executable), "-c", "config.json", "-m", "input.mac", "-s", str(seed), "-o", "events.root"]
        with (folder / "run.log").open("w") as log:
            result = subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT, timeout=900)
        assert result.returncode == 0, f"{name}: exit {result.returncode}; see {folder}"
        return folder / "events.root"

    files = {
        "whole": run("whole", 0, 4, 41657),
        "a": run("a", 0, 2, 41657),
        "b": run("b", 2, 2, 41657),
        "a_again": run("a_again", 0, 2, 41657),
        "varied": run("varied", 2, 2, 41658, {"name": "batch_density", "density_scale": {"all": 1.1}}),
    }

    def read(path):
        with uproot.open(path, handler=uproot.source.file.MultithreadedFileSource) as f:
            events = f["Out_Tree"].arrays(["event_id", "run_seed", "run_key", "particle_e"], library="np")
            return f["RunInfo"].arrays(library="np"), events, {n: f[n].num_entries for n in ("Materials", "Volumes")}

    keys = {}
    for name, path in files.items():
        run_info, events, _ = read(path)
        key = int(run_info["run_key"][0])
        assert len(run_info["run_key"]) == 1 and key >= 0, (name, run_info["run_key"])
        assert np.all(events["run_key"] == key), (name, events["run_key"], key)
        keys[name] = key
    assert keys["a"] == keys["a_again"], keys
    distinct = [keys[n] for n in ("whole", "a", "b", "varied")]
    assert len(set(distinct)) == 4, keys
    print(f"PASS run_key: equal in RunInfo and every event, reproduced by a rerun, distinct for the "
          f"four jobs ({', '.join(f'{n} {k:016x}' for n, k in keys.items())})", flush=True)

    merge = [sys.executable, str(cocoa / "util/merge_outputs.py")]
    validate = [sys.executable, str(cocoa / "util/validate_output.py")]

    merged = output / "merged.root"
    result = subprocess.run(merge + [str(merged), str(files["a"]), str(files["b"])], capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    run_info, events, tables = read(merged)
    _, whole_events, whole_tables = read(files["whole"])
    assert len(run_info["run_key"]) == 2 and list(run_info["run_key"]) == [keys["a"], keys["b"]], run_info["run_key"]
    assert [float(e.sum()) for e in events["particle_e"]] == [float(e.sum()) for e in whole_events["particle_e"]], \
        (events["particle_e"], whole_events["particle_e"])
    assert list(zip(events["run_key"], events["event_id"])) == [(keys["a"], 0), (keys["a"], 1), (keys["b"], 0), (keys["b"], 1)]
    assert tables == whole_tables, (tables, whole_tables)
    result = subprocess.run(validate + [str(merged)], capture_output=True, text=True)
    assert result.returncode == 0, result.stdout[-3000:] + result.stderr
    for name in ("a", "whole"):
        result = subprocess.run(validate + [str(files[name])], capture_output=True, text=True)
        assert result.returncode == 0, (name, result.stdout[-3000:])
    print(f"PASS merge a+b: 4 events with the energies of 'whole', 2 RunInfo rows, Materials/Volumes once "
          f"({tables['Materials']}/{tables['Volumes']} rows), validator passes", flush=True)

    # The graph branches exist in both jobs. Only the events of the job
    # with Save_truth_particle_graph set must have links to nodes.
    files["no_graph"] = run("no_graph", 2, 2, 41657, graph=False)
    for first, second in (("a", "no_graph"), ("no_graph", "a")):
        target = output / f"{first}_{second}.root"
        subprocess.run(merge + [str(target), str(files[first]), str(files[second])], check=True, timeout=120)
        result = subprocess.run(validate + [str(target)], capture_output=True, text=True, timeout=120)
        assert result.returncode == 0, result.stdout[-3000:] + result.stderr
    print("PASS truth graph on and off: merged file validates in either order", flush=True)

    for name, inputs, expected in (("other geometry", ["a", "varied"], "geometry_fingerprint"),
                                   ("same run twice", ["a", "a_again"], "the same run twice"),
                                   ("same file twice", ["a", "a"], "the same run twice")):
        target = output / f"rejected_{inputs[1]}.root"
        result = subprocess.run(merge + [str(target)] + [str(files[n]) for n in inputs], capture_output=True, text=True)
        assert result.returncode == 1 and expected in result.stderr, (name, result.returncode, result.stderr)
        assert not target.exists(), name
        print(f"PASS merge rejects {name}: {result.stderr.strip()}", flush=True)

    # Different events staged under the same relative name (#365).
    staged_macro = "/generator/select hepmcAscii\n/generator/hepmcAscii/open input.hmc\n/run/beamOn 1\n"
    muon, pion = ((pdg, p, 0, 0, math.sqrt(p * p + m * m), m) for pdg, p, m in ((13, 20000, 105.6583755), (211, 10000, 139.57039)))
    texts = {"mu": listing([muon]), "pion": listing([pion]), "mu_again": listing([muon]),
             "mu_extended": listing([muon, pion]).replace("\n", "\r\n\n"),
             # Never read: an event ends at the listing marker.
             "mu_trailer": listing([muon]) + "text after the listing\nHepMC::IO_Ascii-START_PARTICLE_DATA\nD 13 mu-\n"}
    for name, text in texts.items():
        files[name] = run(name, 0, 1, 11, staged=text, macro=staged_macro)
    files["pipe"] = run("pipe", 0, 1, 11, staged=texts["mu"], macro=staged_macro, pipe=True)
    files["gun"] = run("gun", 0, 1, 11, macro="/generator/select particleGun\n/run/beamOn 1\n")
    info = {name: read(path)[0] for name, path in files.items()}
    keys = {name: int(i["run_key"][0]) for name, i in info.items()}
    assert keys["mu"] != keys["pion"] and keys["mu"] == keys["mu_again"] == keys["mu_extended"] == keys["mu_trailer"], keys
    photons = (output / "events.hmc").read_text()
    for name, expected in {"whole": events_md5(photons, 0, 4), "a": events_md5(photons, 0, 2), "b": events_md5(photons, 2, 2),
                           **{name: events_md5(text, 0, 1) for name, text in texts.items() if name != "mu_trailer"},
                           "mu_trailer": events_md5(texts["mu"], 0, 1), "pipe": "", "gun": ""}.items():
        assert str(info[name]["hepmc_events_md5"][0]) == expected, (name, info[name]["hepmc_events_md5"], expected)
    assert "cannot be read twice" in (output / "pipe/run.log").read_text()
    for name in ("mu", "pion", "pipe", "gun"):
        result = subprocess.run(validate + [str(files[name])], capture_output=True, text=True, timeout=120)
        assert result.returncode == 0, (name, result.stdout[-3000:] + result.stderr)
    target = output / "mu_pion.root"
    result = subprocess.run(merge + [str(target), str(files["mu"]), str(files["pion"])], capture_output=True, text=True, timeout=120)
    assert result.returncode == 0 and "hepmc_events_md5" not in result.stdout, result.stdout + result.stderr
    result = subprocess.run(validate + [str(target)], capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stdout[-3000:] + result.stderr
    with uproot.open(target, handler=uproot.source.file.MultithreadedFileSource) as f:
        pdg = [row.tolist() for row in f["Out_Tree/particle_pdgid"].array(library="np")]
    assert pdg == [[13], [211]], pdg
    for name in ("mu_again", "mu_extended", "mu_trailer"):
        target = output / f"rejected_{name}.root"
        result = subprocess.run(merge + [str(target), str(files["mu"]), str(files["pion"]), str(files[name])],
                                capture_output=True, text=True, timeout=120)
        assert result.returncode == 1 and "the same run twice" in result.stderr and not target.exists(), (name, result.stderr)
    print("PASS different HepMC events under one name: distinct run_key, merged and validated; reruns rejected (#365)", flush=True)

    sys.path.insert(0, str(cocoa / "util"))
    from validate_output import hepmc_md5_problems
    for name, digest, expected in (("mu", "0" * 31, "'" + "0" * 31 + "' in row 0 is not an MD5 digest"),
                                   ("gun", "0" * 32, "set in row 0, whose generator is not hepmcAscii")):
        assert hepmc_md5_problems(dict(info[name], hepmc_events_md5=[digest])) == [expected], name
        assert hepmc_md5_problems(info[name]) == [], name

    hadd = shutil.which("hadd")
    assert hadd, "hadd not found"
    for name, inputs, expected in (("a+b", ["a", "b"], "Materials.material_idx is 0..N-1"),
                                   ("a+varied", ["a", "varied"], "same geometry_fingerprint")):
        target = output / f"hadd_{inputs[1]}.root"
        subprocess.run([hadd, "-f", str(target)] + [str(files[n]) for n in inputs], check=True, capture_output=True)
        result = subprocess.run(validate + [str(target)], capture_output=True, text=True)
        failed = [line for line in result.stdout.splitlines() if "FAIL" in line]
        assert result.returncode == 1 and any(expected in line for line in failed), (name, failed)
        print(f"PASS validator rejects hadd {name}: {len(failed)} failed checks, e.g. '{failed[0].strip()}'", flush=True)

    # A plain hadd must also be rejected as the first (here only) input.
    def reject(path, message):
        target = output / ("rejected_" + path.name)
        result = subprocess.run(merge + [str(target), str(path)], capture_output=True, text=True, timeout=120)
        assert result.returncode == 1 and message in result.stderr, result.stderr
        assert not target.exists(), target
        print(f"PASS merge rejects {path.name}: {result.stderr.strip()}", flush=True)

    reject(output / "hadd_b.root", "Materials.material_idx")

    # A file with a run_key has the complete geometry fingerprint (#295).
    import ROOT
    for column in ("geometry_fingerprint", "geometry_fingerprint_version", "geometry_fingerprint_v1"):
        source = ROOT.TFile.Open(str(files["a"]))
        path = output / f"no_{column}.root"
        target = ROOT.TFile.Open(str(path), "RECREATE")
        source.Get("RunInfo").SetBranchStatus(column, 0)
        for name in ("RunInfo", "Materials", "Volumes", "Out_Tree"):
            source.Get(name).CloneTree(-1).Write()
        target.Close()
        source.Close()
        reject(path, f"RunInfo.{column} missing:")

    # ... in every row of every input, also of the first one, which may be a merged file.
    from array import array
    v1 = read(merged)[0]["geometry_fingerprint_v1"][0]
    for name, column, value, expected in (
            ("version", "geometry_fingerprint_version", 99, "99 instead of 2 in row 1"),
            ("digest", "geometry_fingerprint", "", "'' is not an MD5 digest (32 hex digits) in row 1"),
            ("v1_digest", "geometry_fingerprint_v1", "Z" * 32, "is not an MD5 digest (32 hex digits) in row 1"),
            ("other_v1", "geometry_fingerprint_v1", "0" * 32, f"{'0' * 32} in row 1 differs from {v1} in row 0")):
        source = ROOT.TFile.Open(str(merged))
        path = output / f"row_1_{name}.root"
        target = ROOT.TFile.Open(str(path), "RECREATE")
        for tree in ("Materials", "Volumes", "Out_Tree"):
            source.Get(tree).CloneTree(-1).Write()
        old = source.Get("RunInfo")
        new = old.CloneTree(0)
        for row in range(old.GetEntries()):
            old.GetEntry(row)
            if row == 1:
                if isinstance(value, str):
                    getattr(old, column).replace(0, ROOT.std.string.npos, value)
                else:
                    changed = array("i", [value])
                    new.SetBranchAddress(column, changed)
            new.Fill()
        new.Write()
        target.Close()
        source.Close()
        rows = read(path)[0][column]
        assert len(rows) == 2 and str(rows[1]) == str(value) and str(rows[0]) != str(value), rows
        reject(path, f"{path}: RunInfo.{column} ")
        reject(path, expected)
        # The same as the second input.
        result = subprocess.run(merge + [str(output / "never.root"), str(files["no_graph"]), str(path)],
                                capture_output=True, text=True, timeout=120)
        assert result.returncode == 1 and f"{path}: RunInfo.{column} " in result.stderr and "row 1" in result.stderr, result.stderr

    # Another COCOA version can have fewer RunInfo fields. ROOT gave their rows
    # the value of the file before, or dropped the field (#257).
    source = ROOT.TFile.Open(str(files["b"]))
    older = output / "older_b.root"
    target = ROOT.TFile.Open(str(older), "RECREATE")
    source.Get("RunInfo").SetBranchStatus("root_random_seed_version", 0)
    for name in ("RunInfo", "Materials", "Volumes", "Out_Tree"):
        source.Get(name).CloneTree(-1).Write()
    target.Close()
    source.Close()
    for inputs in ((files["a"], older), (older, files["a"])):
        target = output / "rejected_older.root"
        result = subprocess.run(merge + [str(target), *map(str, inputs)], capture_output=True, text=True, timeout=120)
        assert result.returncode == 1 and "RunInfo fields root_random_seed_version are not in both" in result.stderr, result.stderr
        assert not target.exists()
    print("PASS merge rejects files with different RunInfo fields, in either order", flush=True)

    # The same field with another type: ROOT read the double's bytes as an integer.
    # And a branch with fewer entries than the tree.
    def rewritten(name, path, field, leaf, values):
        source = ROOT.TFile.Open(str(path))
        target = ROOT.TFile.Open(str(output / name), "RECREATE")
        for tree in ("Materials", "Volumes", "Out_Tree"):
            source.Get(tree).CloneTree(-1).Write()
        source.Get("RunInfo").SetBranchStatus(field, 0)
        run_info = source.Get("RunInfo").CloneTree(-1)
        value = array(leaf[0], [0])
        branch = run_info.Branch(field, value, f"{field}/{leaf[1]}")
        for value[0] in values:
            branch.Fill()
        run_info.Write()
        target.Close()
        source.Close()
        return output / name
    seed = int(read(files["b"])[0]["root_random_seed"][0])
    as_double = rewritten("double_b.root", files["b"], "root_random_seed", "dD", [seed])
    assert read(as_double)[0]["root_random_seed"].tolist() == [float(seed)]
    for inputs in ((files["a"], as_double), (as_double, files["a"])):
        target = output / "rejected_type.root"
        result = subprocess.run(merge + [str(target), *map(str, inputs)], capture_output=True, text=True, timeout=120)
        assert result.returncode == 1 and "root_random_seed is " in result.stderr and "double" in result.stderr, result.stderr
        assert not target.exists()
    print(f"PASS merge rejects another RunInfo field type, in either order: {result.stderr.strip()}", flush=True)
    short_version = rewritten("short_version.root", merged, "root_random_seed_version", "iI", [2])
    assert len(read(short_version)[0]["root_random_seed_version"]) == 1
    reject(short_version, "RunInfo has no value for root_random_seed_version in row 1")
    result = subprocess.run(validate + [str(short_version)], capture_output=True, text=True, timeout=120)
    assert result.returncode == 1 and "(missing: root_random_seed_version in row 1)" in result.stdout, result.stdout[-3000:] + result.stderr
    print("PASS validator names the row without a root_random_seed_version", flush=True)

    # Only the entry counts matter here. Use the same event branches for
    # both trees and drop the second entry of High_Tree.
    short = output / "short_high.root"
    source = ROOT.TFile.Open(str(files["a"]))
    target = ROOT.TFile.Open(str(short), "RECREATE")
    for name in ("RunInfo", "Materials", "Volumes"):
        source.Get(name).CloneTree(-1, "fast").Write()
    for name, count in (("Low_Tree", 2), ("High_Tree", 1)):
        tree = source.Get("Out_Tree").CloneTree(count)
        tree.SetName(name)
        tree.Write()
    target.Close()
    source.Close()
    reject(short, "High_Tree and Low_Tree")
    print("PASS: shard keys and merging", flush=True)


if __name__ == "__main__":
    main()

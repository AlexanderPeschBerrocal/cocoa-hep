#!/usr/bin/env python3
"""Merge COCOA output files (shards of one sample) into one file.

ROOT's hadd concatenates every tree, so a merged file contains the Materials
and Volumes tables of every input one after the other. Their indices
(material_idx, volume_idx, and the *_material_idx / *_volume_idx columns of the
event tree) are local to each input, so after hadd they no longer identify one
row, and with different geometries they point to different volumes (issue
#124). This tool merges only what can share one index space:

- every input has the same event trees (same branch names and types), RunInfo
  (same fields and types), Materials and Volumes. High_Tree, if present, has one entry per Low_Tree
  entry. The indices in each table number its rows from zero;
- all RunInfo rows have the same geometry_fingerprint, and the Materials and
  Volumes tables of all inputs are identical; inputs with different geometries
  are rejected;
- the generator weights have the same names in the same order in every run
  (RunInfo.gen_weight_names); otherwise gen_weights[i] would mean
  different things in different parts of the output;
- every input has run_key (files written since issue #124), every event's
  run_key and run_seed match a RunInfo row of its file, and (run_key,
  event_id) is unique across all inputs. A file given twice, or two runs of
  the same job, is rejected.

The output holds the event trees and RunInfo of all inputs in the order given
(one RunInfo row per run) and Materials and Volumes once. Differences in the
COCOA commit or the configuration that do not change the geometry are
reported but do not stop the merge.

Usage:
    python3 util/merge_outputs.py OUTPUT.root INPUT.root [INPUT.root ...] [--force]

--force overwrites an existing OUTPUT. Requires PyROOT, uproot and numpy (all
available in the LCG views). Exits with status 1 if the inputs cannot be merged.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import uproot

sys.path.insert(0, str(Path(__file__).resolve().parent))
from validate_output import FINGERPRINT_FIELDS, fingerprint_problems, missing_rows

RUN_TABLES = ("Materials", "Volumes")
# RunInfo fields that differ between the jobs of one sample by nature (macro_applied
# holds the seed and first_event of the job, hepmc_events_md5 is that of its events).
PER_JOB = {"run_seed", "run_key", "hepmc_events_md5", "root_random_seed", "command_line", "output_path", "config_path", "macro_applied",
           "macro_path", "calibration_paths", "start_time_utc", "end_time_utc", "host", "n_events_requested", "n_events_processed",
           "n_tracks_killed_field_length", "killed_field_length_ekin_mev", "n_tracks_killed_step_limit",
           "killed_step_limit_ekin_mev", "n_tracks_killed_neutron_ekin", "killed_neutron_ekin_ekin_mev",
           "n_tracks_killed_time", "killed_time_ekin_mev", "n_tracks_killed_calorimeter_entry",
           "killed_calorimeter_entry_ekin_mev", "n_tracks_killed_calorimeter_start", "killed_calorimeter_start_ekin_mev",
           "n_calo_deposits_outside_cells", "calo_deposits_outside_cells_mev",
           "n_generator_particles_lost", "generator_particles_lost_e_mev"}


class MergeError(Exception):
    pass


def event_trees(f) -> list[str]:
    names = {k.split(";")[0] for k in f.keys()}
    return sorted(n for n in names if n not in ("RunInfo",) + RUN_TABLES)


def signature(tree) -> list[tuple[str, str]]:
    return [(name, str(branch.typename)) for name, branch in tree.items()]


def same_table(a: dict, b: dict) -> bool:
    if a.keys() != b.keys():
        return False
    for key in a:
        x, y = np.asarray(a[key]), np.asarray(b[key])
        if x.shape != y.shape:
            return False
        if x.dtype.kind == "f":
            if not np.array_equal(x, y, equal_nan=True):
                return False
        elif not all(str(u) == str(v) for u, v in zip(x, y)):
            return False
    return True


def check(inputs: list[Path]) -> list[str]:
    """Raise MergeError if the inputs cannot share one index space; return notes."""
    notes = []
    reference = None
    keys = {}
    run_keys = {}
    weight_names = None   # (names, path) of the first run
    for path in inputs:
        # As in validate_output.py: fsspec can hang on local basket reads in LCG.
        with uproot.open(path, handler=uproot.source.file.MultithreadedFileSource) as f:
            names = {k.split(";")[0] for k in f.keys()}
            missing = [n for n in ("RunInfo",) + RUN_TABLES if n not in names]
            if missing:
                raise MergeError(f"{path}: no {', '.join(missing)} tree (not a COCOA output file?)")
            trees = event_trees(f)
            run_info = f["RunInfo"].arrays(library="np")
            if "run_key" not in run_info:
                raise MergeError(f"{path}: RunInfo has no run_key (file written before issue #124); "
                                 "its events have no key that is unique across files")
            lost = missing_rows(run_info)
            if lost:
                raise MergeError(f"{path}: RunInfo has no value for {', '.join(lost)}")
            # Every row: an input may itself be a merged file (issue #295).
            problems = [f"RunInfo.{field} {problem}" for field, problem in fingerprint_problems(run_info)]
            if problems:
                raise MergeError(f"{path}: {'; '.join(problems)}: the geometry cannot be compared")
            tables = {name: f[name].arrays(library="np") for name in RUN_TABLES}
            # Even the first input may itself be a plain hadd of several shards.
            for table, column in (("Materials", "material_idx"), ("Volumes", "volume_idx")):
                indices = tables[table].get(column)
                if indices is None or not np.array_equal(indices, np.arange(len(indices))):
                    raise MergeError(f"{path}: {table}.{column} must be 0..N-1 (file merged with hadd?)")
            # High_Tree has no event key. Its rows match Low_Tree by position,
            # so a missing entry would shift every subsequent shard.
            if "High_Tree" in trees:
                if "Low_Tree" not in trees or f["High_Tree"].num_entries != f["Low_Tree"].num_entries:
                    raise MergeError(f"{path}: High_Tree and Low_Tree must have the same number of entries")
            current = dict(trees=trees, signatures={t: signature(f[t]) for t in trees}, run_info=run_info, tables=tables,
                           run_types=dict(signature(f["RunInfo"])))
            tree = "Out_Tree" if "Out_Tree" in trees else "Low_Tree"
            events = f[tree].arrays(["event_id", "run_seed", "run_key"], library="np")
        first = reference is None
        if first:
            reference = dict(current, path=path)
        else:
            if trees != reference["trees"] or current["signatures"] != reference["signatures"]:
                raise MergeError(f"{path}: event trees differ from {reference['path']} "
                                 "(branch names or types; another Type_of_running or output option?)")
            # ROOT fills a field that one file lacks with the value of the file
            # before it, or drops it, and reads the bytes of a field with another
            # type as the type of the first file (issue #257).
            types, expected = current["run_types"], reference["run_types"]
            unmatched = sorted(set(types) ^ set(expected))
            if unmatched:
                raise MergeError(f"{path}: RunInfo fields {', '.join(unmatched)} are not in both this file and "
                                 f"{reference['path']} (written by different COCOA versions?)")
            changed = [f"{k} is {types[k]} instead of {expected[k]}" for k in sorted(types) if types[k] != expected[k]]
            if changed:
                raise MergeError(f"{path}: RunInfo field types differ from {reference['path']}: {', '.join(changed)}")
        # Every row of every file, also within the first one (issue #295).
        for field in ("schema_version", *FINGERPRINT_FIELDS):
            expected = reference["run_info"][field][0]
            for row, value in enumerate(run_info[field]):
                if str(value) != str(expected):
                    raise MergeError(f"{path}: RunInfo.{field} {value} in row {row} differs from "
                                     f"{expected} in row 0 of {reference['path']}: "
                                     "files with different geometries cannot share Materials and Volumes")
        if not first:
            for name in RUN_TABLES:
                if not same_table(tables[name], reference["tables"][name]):
                    raise MergeError(f"{path}: {name} differs from {reference['path']} although the "
                                     "geometry fingerprints agree")
            for field in sorted(set(run_info) - PER_JOB - {"gen_weight_names"}):
                if field in reference["run_info"] and str(run_info[field][0]) != str(reference["run_info"][field][0]):
                    notes.append(f"{path}: RunInfo.{field} differs from {reference['path']}")
        for value in run_info.get("gen_weight_names", []):
            if weight_names is None:
                weight_names = (str(value), path)
            elif str(value) != weight_names[0]:
                raise MergeError(f"{path}: RunInfo.gen_weight_names {value} differs from {weight_names[0]} in "
                                 f"{weight_names[1]}: gen_weights would have another meaning in each part")
        # Every row describes one run; its events carry its run_key.
        rows = {}
        for i, key in enumerate(run_info["run_key"]):
            key = int(key)
            if key in rows or key in run_keys:
                where = path if key in rows else run_keys[key]
                raise MergeError(f"{path}: run_key {key} already in {where} (the same run twice?)")
            rows[key] = i
        for key in rows:
            run_keys[key] = path
        expected = int(np.sum(run_info["n_events_processed"]))
        if len(events["event_id"]) != expected:
            raise MergeError(f"{path}: {len(events['event_id'])} events, RunInfo.n_events_processed sums to {expected}")
        for event_id, seed, key in zip(events["event_id"], events["run_seed"], events["run_key"]):
            key = int(key)
            if key not in rows:
                raise MergeError(f"{path}: event {event_id} has run_key {key}, which no RunInfo row has")
            if int(seed) != int(run_info["run_seed"][rows[key]]):
                raise MergeError(f"{path}: event {event_id} has run_seed {seed}, its RunInfo row "
                                 f"{run_info['run_seed'][rows[key]]}")
            if (key, int(event_id)) in keys:
                raise MergeError(f"{path}: event (run_key {key}, event_id {event_id}) is also in "
                                 f"{keys[(key, int(event_id))]}")
            keys[(key, int(event_id))] = path
    return notes


def merge(output: Path, inputs: list[Path]) -> None:
    import ROOT
    ROOT.gROOT.SetBatch(True)
    first = ROOT.TFile.Open(str(inputs[0]))
    trees = [k.GetName() for k in first.GetListOfKeys()
             if k.GetClassName() == "TTree" and k.GetName() not in RUN_TABLES]
    target = ROOT.TFile.Open(str(output), "RECREATE")
    if not target or target.IsZombie():
        raise MergeError(f"cannot create {output}")
    for name in trees:   # event trees and RunInfo: all inputs, in order
        chain = ROOT.TChain(name)
        for path in inputs:
            chain.Add(str(path))
        target.cd()
        merged = chain.CloneTree(-1, "fast")
        merged.Write()
    for name in RUN_TABLES:   # once
        target.cd()
        first.Get(name).CloneTree(-1, "fast").Write()
    target.Close()
    first.Close()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("output", type=Path)
    parser.add_argument("inputs", type=Path, nargs="+")
    parser.add_argument("--force", action="store_true", help="overwrite an existing output file")
    args = parser.parse_args()
    if args.output.exists() and not args.force:
        print(f"merge_outputs: {args.output} exists (use --force to overwrite)", file=sys.stderr)
        return 1
    if any(args.output.resolve() == p.resolve() for p in args.inputs if p.exists()):
        print("merge_outputs: the output must not be one of the inputs", file=sys.stderr)
        return 1
    try:
        notes = check(args.inputs)
        for note in notes:
            print(f"note: {note}")
        merge(args.output, args.inputs)
    except MergeError as error:
        print(f"merge_outputs: {error}", file=sys.stderr)
        return 1
    print(f"merged {len(args.inputs)} files into {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

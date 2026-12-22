#!/usr/bin/env python3
"""Compare two COCOA output files produced with the same configuration and seed.

Regression check for code changes:
- Branches present in both event trees must agree event by event (floats
  exactly, NaN == NaN) and have the same type. A branch of the reference that
  is missing in the candidate is a difference; a branch that is new in the
  candidate is reported.
- Truth-graph edges (node_edge_start, node_edge_end, and any further common
  node_edge_* column as an edge attribute) are compared per event as
  multisets (duplicates count), after checking that both files store them
  with the same types and that every endpoint is a valid node row. Against a
  schema-1 reference they are compared as sets, because schema 1 stored
  duplicates. --ignore must name both endpoints or neither (issue #159).
- The run-level trees are compared: Materials and Volumes completely, RunInfo
  except for provenance that differs by nature (PROVENANCE: host, times,
  paths, git commit, command line). The configuration is compared without its
  output paths. Fields new in the candidate are reported. Every RunInfo row is
  compared and the row counts must agree; a file with more than one row (e.g.
  merged with hadd) is reported, as its event and geometry indices are not
  checked (#124).
- If the reference uses output schema version 1 (primary_photon_* branches)
  and the candidate version 2, the former photon branches are compared with
  the corresponding particle_* columns, and the former conversion legs with
  the primary-photon legs of conv_el_*. Branches that schema 2 changes on
  purpose (LEGACY_REMAPPED) are then checked only through this mapping, and
  the branches schema 2 removed (LEGACY_REMOVED) are not reported as missing.

Usage:
    python3 util/compare_outputs.py REFERENCE.root CANDIDATE.root [--tree Out_Tree] [--ignore NAME ...]

--ignore names event-tree branches or RunInfo fields that are not compared.

Exits with status 1 if a compared quantity differs, 2 for invalid input.
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from dataclasses import dataclass

import awkward as ak
import numpy as np
import uproot

# Schema 1 photon branch -> schema 2 particle_* column (indexed by primary_photon_particle_idx).
LEGACY_PHOTON_MAP = {
    "energy": "particle_e",
    "eta": "particle_eta",
    "phi": "particle_phi",
    "prod_x": "particle_prod_x",
    "prod_y": "particle_prod_y",
    "prod_z": "particle_prod_z",
    "end_x": "particle_end_x",
    "end_y": "particle_end_y",
    "end_z": "particle_end_z",
    "path_length": "particle_track_length",
    "termination_process_type": "particle_end_process_type",
    "termination_process_subtype": "particle_end_process_subtype",
    "track_id": "particle_g4_track_id",
}

# Common branches that schema 2 changes on purpose (docs/output_schema.md,
# "Changes from schema version 1"). Against a schema-1 reference they are
# checked by the mapping in compare() instead of being compared raw.
LEGACY_REMAPPED = {
    # conv_el_* also holds secondary-photon legs; compared via the primary-photon legs.
    "conv_el_q", "conv_el_px", "conv_el_py", "conv_el_pz",
    # Attributed to the outermost recorded leg, which can be a secondary-photon leg.
    "cell_conv_el_idx",
    # Schema 1 relied on Geant4 tracking the primaries in reverse order.
    "node_final_state_idx",
    # Schema 1 computed the azimuth with atan(py/px) (fixed: atan2).
    "particle_isIso",
}

# Schema-1 branches that schema 2 removed (replaced as documented).
def legacy_removed(branch: str) -> bool:
    return branch.startswith(("primary_photon_", "nucl_int_")) or branch in (
        "conv_el_primary_photon_idx", "conv_el_prod_x", "conv_el_prod_y", "conv_el_prod_z")

# RunInfo fields that differ between two runs of the same configuration and seed.
PROVENANCE = {"command_line", "config_path", "output_path", "macro_path", "start_time_utc", "end_time_utc", "host",
              "cocoa_git_commit", "cocoa_git_describe", "cocoa_git_dirty"}
# Configuration keys that only name output files.
CONFIG_PATH_KEYS = ("Output_file_path", "Geometry_json_path", "Geometry_gdml_path")


@dataclass
class Output:
    path: str
    arrays: ak.Array
    run_level: dict          # tree name -> {branch: numpy array}, empty if absent


def load(path: str, tree: str) -> Output:
    # Avoid the default asynchronous fsspec source for these local files.
    f = uproot.open(path, handler=uproot.source.file.MultithreadedFileSource)
    names = [k.split(";")[0] for k in f.keys()]
    run_level = {name: f[name].arrays(library="np") for name in ("RunInfo", "Materials", "Volumes") if name in names}
    t = f[tree]
    return Output(path, t.arrays(library="ak"), run_level)


def equal(x: ak.Array, y: ak.Array) -> bool:
    if len(x) != len(y) or x.ndim != y.ndim:
        return False
    # Compare the list lengths at every depth, not just the first: for
    # vector<vector<...>> branches a differing inner length would otherwise
    # make the element-wise comparison raise instead of reporting a difference.
    for depth in range(1, x.ndim):
        if not ak.all(ak.num(x, axis=depth) == ak.num(y, axis=depth)):
            return False
    # Same structure at every depth: the flattened values line up one to one.
    fx = np.asarray(ak.flatten(x, axis=None))
    fy = np.asarray(ak.flatten(y, axis=None))
    same = fx == fy
    if np.issubdtype(fx.dtype, np.floating) and np.issubdtype(fy.dtype, np.floating):
        same = same | (np.isnan(fx) & np.isnan(fy))
    return bool(np.all(same))


def leaf_dtype(array: ak.Array) -> str:
    return str(ak.flatten(array, axis=None).layout.dtype) if array.ndim > 1 else str(np.asarray(array).dtype)


def edge_multisets(arrays: ak.Array, via_node_idx: bool = False, attributes: tuple = ()) -> tuple[list[Counter], int]:
    """Per event, the multiset of (start, end) edges, and the number of invalid endpoints.

    Schema 1 stored the endpoints as positions in the internal list of
    interesting particles, schema 2 stores node_* rows. With via_node_idx, the
    node rows are mapped through node_idx (the interesting-particle position of
    each node row) into the schema-1 numbering. An endpoint outside the node
    table (including -1) is counted as invalid and never mapped.
    """
    starts = ak.to_list(arrays["node_edge_start"])
    ends = ak.to_list(arrays["node_edge_end"])
    # Further edge columns (attributes of an edge) are part of its key.
    extra = [ak.to_list(arrays[k]) for k in attributes]
    n_nodes = ak.to_list(ak.num(arrays["node_pdg_id"], axis=1)) if "node_pdg_id" in arrays.fields else [None] * len(starts)
    node_idx = ak.to_list(arrays["node_idx"]) if via_node_idx else None
    result, invalid = [], 0
    for i, (s, e) in enumerate(zip(starts, ends)):
        edges = Counter()
        # Unequal start/end lengths: the unmatched endpoints are invalid.
        invalid += abs(len(s) - len(e))
        for j, (x, y) in enumerate(zip(s, e)):
            if n_nodes[i] is not None and not (0 <= x < n_nodes[i] and 0 <= y < n_nodes[i]):
                invalid += 1
                continue
            key = (node_idx[i][x], node_idx[i][y]) if via_node_idx else (x, y)
            edges[key + tuple(column[i][j] for column in extra)] += 1
        result.append(edges)
    return result, invalid


def normalized_config(text: str):
    try:
        config = json.loads(text)
    except (json.JSONDecodeError, TypeError):
        return text
    for key in CONFIG_PATH_KEYS:
        config.pop(key, None)
    return config


def compare_run_level(ref: Output, new: Output, failures: list, ignore: set = frozenset()) -> None:
    print("Run-level trees")
    if not ref.run_level:
        print("  reference has no run-level trees (schema 1): not compared")
        return
    for name in ("Materials", "Volumes"):
        r, n = ref.run_level.get(name), new.run_level.get(name)
        if r is None or n is None:
            print(f"  {name} missing in the {'candidate' if n is None else 'reference'}")
            failures.append(name)
            continue
        differing = [k for k in r if k not in n or r[k].dtype != n[k].dtype or len(r[k]) != len(n[k])
                     or not np.array_equal(r[k], n[k])]
        differing += [k for k in n if k not in r]
        print(f"  {name}: {len(r[next(iter(r))]) if r else 0} rows, {'identical' if not differing else 'differs in ' + ', '.join(differing)}")
        failures += [f"{name}.{k}" for k in differing]
    r, n = ref.run_level.get("RunInfo"), new.run_level.get("RunInfo")
    if r is None or n is None:
        print(f"  RunInfo missing in the {'candidate' if n is None else 'reference'}")
        failures.append("RunInfo")
        return
    # A file from before fingerprint version 2 (issue #171) is compared through
    # geometry_fingerprint_v1, which the newer file also records.
    # Both files must be complete before the older digest is used in its place:
    # it hid that the newer file had no geometry_fingerprint (issue #295).
    version_fields = ("geometry_fingerprint_version", "geometry_fingerprint_v1")
    complete = True
    for side, info in (("reference", r), ("candidate", n)):
        lost = [k for k in version_fields if k not in info]
        lost = ["geometry_fingerprint"] * ("geometry_fingerprint" not in info) + lost * (len(lost) == 1)
        for k in lost:
            if k not in ignore:
                print(f"  RunInfo.{k} missing in the {side}: incomplete geometry fingerprint")
                failures.append(f"RunInfo.{k} missing in the {side}")
        complete = complete and not lost
    versioned = tuple(version_fields[0] in info for info in (r, n))
    if complete and versioned[0] != versioned[1]:
        r, n = dict(r), dict(n)
        newer = n if versioned[1] else r
        newer["geometry_fingerprint"] = newer["geometry_fingerprint_v1"]
        print("  geometry_fingerprint compared with the version-1 algorithm (one file predates version 2)")
        for k in version_fields:
            newer.pop(k)
    # Every row is compared; only element 0 was compared before (issue #159).
    rows = {side: {len(v) for v in info.values()} for side, info in (("reference", r), ("candidate", n))}
    if any(len(counts) != 1 for counts in rows.values()) or rows["reference"] != rows["candidate"]:
        print(f"  RunInfo row counts differ: reference {sorted(rows['reference'])}, candidate {sorted(rows['candidate'])}")
        failures.append("RunInfo rows")
        return
    n_rows = rows["reference"].pop()
    if n_rows != 1:
        print(f"  RunInfo has {n_rows} rows in both files (merged outputs?): every row is compared, but the event and "
              "geometry indices of merged files are not checked (#124)")
    differing, missing = [], []
    for k in sorted(r):
        if k in PROVENANCE or k in ignore:
            continue
        if k not in n:
            missing.append(k)
            continue
        if r[k].dtype != n[k].dtype:
            same = False
        elif k == "config_json":
            same = all(normalized_config(str(x)) == normalized_config(str(y)) for x, y in zip(r[k], n[k]))
        else:
            same = np.array_equal(r[k], n[k])
        if not same:
            differing.append(k)
    new_fields = sorted(set(n) - set(r))
    print(f"  RunInfo: {len(set(r) - PROVENANCE - set(ignore))} fields compared (provenance{' and --ignore' if set(r) & set(ignore) else ''} skipped), "
          f"{'identical' if not differing else 'differs in ' + ', '.join(differing)}")
    if missing:
        print(f"  RunInfo fields missing in the candidate: {', '.join(missing)}")
    if new_fields:
        print(f"  RunInfo fields new in the candidate: {', '.join(new_fields)}")
    failures += [f"RunInfo.{k}" for k in differing + missing]


def compare(ref: Output, new: Output, ignore: set) -> list[str]:
    failures: list[str] = []
    ref_keys, new_keys = set(ref.arrays.fields), set(new.arrays.fields)
    r, n = ref.arrays, new.arrays

    if len(r) != len(n):
        print(f"Different number of events: {len(r)} vs {len(n)}")
        return ["number of events"]

    legacy = "primary_photon_particle_idx" in ref_keys and "particle_end_x" in new_keys

    common = sorted((ref_keys & new_keys) - ignore)
    # The two endpoints are compared together, as edges; one alone has no
    # meaning, so ignoring only one of them would leave the other unchecked
    # (issue #159).
    endpoints = ("node_edge_start", "node_edge_end")
    ignored_endpoints = [k for k in endpoints if k in ignore]
    if len(ignored_endpoints) == 1:
        print(f"--ignore {ignored_endpoints[0]} without the other endpoint: ignore both node_edge_start and "
              "node_edge_end, or neither")
        failures.append("node_edge_*: partial --ignore")
    use_edges = all(k in common for k in endpoints)
    edges = [k for k in common if k.startswith("node_edge_")] if use_edges else []
    # Schema 1 -> 2: branches whose rows or meaning changed on purpose are not
    # compared raw. They are checked through the mapping below instead.
    remapped = [k for k in common if legacy and k in LEGACY_REMAPPED]
    compared = [k for k in common if k not in edges and k not in remapped]
    differing, retyped = [], []
    for k in compared:
        if leaf_dtype(r[k]) != leaf_dtype(n[k]):
            retyped.append(k)
        elif not equal(r[k], n[k]):
            differing.append(k)
    print(f"{len(compared)} common branches compared, {len(compared) - len(differing) - len(retyped)} identical")
    for k in differing:
        print(f"  differs: {k}")
    for k in retyped:
        print(f"  type changed: {k} ({leaf_dtype(r[k])} -> {leaf_dtype(n[k])})")
    failures += differing + retyped
    if remapped:
        print(f"{len(remapped)} branches changed by schema 2, checked below: {', '.join(remapped)}")

    missing = sorted(k for k in ref_keys - new_keys - ignore if not (legacy and legacy_removed(k)))
    added = sorted(new_keys - ref_keys - ignore)
    if missing:
        print(f"{len(missing)} branches of the reference missing in the candidate: {', '.join(missing[:12])}"
              + (" ..." if len(missing) > 12 else ""))
        failures += [f"missing: {k}" for k in missing]
    if added:
        print(f"{len(added)} branches new in the candidate: {', '.join(added[:12])}" + (" ..." if len(added) > 12 else ""))

    if edges:
        # Same types first: the multisets compare numerically equal integer and
        # floating values as equal keys (issue #159).
        edge_retyped = [k for k in edges if leaf_dtype(r[k]) != leaf_dtype(n[k])]
        for k in edge_retyped:
            print(f"  type changed: {k} ({leaf_dtype(r[k])} -> {leaf_dtype(n[k])})")
        failures += edge_retyped
        attributes = tuple(k for k in edges if k not in endpoints)
        if attributes:
            print(f"edge attributes compared with their edges: {', '.join(attributes)}")
        # Against a schema-1 reference, bring the candidate's node-row endpoints
        # into the schema-1 numbering first (node_idx is compared raw above).
        normalize = legacy and "node_idx" in n.fields
        ref_edges, ref_invalid = edge_multisets(r, attributes=attributes)
        new_edges, new_invalid = edge_multisets(n, via_node_idx=normalize, attributes=attributes)
        if legacy:
            # Schema 1 stored duplicate edges (docs/output_schema.md); compare as sets.
            ref_edges = [set(e) for e in ref_edges]
            new_edges = [set(e) for e in new_edges]
        same_edges = ref_edges == new_edges and ref_invalid == 0 and new_invalid == 0
        n_ref = int(ak.sum(ak.num(r["node_edge_start"])))
        n_new = int(ak.sum(ak.num(n["node_edge_start"])))
        numbering = ", candidate mapped through node_idx" if normalize else ""
        print(f"truth-graph edges identical ({'as sets' if legacy else 'as multisets'}): {same_edges} ({n_ref} vs {n_new} stored edges{numbering}; "
              f"invalid endpoints {ref_invalid} vs {new_invalid})")
        if not same_edges:
            failures.append("node_edge_*")

    compare_run_level(ref, new, failures, ignore)

    if legacy:
        print("Schema 1 -> 2 mapping")

        def usable(old_names, new_names):
            """A mapping is checked unless one of its names is ignored. Missing columns are differences."""
            if (set(old_names) | set(new_names)) & ignore:
                return False
            absent = [k for k in old_names if k not in ref_keys] + [k for k in new_names if k not in new_keys]
            if absent:
                print(f"  missing for the schema-1 mapping: {', '.join(absent)}")
                failures.extend(f"missing: {k}" for k in absent if f"missing: {k}" not in failures)
                return False
            return True

        # Links are checked per event before they are used as indices: a
        # negative index would silently select the last row and could make a
        # corrupt association compare equal, a too large one raised IndexError
        # (issue #184). A bad link is a named failure; the mappings that need
        # it are skipped.
        def rows_of(arrays, prefix, prefer=()):
            names = [k for k in prefer if k in arrays.fields] + [k for k in arrays.fields if k.startswith(prefix)]
            return ak.num(arrays[names[0]], axis=1) if names else None

        def link_ok(arrays, name, side, upper, lower):
            if name not in arrays.fields or upper is None:
                return True
            index = arrays[name]
            ok = len(index) == 0 or bool(ak.all((index >= lower) & (index < upper), axis=None))
            if not ok:
                print(f"  {name} ({side}) has links outside [{lower}, rows) in some event")
                failures.append(f"invalid link: {name} ({side})")
            return ok

        n_particles = rows_of(n, "particle_", ("particle_pdgid",))
        n_vertices = rows_of(n, "conv_vtx_", ("conv_vtx_in_particle_idx",))
        n_new_legs = rows_of(n, "conv_el_", ("conv_el_vtx_idx",))
        n_ref_legs = rows_of(r, "conv_el_", ("conv_el_primary_photon_idx",))
        photons_ok = link_ok(r, "primary_photon_particle_idx", "reference", n_particles, 0)
        legs_ok = (link_ok(n, "conv_el_vtx_idx", "candidate", n_vertices, 0)
                   & link_ok(n, "conv_vtx_in_particle_idx", "candidate", n_particles, -1))
        cells_ok = (link_ok(r, "cell_conv_el_idx", "reference", n_ref_legs, -1)
                    & link_ok(n, "cell_conv_el_idx", "candidate", n_new_legs, -1))

        idx = r["primary_photon_particle_idx"] if photons_ok else None
        for old, column in LEGACY_PHOTON_MAP.items():
            if not usable(["primary_photon_" + old], [column]) or idx is None:
                continue
            ok = equal(r["primary_photon_" + old], n[column][idx])
            print(f"  primary_photon_{old} == {column}: {ok}")
            if not ok:
                failures.append(f"primary_photon_{old}")
        if usable(["primary_photon_converted"], ["particle_end_process_type", "particle_end_process_subtype"]) and idx is not None:
            converted = (n["particle_end_process_type"][idx] == 2) & (n["particle_end_process_subtype"][idx] == 14)
            ok = equal(r["primary_photon_converted"], ak.values_astype(converted, np.int32))
            print(f"  primary_photon_converted == ended by conversion: {ok}")
            if not ok:
                failures.append("primary_photon_converted")

        leg_columns = ["conv_vtx_in_particle_idx", "conv_el_vtx_idx"]
        primary_leg = None
        if legs_ok and not [k for k in leg_columns if k not in new_keys]:
            primary_leg = n["conv_vtx_in_particle_idx"][n["conv_el_vtx_idx"]] >= 0
        for c in ("q", "px", "py", "pz"):
            if not usable(["conv_el_" + c], ["conv_el_" + c] + leg_columns) or primary_leg is None:
                continue
            ok = equal(r["conv_el_" + c], n["conv_el_" + c][primary_leg])
            print(f"  conv_el_{c} == primary-photon legs: {ok}")
            if not ok:
                failures.append(f"conv_el_{c} (legacy)")
        if usable(["conv_el_primary_photon_idx"], leg_columns) and primary_leg is not None:
            ok = equal(r["conv_el_primary_photon_idx"], n["conv_vtx_in_particle_idx"][n["conv_el_vtx_idx"]][primary_leg])
            print(f"  conv_el_primary_photon_idx == conv_vtx_in_particle_idx: {ok}")
            if not ok:
                failures.append("conv_el_primary_photon_idx (legacy)")
        for c in "xyz":
            if not usable([f"conv_el_prod_{c}"], [f"conv_vtx_{c}"] + leg_columns) or primary_leg is None:
                continue
            ok = equal(r[f"conv_el_prod_{c}"], n[f"conv_vtx_{c}"][n["conv_el_vtx_idx"]][primary_leg])
            print(f"  conv_el_prod_{c} == conv_vtx_{c}: {ok}")
            if not ok:
                failures.append(f"conv_el_prod_{c} (legacy)")

        if "cell_conv_el_idx" in r.fields and "cell_conv_el_idx" in n.fields and "cell_conv_el_idx" not in ignore and primary_leg is not None and cells_ok:
            # Schema-1 leg k is the k-th primary-photon leg in schema 2. The energy
            # attributed to primary-photon legs is unchanged, so a cell that had a
            # value keeps it unless the shower of a secondary-photon leg (absent in
            # schema 1) deposits more in the cell. It can neither become -1 nor
            # move to another primary-photon leg. A cell without a schema-1 value
            # can only gain a secondary-photon leg.
            leg_rows = ak.local_index(n["conv_el_vtx_idx"])[primary_leg]
            ref_cell = r["cell_conv_el_idx"]
            new_cell = n["cell_conv_el_idx"]
            ok = bool(ak.all(ak.num(ref_cell) == ak.num(new_cell)))
            n_had = kept = to_secondary = gained = gained_primary = 0
            for is_primary, rows, rc, nc in zip(primary_leg, leg_rows, ref_cell, new_cell) if ok else ():
                is_primary, rows, rc, nc = np.asarray(is_primary), np.asarray(rows), np.asarray(rc), np.asarray(nc)
                had = rc >= 0
                n_had += int(had.sum())
                new_value = (~had) & (nc >= 0)
                gained += int(new_value.sum())
                if new_value.any():
                    if nc[new_value].max() >= len(is_primary):
                        ok = False
                        continue
                    gained_primary += int(is_primary[nc[new_value]].sum())
                if not had.any():
                    continue
                if rc[had].max() >= len(rows) or (nc[had] < 0).any() or nc[had].max() >= len(is_primary):
                    ok = False
                    continue
                same = nc[had] == rows[rc[had]]
                secondary = ~is_primary[nc[had]]
                kept += int(same.sum())
                to_secondary += int(secondary.sum())
                if not np.all(same | secondary):
                    ok = False
            ok = ok and gained_primary == 0
            print(f"  cell_conv_el_idx consistent with schema 1: {ok} ({n_had} cells with a value: "
                  f"{kept} unchanged, {to_secondary} now a secondary-photon leg; "
                  f"{gained} cells newly attributed, {gained_primary} of them to a primary-photon leg)")
            if not ok:
                failures.append("cell_conv_el_idx (legacy)")

        if "node_final_state_idx" in r.fields and "node_final_state_idx" in n.fields and "node_final_state_idx" not in ignore:
            # Same nodes linked, each to a particle_* row of its own PDG ID. The
            # row itself may differ where schema 1 relied on the tracking order.
            # Schema 1 could store links outside the particle table when a
            # generator particle had no Geant4 primary; its other links in that
            # event are then shifted as well. Such events are skipped (counted).
            ref_fs, new_fs = r["node_final_state_idx"], n["node_final_state_idx"]
            ok = bool(ak.all(ak.num(ref_fs) == ak.num(new_fs)))
            n_skipped = 0
            n_moved = -1
            if ok:
                n_particles = ak.num(n["particle_pdgid"], axis=1)
                broken = ak.any(ref_fs >= n_particles, axis=1)
                n_skipped = int(ak.sum(broken))
                ref_ok, new_ok = ref_fs[~broken], new_fs[~broken]
                linked = new_ok >= 0
                ok = (bool(ak.all((ref_ok >= 0) == linked))
                      and bool(ak.all((new_fs >= -1) & (new_fs < n_particles)))
                      and bool(ak.all(n["node_pdg_id"][~broken][linked] == n["particle_pdgid"][~broken][new_ok[linked]])))
                n_moved = int(ak.sum((ref_ok != new_ok) & linked)) if ok else -1
            print(f"  node_final_state_idx links the same nodes to particles of the same PDG ID: {ok} "
                  f"({n_moved} links to another particle row; {n_skipped} events skipped because schema 1 "
                  f"linked outside the particle table)")
            if not ok:
                failures.append("node_final_state_idx (legacy)")

        if "particle_isIso" in r.fields and "particle_isIso" in n.fields and "particle_isIso" not in ignore:
            # Intended change (atan2 fix); reported, not a failure.
            ok = bool(ak.all(ak.num(r["particle_isIso"]) == ak.num(n["particle_isIso"])))
            n_changed = int(ak.sum(r["particle_isIso"] != n["particle_isIso"])) if ok else -1
            n_total = int(ak.sum(ak.num(n["particle_isIso"])))
            print(f"  particle_isIso same rows: {ok} ({n_changed} of {n_total} values changed by the atan2 fix)")
            if not ok:
                failures.append("particle_isIso (legacy)")
    return failures


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("reference")
    parser.add_argument("candidate")
    parser.add_argument("--tree", default="Out_Tree")
    parser.add_argument("--ignore", nargs="*", default=[],
                        help="event-tree branches or RunInfo fields not to compare (also skips their legacy checks)")
    args = parser.parse_args()

    ref, new = load(args.reference, args.tree), load(args.candidate, args.tree)
    if "primary_photon_particle_idx" in new.arrays.fields and "particle_end_x" in ref.arrays.fields:
        print("The candidate uses output schema 1 and the reference schema 2: pass the schema-1 file as REFERENCE.")
        return 2
    failures = compare(ref, new, set(args.ignore))
    print("\nRESULT:", "identical" if not failures else f"{len(failures)} differences")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""Compare two COCOA output files produced with the same configuration and seed.

Regression check for code changes: branches present in both files must agree
event by event (floats exactly, NaN == NaN). Truth-graph edges are compared as
sets. If the reference file uses output schema version 1 (primary_photon_*
branches) and the candidate uses version 2, the former photon branches are
also compared with the corresponding particle_* columns, and the former
conversion legs with the primary-photon legs of conv_el_*. Common branches that
schema 2 changes on purpose (LEGACY_REMAPPED) are then checked only through
this mapping, so that a correct schema-2 file compares as identical.

Usage:
    python3 util/compare_outputs.py REFERENCE.root CANDIDATE.root [--tree Out_Tree] [--ignore BRANCH ...]

Exits with status 1 if a compared quantity differs.
"""

from __future__ import annotations

import argparse
import sys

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
# checked by the mapping in main() instead of being compared raw.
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


def edge_sets(arrays: ak.Array, via_node_idx: bool = False) -> list[set]:
    """Per event, the set of (start, end) edges.

    Schema 1 stored the endpoints as positions in the internal list of
    interesting particles, schema 2 stores node_* rows. With via_node_idx, the
    node rows are mapped through node_idx (the interesting-particle position of
    each node row) into the schema-1 numbering.
    """
    starts = ak.to_list(arrays["node_edge_start"])
    ends = ak.to_list(arrays["node_edge_end"])
    if not via_node_idx:
        return [set(zip(s, e)) for s, e in zip(starts, ends)]
    node_idx = ak.to_list(arrays["node_idx"])
    return [{(n[a], n[b]) for a, b in zip(s, e)} for s, e, n in zip(starts, ends, node_idx)]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("reference")
    parser.add_argument("candidate")
    parser.add_argument("--tree", default="Out_Tree")
    parser.add_argument("--ignore", nargs="*", default=[], help="branches not to compare")
    args = parser.parse_args()

    # Avoid the default asynchronous fsspec source for these local files.
    source = uproot.source.file.MultithreadedFileSource
    ref_tree = uproot.open(args.reference, handler=source)[args.tree]
    new_tree = uproot.open(args.candidate, handler=source)[args.tree]
    ref = ref_tree.arrays(library="ak")
    new = new_tree.arrays(library="ak")
    failures = []

    if ref_tree.num_entries != new_tree.num_entries:
        print(f"Different number of events: {ref_tree.num_entries} vs {new_tree.num_entries}")
        return 1

    legacy = "primary_photon_particle_idx" in ref_tree.keys() and "particle_end_x" in new_tree.keys()

    common = sorted(set(ref_tree.keys()) & set(new_tree.keys()) - set(args.ignore))
    edges = [k for k in common if k.startswith("node_edge_")]
    # Schema 1 -> 2: branches whose rows or meaning changed on purpose are not
    # compared raw. They are checked through the mapping below instead.
    remapped = [k for k in common if legacy and k in LEGACY_REMAPPED]
    compared = [k for k in common if k not in edges and k not in remapped]
    differing = [k for k in compared if not equal(ref[k], new[k])]
    print(f"{len(compared)} common branches compared, {len(compared) - len(differing)} identical")
    for k in differing:
        print(f"  differs: {k}")
    failures += differing
    if remapped:
        print(f"{len(remapped)} branches changed by schema 2, checked below: {', '.join(remapped)}")

    if len(edges) == 2:
        # Against a schema-1 reference, bring the candidate's node-row endpoints
        # into the schema-1 numbering first (node_idx is compared raw above).
        normalize = legacy and "node_idx" in new.fields
        same_edges = edge_sets(ref) == edge_sets(new, via_node_idx=normalize)
        n_ref = int(ak.sum(ak.num(ref["node_edge_start"])))
        n_new = int(ak.sum(ak.num(new["node_edge_start"])))
        numbering = ", candidate mapped through node_idx" if normalize else ""
        print(f"truth-graph edge sets identical: {same_edges} ({n_ref} vs {n_new} stored edges{numbering})")
        if not same_edges:
            failures.append("node_edge_*")

    only_ref = sorted(set(ref_tree.keys()) - set(new_tree.keys()))
    only_new = sorted(set(new_tree.keys()) - set(ref_tree.keys()))
    print(f"{len(only_ref)} branches only in the reference, {len(only_new)} only in the candidate")

    if legacy:
        print("Schema 1 -> 2 mapping")
        idx = ref["primary_photon_particle_idx"]
        for old, column in LEGACY_PHOTON_MAP.items():
            ok = equal(ref["primary_photon_" + old], new[column][idx])
            print(f"  primary_photon_{old} == {column}: {ok}")
            if not ok:
                failures.append(f"primary_photon_{old}")
        converted = (new["particle_end_process_type"][idx] == 2) & (new["particle_end_process_subtype"][idx] == 14)
        ok = equal(ref["primary_photon_converted"], ak.values_astype(converted, np.int32))
        print(f"  primary_photon_converted == ended by conversion: {ok}")
        if not ok:
            failures.append("primary_photon_converted")

        primary_leg = new["conv_vtx_in_particle_idx"][new["conv_el_vtx_idx"]] >= 0
        for c in ("q", "px", "py", "pz"):
            ok = equal(ref["conv_el_" + c], new["conv_el_" + c][primary_leg])
            print(f"  conv_el_{c} == primary-photon legs: {ok}")
            if not ok:
                failures.append(f"conv_el_{c} (legacy)")
        ok = equal(ref["conv_el_primary_photon_idx"],
                   new["conv_vtx_in_particle_idx"][new["conv_el_vtx_idx"]][primary_leg])
        print(f"  conv_el_primary_photon_idx == conv_vtx_in_particle_idx: {ok}")
        for c in "xyz":
            ok_c = equal(ref[f"conv_el_prod_{c}"], new[f"conv_vtx_{c}"][new["conv_el_vtx_idx"]][primary_leg])
            print(f"  conv_el_prod_{c} == conv_vtx_{c}: {ok_c}")
            ok = ok and ok_c
        if not ok:
            failures.append("conversion vertex (legacy)")

        if "cell_conv_el_idx" in ref.fields and "cell_conv_el_idx" in new.fields:
            # Schema-1 leg k is the k-th primary-photon leg in schema 2. The energy
            # attributed to primary-photon legs is unchanged, so a cell that had a
            # value keeps it unless the shower of a secondary-photon leg (absent in
            # schema 1) deposits more in the cell. It can neither become -1 nor
            # move to another primary-photon leg.
            leg_rows = ak.local_index(new["conv_el_vtx_idx"])[primary_leg]
            ref_cell = ref["cell_conv_el_idx"]
            new_cell = new["cell_conv_el_idx"]
            ok = bool(ak.all(ak.num(ref_cell) == ak.num(new_cell)))
            n_had = kept = to_secondary = gained = 0
            for is_primary, rows, r, c in zip(primary_leg, leg_rows, ref_cell, new_cell) if ok else ():
                is_primary, rows, r, c = np.asarray(is_primary), np.asarray(rows), np.asarray(r), np.asarray(c)
                had = r >= 0
                n_had += int(had.sum())
                gained += int(((~had) & (c >= 0)).sum())
                if not had.any():
                    continue
                if r[had].max() >= len(rows) or (c[had] < 0).any():
                    ok = False
                    continue
                same = c[had] == rows[r[had]]
                secondary = ~is_primary[c[had]]
                kept += int(same.sum())
                to_secondary += int(secondary.sum())
                if not np.all(same | secondary):
                    ok = False
            print(f"  cell_conv_el_idx consistent with schema 1: {ok} ({n_had} cells with a value: "
                  f"{kept} unchanged, {to_secondary} now a secondary-photon leg; "
                  f"{gained} cells newly attributed)")
            if not ok:
                failures.append("cell_conv_el_idx (legacy)")

        if "node_final_state_idx" in ref.fields and "node_final_state_idx" in new.fields:
            # Same nodes linked, each to a particle_* row of its own PDG ID. The
            # row itself may differ where schema 1 relied on the tracking order.
            ref_fs, new_fs = ref["node_final_state_idx"], new["node_final_state_idx"]
            ok = bool(ak.all(ak.num(ref_fs) == ak.num(new_fs)))
            if ok:
                linked = new_fs >= 0
                ok = bool(ak.all((ref_fs >= 0) == linked)) and bool(
                    ak.all(new["node_pdg_id"][linked] == new["particle_pdgid"][new_fs[linked]]))
            n_moved = int(ak.sum(ref_fs != new_fs)) if ok else -1
            print(f"  node_final_state_idx links the same nodes to particles of the same PDG ID: {ok} "
                  f"({n_moved} links to a different row)")
            if not ok:
                failures.append("node_final_state_idx (legacy)")

        if "particle_isIso" in ref.fields and "particle_isIso" in new.fields:
            # Intended change (atan2 fix); reported, not a failure.
            ok = bool(ak.all(ak.num(ref["particle_isIso"]) == ak.num(new["particle_isIso"])))
            n_changed = int(ak.sum(ref["particle_isIso"] != new["particle_isIso"])) if ok else -1
            n_total = int(ak.sum(ak.num(new["particle_isIso"])))
            print(f"  particle_isIso same rows: {ok} ({n_changed} of {n_total} values changed by the atan2 fix)")
            if not ok:
                failures.append("particle_isIso (legacy)")

    print("\nRESULT:", "identical" if not failures else f"{len(failures)} differences")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())

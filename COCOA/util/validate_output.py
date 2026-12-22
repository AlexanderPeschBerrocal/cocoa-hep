#!/usr/bin/env python3
"""Check a COCOA output file against output schema version 2.

Checks every table of the event tree (equal lengths within each table, every
index branch in range), the run-level trees, and the physics consistency of
the truth record described in docs/output_schema.md, then prints a short
summary of the content.

Checks that fail because of a defect with an open issue (KNOWN_DEFECTS) are
reported as "KNOWN" with the issue number and do not change the exit status,
unless --strict is given. Most of these defects only show up in some files
(e.g. events without tracks, high granularity), so a passing known check says
nothing about the issue; remove the entry when the issue is fixed. Exits with
status 1 if any other check fails.

Usage:
    python3 util/validate_output.py OUTPUT.root [--tree Out_Tree] [--strict]

Requires uproot, awkward and numpy (all available in the LCG views).
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from collections import Counter
from dataclasses import dataclass, field

import awkward as ak
import numpy as np
import uproot

TRUTH_TABLES = ("particle", "conv_vtx", "conv_el", "nucl_vtx", "nucl_dau", "node")

# Table name -> branch prefix and branches that are not columns of the table.
# particle_to_node_* has one row per particle but nested contents; it is
# checked separately.
TABLE_EXCLUDE = {
    "node": ("node_edge_",),
    "particle": ("particle_to_node_",),
    "cell": ("cell_to_cell_edge_", "cell_pflow_object_idx"),
    "track": ("track_to_cell_edge_",),
    "topo": ("topo_jet_", "topo_number_of_clusters"),
    "pflow": ("pflow_jet_",),
}
# Jet tables: <prefix>_jet_{pt,eta,phi,m} and the constituent table they index.
JETS = {"true": "particle", "topo": "topo", "pflow": "pflow"}

# Check name -> (open issue, files it applies to). These checks are expected to
# fail until the issue is fixed; "high_granularity" restricts the exemption to
# high-granularity files (Low_Tree/High_Tree), elsewhere the check fails normally.
KNOWN_DEFECTS = {
    "cell_pflow_object_idx has one row per cell": ("#37", "all"),
    "topo_* has one row per cell_topo_idx label": ("#15", "high_granularity"),
    "topo_jet_constituents_jetIndex has one row per topo_* row": ("#15", "high_granularity"),
}

# Columns the checks read without testing for them, by the tables that must be
# present (have rows in this tree, or in the companion tree for conv_el) for
# the column to be read, and whether High_Tree is exempt. A file without one
# of them is reported by name before the other checks (issue #160): before,
# awkward raised FieldNotFoundError in the middle of the checks.
# tests/test_output_tools.py checks that this list covers every such read.
REQUIRED_COLUMNS = {
    **{f"particle_{k}": (("particle",), False) for k in (
        "pdgid", "e", "pt", "eta", "phi", "calo_e", "end_e", "end_in_tracker", "end_material_idx",
        "end_volume_idx", "end_process_type", "end_process_subtype", "n_scatters_tracker")},
    **{f"node_{k}": (("node",), False) for k in ("pdg_id", "pt", "eta", "phi", "m", "edge_start", "edge_end")},
    "particle_truth_node_idx": (("particle", "node"), False),
    "node_final_state_idx": (("particle", "node"), False),
    **{f"conv_vtx_{k}": (("conv_vtx",), False) for k in (
        "in_particle_idx", "in_pdgid", "in_e", "in_creator_type", "in_creator_subtype", "ep_idx", "em_idx")},
    **{f"conv_el_{k}": (("conv_el",), False) for k in ("vtx_idx", "q", "pdgid", "e")},
    **{f"nucl_vtx_{k}": (("nucl_vtx",), False) for k in (
        "in_particle_idx", "process_subtype", "n_dau_total", "n_dau_charged")},
    "nucl_dau_vtx_idx": (("nucl_dau",), False),
    "cell_parent_idx": (("cell",), False),
    "cell_parent_list": (("cell",), False),
    "cell_layer": (("cell",), False),
    "cell_conv_el_idx": (("cell", "conv_el"), False),
    "cell_topo_idx": (("cell", "topo"), True),
    "track_parent_idx": (("track",), False),
    "supercluster_track": (("supercluster", "track"), False),
    "supercluster_conv_track": (("supercluster", "track"), False),
}

MD5_HEX = re.compile(r"[0-9a-f]{32}")


class Checker:
    def __init__(self, high_granularity: bool = False) -> None:
        self.high_granularity = high_granularity
        self.failures: list[str] = []
        self.known: list[str] = []
        self.passed = 0

    def check(self, condition: bool, message: str, name: str | None = None) -> None:
        issue, applies_to = KNOWN_DEFECTS.get(name or message, (None, None))
        if applies_to == "high_granularity" and not self.high_granularity:
            issue = None
        if condition:
            self.passed += 1
        elif issue:
            self.known.append(f"{message} ({issue})")
            print(f"  KNOWN ({issue}): {message}")
        else:
            self.failures.append(message)
            print(f"  FAIL: {message}")


@dataclass
class Data:
    """Everything the checks read; tests modify it in memory."""
    path: str
    tree: str
    a: ak.Array
    run_info: dict
    materials: dict
    volumes: dict
    n_high_cells: ak.Array | None = None     # cells per event in High_Tree, if present
    keys: list = field(default_factory=list)
    companion_rows: dict = field(default_factory=dict)  # tables stored in the other tree (High_Tree -> Low_Tree)


def load(path: str, tree: str | None = None) -> Data:
    # Read local files directly. The default fsspec source can hang on basket
    # reads in the LCG runtime even though opening the file succeeds.
    f = uproot.open(path, handler=uproot.source.file.MultithreadedFileSource)
    names = [k.split(";")[0] for k in f.keys()]
    if tree is None:
        tree = "Out_Tree" if "Out_Tree" in names else "Low_Tree"
    t = f[tree]
    run_level = {}
    for name in ("RunInfo", "Materials", "Volumes"):
        run_level[name] = f[name].arrays(library="np") if name in names else {}
    n_high = None
    if tree == "Low_Tree" and "High_Tree" in names and "cell_e" in f["High_Tree"].keys():
        n_high = ak.num(f["High_Tree"]["cell_e"].array(library="ak"), axis=1)
    companion = {}
    if tree == "High_Tree" and "Low_Tree" in names:
        # High_Tree cells point into the particle_* and conv_el_* tables of Low_Tree.
        low = f["Low_Tree"]
        for table, branch in (("particle", "particle_pdgid"), ("conv_el", "conv_el_q"), ("track", "track_d0")):
            if branch in low.keys():
                companion[table] = ak.num(low[branch].array(library="ak"), axis=1)
    return Data(path, tree, t.arrays(library="ak"), run_level["RunInfo"], run_level["Materials"], run_level["Volumes"],
                n_high, list(t.keys()), companion)


def table_branches(keys: list[str], table: str) -> list[str]:
    exclude = TABLE_EXCLUDE.get(table, ())
    branches = [k for k in keys if k.startswith(table + "_") and not k.startswith(exclude)]
    if table == "track":
        # track_{x,y,z}_layer_<i> are checked separately (#8).
        branches = [k for k in branches if "_layer_" not in k]
    if table == "topo":
        branches = [k for k in branches if not k.startswith("topo_jet")]
    return branches


def valid_index(index: ak.Array, target_length, lower: int = -1) -> bool:
    """Every value is a whole number in [lower, target_length) of its event.

    Some index branches are stored as floats (cell_parent_list, supercluster_topos,
    particle_to_node_idx), so whole-number values are required explicitly.
    """
    if len(index) == 0:
        return True
    flat_ok = ak.all((index >= lower) & (index < target_length), axis=None)
    values = np.asarray(ak.flatten(index, axis=None))
    integral = not np.issubdtype(values.dtype, np.floating) or bool(np.all(values == np.floor(values)))
    return bool(flat_ok) and integral


def first_failure(ok: ak.Array) -> str:
    """' (first at event E, row R)' for the first False of a per-event boolean array, else ''."""
    for event, row in enumerate(ak.to_list(ok)):
        for index, value in enumerate(row):
            if not value:
                return f" (first at event {event}, row {index})"
    return ""


def run_configuration(run_info: dict, row: int = 0) -> dict | None:
    """The run's configuration from RunInfo.config_json (// comment lines allowed), or None."""
    import re
    try:
        return json.loads(re.sub(r"^\s*//.*$", "", str(run_info["config_json"][row]), flags=re.M))
    except (KeyError, IndexError, ValueError):
        return None


def generator(run_info: dict, row: int = 0) -> str | None:
    """The generator of the run: the last /generator/select in RunInfo.macro_applied
    (COCOA's default is particleGun). None if a nested macro could have changed it."""
    if "macro_applied" not in run_info:
        return None
    selected = "particleGun"
    for line in str(run_info["macro_applied"][row]).splitlines():
        words = line.split()
        if words and words[0] in ("/control/execute", "/control/loop", "/control/foreach"):
            return None
        if len(words) >= 2 and words[0] == "/generator/select":
            selected = words[1]
    return selected


def layer_count(config: dict | None, tree: str) -> int | None:
    """Calorimeter layers addressed by cell_layer in this tree: ECAL plus HCAL layers
    (Detector_granularity), or their sublayers in High_Tree (High_Granularity_detector)."""
    try:
        geometry = config["Geometry_definition"]
        if tree == "High_Tree":
            high = geometry["High_Granularity_detector"]
            return sum(len(layer) for system in ("ECAL", "HCAL") for layer in high["Number_of_pixels_" + system])
        return sum(len(geometry["Detector_granularity"]["Number_of_pixels_" + system]) for system in ("ECAL", "HCAL"))
    except (TypeError, KeyError):
        return None


def run_checks(d: Data) -> Checker:
    c = Checker(high_granularity=d.tree in ("Low_Tree", "High_Tree"))
    a, keys = d.a, d.keys
    n_events = len(a)
    print(f"{d.path} [{d.tree}]: {n_events} events, {len(keys)} branches")

    # ---- Run-level trees ----------------------------------------------------
    print("Run-level trees")
    for name, content in (("RunInfo", d.run_info), ("Materials", d.materials), ("Volumes", d.volumes)):
        c.check(bool(content), f"tree {name} present")
    run_info, materials, volumes = d.run_info, d.materials, d.volumes
    if not (run_info and materials and volumes):
        return c
    n_runs = len(run_info["schema_version"])
    merged = n_runs > 1
    if merged:
        print(f"  {n_runs} RunInfo rows (merged file)")
    c.check(bool(np.all(run_info["schema_version"] == 2)), "RunInfo.schema_version == 2")
    c.check(int(np.sum(run_info["n_events_processed"])) == n_events,
            "RunInfo.n_events_processed (summed over the RunInfo rows) equals the number of entries")
    if merged:
        # One Materials/Volumes index space for all runs needs one geometry (#124).
        c.check(len(set(map(str, run_info["geometry_fingerprint"]))) == 1,
                "all RunInfo rows have the same geometry_fingerprint (files with different geometries "
                "cannot share Materials and Volumes)")
        c.check("run_key" in run_info, "RunInfo.run_key present (needed to assign the events of a merged file to its runs)")
    # Only the format: 32 lower-case hexadecimal digits, as TMD5 writes them
    # (issue #160: the length alone passed 32 copies of "Z"). A well-formed
    # fingerprint does not authenticate the geometry; compare it with the
    # fingerprint of a reference file for that (util/compare_outputs.py).
    c.check(bool(MD5_HEX.fullmatch(str(run_info["geometry_fingerprint"][0]))),
            "RunInfo.geometry_fingerprint has the format of an MD5 digest (32 hex digits)")
    if "geometry_fingerprint_version" in run_info:   # files from before issue #171 do not have it
        c.check(int(run_info["geometry_fingerprint_version"][0]) == 2
                and bool(MD5_HEX.fullmatch(str(run_info["geometry_fingerprint_v1"][0]))),
                "RunInfo.geometry_fingerprint_version is 2 and geometry_fingerprint_v1 has the format of an MD5 digest")
    if str(run_info["cocoa_git_commit"][0]) == "unknown":
        print("  note: RunInfo.cocoa_git_commit is 'unknown' (built outside a git checkout)")
    variation_keys = ("geometry_variation_name", "geometry_variation_source", "geometry_variation_json")
    has_variation = all(k in run_info for k in variation_keys)
    c.check(has_variation, "RunInfo.geometry_variation_* present")
    if has_variation:
        variation_json = str(run_info["geometry_variation_json"][0])
        c.check(variation_json == "" or json.loads(variation_json).get("name") == str(run_info["geometry_variation_name"][0]),
                "RunInfo.geometry_variation_json matches geometry_variation_name")
    n_materials = len(materials["material_idx"])
    n_volumes = len(volumes["volume_idx"])
    # A plain hadd of several files repeats the tables (local indices, #124).
    hint = " (merge files with util/merge_outputs.py, not hadd)" if merged else ""
    c.check(np.array_equal(materials["material_idx"], np.arange(n_materials)), "Materials.material_idx is 0..N-1" + hint)
    c.check(np.array_equal(volumes["volume_idx"], np.arange(n_volumes)), "Volumes.volume_idx is 0..N-1" + hint)
    c.check(bool(np.all((volumes["material_idx"] >= 0) & (volumes["material_idx"] < n_materials))), "Volumes.material_idx -> Materials")
    for column in ("density_g_cm3", "x0_mm", "lambda_mm"):
        c.check(bool(np.all(np.isfinite(materials[column]) & (materials[column] > 0))), f"Materials.{column} finite and > 0")
    r_max = float(run_info["tracker_region_r_max_mm"][0])
    z_max = float(run_info["tracker_region_abs_z_max_mm"][0])
    print(f"  commit {run_info['cocoa_git_describe'][0]} (dirty={run_info['cocoa_git_dirty'][0]}), "
          f"seed {run_info['run_seed'][0]}, tracker region r < {r_max:.0f} mm, |z| < {z_max:.0f} mm")
    if "root_random_seed" in run_info:   # files from before issue #31 do not have it
        c.check(int(run_info["root_random_seed"][0]) != 0, "RunInfo.root_random_seed set (ROOT gRandom seeded from run_seed)")

    # ---- Event-level and table structure --------------------------------------
    print("Structure")
    event_run = np.zeros(n_events, dtype=int)  # also single-run files without run_key
    if d.tree != "High_Tree":
        c.check("event_id" in keys and "run_seed" in keys, "event_id and run_seed present")
        has_key = "run_key" in keys and "run_key" in run_info
        if merged:
            c.check("run_key" in keys, "run_key present in every event of a merged file")
        if not has_key and not merged:   # files from before issue #124 do not have it
            print("  note: no run_key (file written before issue #124)")
        if has_key and "event_id" in keys and "run_seed" in keys:
            # Every event belongs to one RunInfo row by run_key; within a run
            # event_id is 0..n-1, and (run_key, event_id) is unique (#124).
            row_of = {int(k): i for i, k in enumerate(run_info["run_key"])}
            c.check(len(row_of) == n_runs, "RunInfo.run_key is unique per row")
            event_key = ak.to_numpy(a["run_key"]).astype(np.int64)
            event_id = ak.to_numpy(a["event_id"])
            known = np.isin(event_key, list(row_of))
            c.check(bool(np.all(known)), "run_key of every event is a RunInfo.run_key")
            if np.all(known):
                event_run = np.array([row_of[int(k)] for k in event_key], dtype=int)
                c.check(bool(np.all(ak.to_numpy(a["run_seed"]) == run_info["run_seed"][event_run])),
                        "run_seed equals RunInfo.run_seed of the event's run in every event")
                ok = True
                for i, key in enumerate(run_info["run_key"]):
                    ids = event_id[event_key == int(key)]
                    ok &= len(ids) == int(run_info["n_events_processed"][i]) and np.array_equal(np.sort(ids), np.arange(len(ids)))
                c.check(bool(ok), "event_id is 0..n-1 within each run (n = RunInfo.n_events_processed)")
                c.check(len(set(zip(event_key.tolist(), event_id.tolist()))) == n_events, "(run_key, event_id) is unique")
        else:
            if "event_id" in keys:
                c.check(np.array_equal(ak.to_numpy(a["event_id"]), np.arange(n_events)), "event_id is 0..N-1")
            if "run_seed" in keys:
                c.check(bool(np.all(ak.to_numpy(a["run_seed"]) == int(run_info["run_seed"][0]))), "run_seed equals RunInfo.run_seed in every event")
    removed = [k for k in keys if k.startswith(("primary_photon_", "nucl_int_")) or k in ("conv_el_primary_photon_idx", "conv_el_prod_x")]
    c.check(not removed, f"schema-1 branches removed (found: {removed[:3]})")

    length = {}
    tables = TRUTH_TABLES + ("cell", "track", "topo", "pflow", "supercluster") + tuple(f"{j}_jet" for j in JETS)
    for table in tables:
        branches = table_branches(keys, table)
        if table.endswith("_jet"):
            branches = [b for b in branches if b != f"{table}_constituents_jetIndex"]
        if table == "supercluster":
            branches = [b for b in branches if b != "supercluster_topos"]
        if not branches:
            if table in ("particle", "conv_vtx", "conv_el", "nucl_vtx", "nucl_dau") and d.tree != "High_Tree":
                c.check(False, f"table {table}_* present")
            continue
        counts = {b: ak.to_numpy(ak.num(a[b], axis=1)) for b in branches}
        reference = next(iter(counts.values()))
        mismatched = [b for b, n in counts.items() if not np.array_equal(n, reference)]
        c.check(not mismatched, f"{table}_* branches have equal lengths (mismatch: {mismatched[:3]})")
        length[table] = ak.num(a[branches[0]], axis=1)

    def rows(table):
        if table in length:
            return length[table]
        return d.companion_rows.get(table, np.zeros(n_events, dtype=np.int64))

    if "cell" in length:
        if "cell_pflow_object_idx" in keys:
            c.check(np.array_equal(ak.to_numpy(ak.num(a["cell_pflow_object_idx"], axis=1)), ak.to_numpy(length["cell"])),
                    "cell_pflow_object_idx has one row per cell")
        for nested in ("cell_parent_list", "cell_parent_energy"):
            if nested in keys:
                c.check(bool(ak.all(ak.num(a[nested], axis=2) == ak.num(a["cell_parent_list"], axis=2))),
                        f"{nested} entries align with cell_parent_list")
    if "track" in length:
        layers = [k for k in keys if k.startswith("track_") and "_layer_" in k]
        ok = all(np.array_equal(ak.to_numpy(ak.num(a[k], axis=1)), ak.to_numpy(length["track"])) for k in layers)
        c.check(ok, "track_{x,y,z}_layer_* have one row per track", "track_{x,y,z}_layer_* have one row per track")
    if "supercluster" in length and "supercluster_topos" in keys:
        c.check(np.array_equal(ak.to_numpy(ak.num(a["supercluster_topos"], axis=1)), ak.to_numpy(length["supercluster"])),
                "supercluster_topos has one row per supercluster")
    if "particle_to_node_idx" in keys and "particle_to_node_weight" in keys and "particle" in length:
        c.check(np.array_equal(ak.to_numpy(ak.num(a["particle_to_node_idx"], axis=1)), ak.to_numpy(length["particle"])),
                "particle_to_node_idx has one row per particle")
        c.check(bool(ak.all(ak.num(a["particle_to_node_idx"], axis=2) == ak.num(a["particle_to_node_weight"], axis=2))),
                "particle_to_node_weight entries align with particle_to_node_idx")
    for jet, constituents in JETS.items():
        branch = f"{jet}_jet_constituents_jetIndex"
        if branch in keys and constituents in length:
            c.check(np.array_equal(ak.to_numpy(ak.num(a[branch], axis=1)), ak.to_numpy(length[constituents])),
                    f"{branch} has one row per {constituents}_* row")
    for start, end in (("node_edge_start", "node_edge_end"), ("cell_to_cell_edge_start", "cell_to_cell_edge_end"),
                       ("track_to_cell_edge_start", "track_to_cell_edge_end"),
                       ("low_cell_to_high_cell_edge", "high_cell_to_low_cell_edge"),
                       ("particle_to_node_idx", "particle_to_node_weight")):
        # Either both columns of a pair or neither: one alone cannot be used (#186).
        if start in keys or end in keys:
            c.check(start in keys and end in keys, f"{start} and {end} both present (or both absent)")
        if start in keys and end in keys and start != "particle_to_node_idx":
            c.check(np.array_equal(ak.to_numpy(ak.num(a[start], axis=1)), ak.to_numpy(ak.num(a[end], axis=1))),
                    f"{start} and {end} have equal lengths")

    # Columns read below without a test (REQUIRED_COLUMNS, issue #160).
    present = set(length) | set(d.companion_rows)
    missing = [column for column, (tables, high_exempt) in REQUIRED_COLUMNS.items()
               if all(t in present for t in tables) and not (high_exempt and d.tree == "High_Tree")
               and column not in keys]
    c.check(not missing, f"required columns present (missing: {', '.join(missing)})")
    if missing:
        print("  remaining checks skipped: they read the missing columns")
        return c

    # ---- Links ------------------------------------------------------------------
    print("Links")
    n_particle = rows("particle")
    n_cell, n_track, n_topo = rows("cell"), rows("track"), rows("topo")
    # The high-granularity graph is built from the high cells and the tracks of Low_Tree.
    n_graph_tracks = d.companion_rows.get("track", n_track)
    if "particle" in length:
        if "particle_track_idx" in keys and "track" in length:
            c.check(valid_index(a["particle_track_idx"], n_track), "particle_track_idx -> track_*")
        c.check(valid_index(a["particle_end_material_idx"], n_materials), "particle_end_material_idx -> Materials")
        c.check(valid_index(a["particle_end_volume_idx"], n_volumes), "particle_end_volume_idx -> Volumes")
    if "node" in length and "particle" in length:
        c.check(valid_index(a["particle_truth_node_idx"], length["node"]), "particle_truth_node_idx -> node_*")
        c.check(valid_index(a["node_final_state_idx"], n_particle), "node_final_state_idx -> particle_*")
        if valid_index(a["particle_truth_node_idx"], length["node"]) and valid_index(a["node_final_state_idx"], n_particle):
            fs = a["node_final_state_idx"]
            # Only linked nodes: an event can have nodes but an empty particle_* table
            # (e.g. only neutrinos), so -1 must not be used as an index.
            linked = fs >= 0
            back = a["particle_truth_node_idx"][fs[linked]]
            tn = a["particle_truth_node_idx"]
            forward = a["node_final_state_idx"][tn[tn >= 0]]
            c.check(bool(ak.all(back == ak.local_index(fs)[linked])) and bool(ak.all(forward == ak.local_index(tn)[tn >= 0])),
                    "node_final_state_idx and particle_truth_node_idx are inverse (both directions)")
            pdg_match = a["node_pdg_id"][linked] == a["particle_pdgid"][fs[linked]]
            c.check(bool(ak.all(pdg_match)), "linked node and particle have the same PDG ID")
            # Whether a graph is expected follows from the run, not from the nodes
            # present (#196): with Save_truth_particle_graph and a HepMC/Pythia
            # generator every particle passed to Geant4 is a node (#57), also in
            # an event whose graph was lost; without it there are no nodes and
            # no links. Particle-gun runs are exempt.
            for i in range(n_runs):
                config = run_configuration(run_info, i)
                source = generator(run_info, i)
                events = event_run == i
                label = f" (RunInfo row {i})" if merged else ""
                if config is None or source is None:
                    print("  note: graph completeness not checked (configuration or generator undetermined)" + label)
                elif not config.get("Save_truth_particle_graph", False):
                    no_graph = all(bool(ak.all(ak.num(a[k][events], axis=1) == 0))
                                   for k in keys if k.startswith("node_"))
                    c.check(no_graph and bool(ak.all(tn[events] == -1)),
                            "no truth graph without Save_truth_particle_graph (node_* empty, particle_truth_node_idx -1)" + label)
                elif source in ("hepmcAscii", "pythia8"):
                    c.check(bool(ak.all(tn[events] >= 0)),
                            f"every particle has a truth-graph node (Save_truth_particle_graph, {source})" + label)
        if "node_idx" in keys:
            # node_idx is the row number (#188).
            c.check(bool(ak.all(a["node_idx"] == ak.local_index(a["node_idx"], axis=1))), "node_idx equals the node_* row")
        for side in ("node_edge_start", "node_edge_end"):
            c.check(valid_index(a[side], length["node"], 0), f"{side} -> node_*")
        edges = list(zip(ak.to_list(a["node_edge_start"]), ak.to_list(a["node_edge_end"])))
        duplicates = sum(len(s) - len(set(zip(s, e))) for s, e in edges)
        c.check(duplicates == 0, f"truth-graph edges unique ({duplicates} duplicates)")
        self_edges = sum(sum(1 for x, y in zip(s, e) if x == y) for s, e in edges)
        c.check(self_edges == 0, f"no truth-graph self-edges ({self_edges})")
        if "node_isfinal" in keys and valid_index(a["node_edge_end"], length["node"], 0):
            # Beams (HepMC status 4) are the roots of the graph (#197).
            into_beam = a["node_isfinal"][a["node_edge_end"]] == 4
            c.check(not bool(ak.any(into_beam)), "no truth-graph edge ends at a beam (status 4)"
                    + first_failure(~into_beam))

    for vtx, out, legs in (("conv_vtx", "conv_el", True), ("nucl_vtx", "nucl_dau", False)):
        if vtx not in length:
            continue
        c.check(valid_index(a[f"{vtx}_in_particle_idx"], n_particle), f"{vtx}_in_particle_idx -> particle_*")
        c.check(valid_index(a[f"{vtx}_in_ancestor_idx"], n_particle), f"{vtx}_in_ancestor_idx -> particle_*")
        c.check(valid_index(a[f"{vtx}_material_idx"], n_materials, 0), f"{vtx}_material_idx -> Materials")
        c.check(valid_index(a[f"{vtx}_volume_idx"], n_volumes, 0), f"{vtx}_volume_idx -> Volumes")
        c.check(valid_index(a[f"{out}_vtx_idx"], length[vtx], 0), f"{out}_vtx_idx -> {vtx}_*")
        primary = a[f"{vtx}_in_particle_idx"]
        is_primary = primary >= 0
        if valid_index(primary, n_particle):
            c.check(bool(ak.all(a["particle_pdgid"][primary[is_primary]] == a[f"{vtx}_in_pdgid"][is_primary])),
                    f"{vtx}_in_pdgid equals the PDG ID of the linked primary")
            c.check(bool(ak.all(a[f"{vtx}_in_ancestor_idx"][is_primary] == primary[is_primary])),
                    f"{vtx}_in_ancestor_idx of a primary is the primary itself")
        if legs:
            for leg, sign in (("ep", 1), ("em", -1)):
                idx = a[f"conv_vtx_{leg}_idx"]
                ok = valid_index(idx, length["conv_el"], 0)
                c.check(ok, f"conv_vtx_{leg}_idx -> conv_el_* (always set)")
                if ok:
                    c.check(bool(ak.all(a["conv_el_vtx_idx"][idx] == ak.local_index(idx))), f"conv_el_vtx_idx[conv_vtx_{leg}_idx] points back")
                    c.check(bool(ak.all(np.sign(a["conv_el_q"][idx]) == sign)), f"conv_vtx_{leg}_idx has charge {sign:+d}")
            c.check(bool(ak.all(abs(a["conv_el_pdgid"]) == 11)) and bool(ak.all(a["conv_el_pdgid"] * a["conv_el_q"] == -11)),
                    "conv_el_pdgid is ±11 and matches conv_el_q")

    if "cell" in length:
        c.check(valid_index(a["cell_parent_idx"], n_particle), "cell_parent_idx -> particle_*")
        if "conv_el" in length or "conv_el" in d.companion_rows:
            c.check(valid_index(a["cell_conv_el_idx"], rows("conv_el")), "cell_conv_el_idx -> conv_el_*")
        c.check(valid_index(a["cell_parent_list"], n_particle, 0), "cell_parent_list -> particle_*")
        # Bounded by the configured layers (sublayers in High_Tree), #189.
        n_layers = layer_count(run_configuration(run_info), d.tree)
        if n_layers is None:
            print("  note: calorimeter layer count undetermined; cell_layer only checked against 64")
        c.check(valid_index(a["cell_layer"], n_layers or 64, 0),
                f"cell_layer in [0, {n_layers or 64})" + ("" if n_layers else " (layer count undetermined)"))
        if "topo" in length and d.tree != "High_Tree":
            # cell_topo_idx is the 1-based topo-cluster label (topo row + 1).
            c.check(valid_index(a["cell_topo_idx"], n_topo + 1, 1), "topo_* has one row per cell_topo_idx label")
        if "pflow" in length and "cell_pflow_object_idx" in keys:
            c.check(valid_index(a["cell_pflow_object_idx"], length["pflow"]), "cell_pflow_object_idx -> pflow_*")
        for start, end, first, second in (("cell_to_cell_edge_start", "cell_to_cell_edge_end", n_cell, n_cell),
                                          ("track_to_cell_edge_start", "track_to_cell_edge_end", n_graph_tracks, n_cell)):
            if start in keys and end in keys:
                c.check(valid_index(a[start], first, 0) and valid_index(a[end], second, 0), f"{start}/{end} in range")
        if "low_cell_to_high_cell_edge" in keys:
            c.check(valid_index(a["low_cell_to_high_cell_edge"], n_cell, 0), "low_cell_to_high_cell_edge -> cell_* of Low_Tree")
            if d.n_high_cells is not None:
                c.check(valid_index(a["high_cell_to_low_cell_edge"], d.n_high_cells, 0), "high_cell_to_low_cell_edge -> cell_* of High_Tree")
    if "track" in length:
        n_legs = rows("conv_el")
        # Conversion-leg tracks (superclustering) have track_parent_idx = n_particle + conv_el row.
        parent_ok = valid_index(a["track_parent_idx"], n_particle + n_legs, 0)
        c.check(parent_ok, "track_parent_idx -> particle_* (+ conv_el_* legs)")
        if (parent_ok and "particle" in length and "particle_track_idx" in keys
                and valid_index(a["particle_track_idx"], n_track)):
            # The writer derives particle_track_idx from track ownership, so a
            # particle may only point at its own track, and the track of a
            # particle (not of a conversion leg) must be the one it points at
            # (issue #185: bounds alone let any particle claim any track).
            to_track, parent = a["particle_track_idx"], a["track_parent_idx"]
            claimed = to_track >= 0
            own = parent[to_track[claimed]] == ak.local_index(to_track)[claimed]
            of_particle = parent < n_particle
            mutual = to_track[parent[of_particle]] == ak.local_index(parent)[of_particle]
            c.check(bool(ak.all(own)) and bool(ak.all(mutual)),
                    "particle_track_idx and track_parent_idx are inverse (both directions)")
        if "pflow" in length and "track_pflow_object_idx" in keys:
            c.check(valid_index(a["track_pflow_object_idx"], length["pflow"]), "track_pflow_object_idx -> pflow_*")
    if "particle_to_node_idx" in keys and "particle_to_node_weight" in keys and "cell" in length:
        # Graph nodes are the cells followed by the tracks.
        c.check(valid_index(a["particle_to_node_idx"], n_cell + n_graph_tracks, 0), "particle_to_node_idx -> graph nodes (cells, then tracks)")
        weights = a["particle_to_node_weight"]
        c.check(bool(ak.all(weights >= 0)) and bool(ak.all(weights <= 1 + 1e-6)), "particle_to_node_weight in [0, 1]")
    for jet, constituents in JETS.items():
        branch = f"{jet}_jet_constituents_jetIndex"
        if branch in keys and f"{jet}_jet" in length:
            c.check(valid_index(a[branch], length[f"{jet}_jet"]), f"{branch} -> {jet}_jet_*")
    if "supercluster" in length:
        if "supercluster_topos" in keys and "topo" in length:
            c.check(valid_index(a["supercluster_topos"], n_topo, 0), "supercluster_topos -> topo_* rows")
        if "track" in length:
            c.check(valid_index(a["supercluster_track"], n_track), "supercluster_track -> track_*")
            c.check(valid_index(a["supercluster_conv_track"], n_track), "supercluster_conv_track -> track_*")

    # ---- Physics consistency ---------------------------------------------------
    if not all(t in length for t in ("particle", "conv_vtx", "conv_el", "nucl_vtx", "nucl_dau")):
        return c
    print("Physics consistency")
    # Material and volume of the same step point (#170): every logical volume
    # has one material (no parameterised volumes), so the recorded material is
    # the volume's. Truth vertices are recorded in the tracker only.
    volume_material = np.asarray(volumes["material_idx"])
    volume_in_tracker = np.asarray(volumes["in_tracker"]) if "in_tracker" in volumes else None
    for prefix in ("conv_vtx", "nucl_vtx", "particle_end"):
        material, volume = a[f"{prefix}_material_idx"], a[f"{prefix}_volume_idx"]
        if not (valid_index(material, n_materials) and valid_index(volume, n_volumes)):
            continue   # reported by the link checks
        known = (material >= 0) & (volume >= 0)
        counts = ak.num(volume[known])
        flat = ak.to_numpy(ak.flatten(volume[known])).astype(np.int64)
        same = ak.unflatten(ak.to_numpy(ak.flatten(material[known])) == volume_material[flat], counts)
        c.check(bool(ak.all(same)), f"{prefix}_material_idx is the material of {prefix}_volume_idx (Volumes.material_idx)"
                + first_failure(same))
        if volume_in_tracker is None:
            continue
        if prefix == "particle_end":
            end_in_tracker = ak.to_numpy(ak.flatten(a["particle_end_in_tracker"][known]))
            consistent = ak.unflatten(volume_in_tracker[flat] == end_in_tracker, counts)
            c.check(bool(ak.all(consistent)), "particle_end_in_tracker matches Volumes.in_tracker of the end volume"
                    + first_failure(consistent))
        else:
            in_tracker = ak.unflatten(volume_in_tracker[flat] == 1, counts)
            c.check(bool(ak.all(in_tracker)), f"{prefix}_volume_idx is a tracker volume" + first_failure(in_tracker))
    # Recorded nuclear processes (#172): hadronic inelastic, capture, fission.
    subtype_ok = (a["nucl_vtx_process_subtype"] == 121) | (a["nucl_vtx_process_subtype"] == 131) | \
                 (a["nucl_vtx_process_subtype"] == 141)
    c.check(bool(ak.all(subtype_ok)), "nucl_vtx_process_subtype is 121, 131 or 141" + first_failure(subtype_ok))
    # Incoming Geant4 track IDs (#172): positive, and a primary's is its own.
    for vtx in ("conv_vtx", "nucl_vtx"):
        track_id = a[f"{vtx}_in_g4_track_id"]
        positive = track_id > 0
        c.check(bool(ak.all(positive)), f"{vtx}_in_g4_track_id > 0" + first_failure(positive))
        primary = a[f"{vtx}_in_particle_idx"]
        if "particle_g4_track_id" in keys and valid_index(primary, n_particle):
            linked = primary >= 0
            own = a["particle_g4_track_id"][primary[linked]] == track_id[linked]
            c.check(bool(ak.all(own)), f"{vtx}_in_g4_track_id equals particle_g4_track_id of the linked primary"
                    + first_failure(own))
    if all(f"gen_{q}" in keys for q in ("n_final", "e_final", "n_dropped", "e_dropped")):
        # Generator particles removed by the fiducial cuts (#47).
        c.check(bool(np.all((ak.to_numpy(a["gen_n_dropped"]) >= 0) & (a["gen_n_dropped"] <= a["gen_n_final"]))),
                "0 <= gen_n_dropped <= gen_n_final")
        c.check(bool(np.all((ak.to_numpy(a["gen_e_dropped"]) >= 0) & (a["gen_e_dropped"] <= a["gen_e_final"] * (1 + 1e-6) + 1e-3))),
                "0 <= gen_e_dropped <= gen_e_final")
    for column in ("particle_pt", "particle_phi", "particle_e"):
        c.check(bool(ak.all(np.isfinite(a[column]))), f"{column} finite")
    c.check(bool(ak.all(a["particle_pt"] >= 0)), "particle_pt >= 0")
    c.check(bool(ak.all(abs(a["particle_phi"]) <= np.pi + 1e-6)), "particle_phi in [-pi, pi]")
    # Pseudorapidity is undefined only along the beam axis (pT = 0).
    c.check(bool(ak.all(np.isfinite(a["particle_eta"]) | (a["particle_pt"] == 0))), "particle_eta finite (except along the beam axis)")
    if "node" in length:
        c.check(bool(ak.all(np.isfinite(a["node_pt"]) & (a["node_pt"] >= 0))), "node_pt finite and >= 0")
        c.check(bool(ak.all(np.isfinite(a["node_phi"]) & (abs(a["node_phi"]) <= np.pi + 1e-6))), "node_phi finite and in [-pi, pi]")
        c.check(bool(ak.all(np.isfinite(a["node_eta"]) | ((a["node_pt"] == 0) & np.isnan(a["node_eta"])))),
                "node_eta finite (NaN along the beam axis)")
        c.check(bool(ak.all(np.isfinite(a["node_m"]))), "node_m finite")
    for column in ("conv_el_px", "conv_el_py", "conv_el_pz", "conv_el_e",
                   "nucl_dau_px", "nucl_dau_py", "nucl_dau_pz", "nucl_dau_e"):
        c.check(bool(ak.all(np.isfinite(a[column]))), f"{column} finite")
    for vtx in ("conv_vtx", "nucl_vtx"):
        r = np.hypot(a[f"{vtx}_x"], a[f"{vtx}_y"])
        c.check(bool(ak.all((r <= r_max + 1e-3) & (abs(a[f"{vtx}_z"]) <= z_max + 1e-3))), f"{vtx} inside the tracker region")
        c.check(bool(ak.all(a[f"{vtx}_in_x0"] >= 0)) and bool(ak.all(a[f"{vtx}_in_lambda"] >= 0)), f"{vtx}_in_x0/lambda >= 0")
    c.check(bool(ak.all(a["conv_vtx_in_pdgid"] == 22)), "conv_vtx_in_pdgid == 22")
    secondary = a["conv_vtx_in_particle_idx"] < 0
    e_min = run_info["truth_record_conversion_secondary_photon_e_min_mev"][event_run].astype(float)
    c.check(bool(ak.all(a["conv_vtx_in_e"][secondary] >= e_min * (1 - 1e-6))), "secondary conversions above the recording threshold")

    leg_links_valid = valid_index(a["conv_el_vtx_idx"], length["conv_vtx"], 0)
    if leg_links_valid:
        # Energy balance over all legs of a vertex. A pair conversion has two legs
        # summing to the photon energy; a triplet conversion (γ e⁻ → e⁺ e⁻ e⁻) has a
        # third leg, the recoil electron, and the total energies sum to E_γ + m_e
        # because the target electron was at rest.
        electron_mass = 0.51099895  # MeV
        rel_max, n_triplet, too_few = 0.0, 0, 0
        bad_charges = Counter()
        for vtx_idx, e, e_in, q in zip(a["conv_el_vtx_idx"], a["conv_el_e"], a["conv_vtx_in_e"], a["conv_el_q"]):
            vtx_idx, e, e_in, q = ak.to_numpy(vtx_idx), ak.to_numpy(e), ak.to_numpy(e_in), ak.to_numpy(q)
            if not len(e_in):
                continue
            # Charge composition per vertex (#178): a pair is e+ e-, a triplet
            # (γ e⁻ → e⁺ e⁻ e⁻) e+ e- e-; any other multiplicity is reported.
            n_plus = np.bincount(vtx_idx, weights=q > 0, minlength=len(e_in)).astype(int)
            n_minus = np.bincount(vtx_idx, weights=q < 0, minlength=len(e_in)).astype(int)
            for plus, minus in zip(n_plus, n_minus):
                if (plus, minus) not in ((1, 1), (1, 2)):
                    bad_charges[f"{plus} e+ {minus} e-"] += 1
            n_legs = np.bincount(vtx_idx, minlength=len(e_in))
            legs_e = np.bincount(vtx_idx, weights=e, minlength=len(e_in))
            too_few += int(np.sum(n_legs < 2))
            expected = e_in + np.maximum(n_legs - 2, 0) * electron_mass
            rel_max = max(rel_max, float(np.max(abs(legs_e - expected) / e_in)))
            n_triplet += int(np.sum(n_legs > 2))
        c.check(too_few == 0, f"every conversion vertex has at least two legs ({too_few} with fewer)")
        c.check(not bad_charges, "conversion legs are e+ e- (pair) or e+ e- e- (triplet) per vertex"
                                 + (f" (found {dict(bad_charges)})" if bad_charges else ""))
        c.check(rel_max < 1e-3, f"leg energies sum to the photon energy (+ m_e per extra leg; {n_triplet} vertices with extra legs; "
                                f"max rel. diff {rel_max:.2e})")

    # Primary photons that converted inside the tracker: particle_end_* is the vertex.
    p = a["conv_vtx_in_particle_idx"]
    prim = p >= 0
    if valid_index(p, n_particle):
        for axis in "xyz":
            diff = ak.flatten(abs(a[f"particle_end_{axis}"][p[prim]] - a[f"conv_vtx_{axis}"][prim]))
            c.check(bool(ak.all(diff < 1e-3)), f"particle_end_{axis} equals conv_vtx_{axis} for primary photons")
        diff = ak.flatten(abs(a["particle_end_e"][p[prim]] - a["conv_vtx_in_e"][prim]))
        c.check(bool(ak.all(diff < 1e-3)), "particle_end_e equals conv_vtx_in_e for primary photons")
    converted = (a["particle_pdgid"] == 22) & (a["particle_end_process_type"] == 2) & (a["particle_end_process_subtype"] == 14) & (a["particle_end_in_tracker"] == 1)
    c.check(bool(np.array_equal(ak.to_numpy(ak.sum(converted, axis=1)), ak.to_numpy(ak.sum(prim, axis=1)))),
            "every primary photon converting in the tracker has one conv_vtx row (per event)")
    photon = a["particle_pdgid"] == 22
    c.check(bool(ak.all(a["particle_end_e"][photon] <= a["particle_e"][photon] * (1 + 1e-6))), "photon energy at its end <= production energy")
    # particle_n_scatters_tracker counts scatters up to the photon's first exit
    # from the tracker region (#94). Compare energies only over that stretch
    # (#176): an unscattered photon reaches the calorimeter with its production
    # energy; its final energy is compared only if it never reached the
    # calorimeter (it may come back and lose energy after that). Files without
    # particle_calo_* (before #118) cannot tell, so all photons ending in the
    # tracker are compared there.
    unscattered = photon & (a["particle_n_scatters_tracker"] == 0)
    e0 = a["particle_e"]
    if "particle_calo_reached" in keys:
        entered = unscattered & (a["particle_calo_reached"] == 1)
        c.check(bool(ak.all(abs(a["particle_calo_e"][entered] - e0[entered]) <= 1e-3 * e0[entered])),
                "photons reaching the calorimeter without scatters arrive with their production energy")
        stayed = unscattered & (a["particle_calo_reached"] == 0) & (a["particle_end_in_tracker"] == 1)
    else:
        stayed = unscattered & (a["particle_end_in_tracker"] == 1)
    c.check(bool(ak.all(abs(a["particle_end_e"][stayed] - e0[stayed]) <= 1e-3 * e0[stayed])),
            "photons ending in the tracker without scatters (and without reaching the calorimeter) keep their energy")
    for column in ("particle_x0_tracker", "particle_lambda_tracker", "particle_n_scatters_tracker"):
        c.check(bool(ak.all(a[column] >= 0)), f"{column} >= 0")

    # particle_calo_* (primaries, #118) has the same definition; older files lack it.
    for out in [o for o in ("particle", "conv_el", "nucl_dau") if f"{o}_calo_reached" in keys]:
        reached = a[f"{out}_calo_reached"] == 1
        c.check(bool(ak.all((a[f"{out}_calo_reached"] == 0) | reached)), f"{out}_calo_reached is 0 or 1")
        r = np.hypot(a[f"{out}_calo_x"][reached], a[f"{out}_calo_y"][reached])
        abs_z = abs(a[f"{out}_calo_z"][reached])
        # On the finite cylinder (#177): the barrel surface within |z| <= z_max,
        # or an endcap disk within r <= r_max.
        tol = 1e-2
        barrel = (abs(r - r_max) < tol) & (abs_z <= z_max + tol)
        endcap = (abs(abs_z - z_max) < tol) & (r <= r_max + tol)
        c.check(bool(ak.all(barrel | endcap)), f"{out}_calo_* lies on the tracker-region boundary")
        not_reached = all(bool(ak.all(np.isnan(a[f"{out}_calo_{q}"][~reached]))) for q in ("e", "x", "y", "z"))
        c.check(not_reached, f"{out}_calo_e/x/y/z are NaN when not reached")
        c.check(bool(ak.all(a[f"{out}_calo_e"][reached] <= a[f"{out}_e"][reached] * (1 + 1e-6))), f"{out}_calo_e <= production energy")
        if "calorimeter_max_abs_eta" in run_info:
            # Leaving through the |eta| > max opening into the hall is not reaching the calorimeter.
            eta_max = float(run_info["calorimeter_max_abs_eta"][0])
            eta = np.arcsinh(a[f"{out}_calo_z"][reached] / r)
            c.check(bool(ak.all(abs(eta) <= eta_max + 1e-3)), f"{out}_calo_* lies within the calorimeter acceptance |eta| <= {eta_max:g}")
    if valid_index(a["nucl_dau_vtx_idx"], length["nucl_vtx"], 0):
        n_stored = ak.Array([np.bincount(ak.to_numpy(v), minlength=n) for v, n in zip(a["nucl_dau_vtx_idx"], length["nucl_vtx"])])
        c.check(bool(ak.all(n_stored <= a["nucl_vtx_n_dau_total"])), "stored daughters <= nucl_vtx_n_dau_total")
    c.check(bool(ak.all(a["nucl_vtx_n_dau_total"] >= 1)), "every nuclear vertex has at least one daughter")
    c.check(bool(ak.all(a["nucl_vtx_n_dau_charged"] <= a["nucl_vtx_n_dau_total"])), "nucl_vtx_n_dau_charged <= nucl_vtx_n_dau_total")

    if leg_links_valid and valid_index(a["conv_vtx_ep_idx"], length["conv_el"], 0) and valid_index(a["conv_vtx_em_idx"], length["conv_el"], 0):
        # conv_vtx_ep_idx / conv_vtx_em_idx point to the most energetic leg of their charge.
        links_ok = True
        for vtx_idx, q, e, ep, em in zip(a["conv_el_vtx_idx"], a["conv_el_q"], a["conv_el_e"], a["conv_vtx_ep_idx"], a["conv_vtx_em_idx"]):
            vtx_idx, q, e = ak.to_numpy(vtx_idx), ak.to_numpy(q), ak.to_numpy(e)
            for v, (ip, im) in enumerate(zip(ak.to_numpy(ep), ak.to_numpy(em))):
                for link, sign in ((ip, 1), (im, -1)):
                    legs = (vtx_idx == v) & (np.sign(q) == sign)
                    if not legs[link] or e[link] < e[legs].max():
                        links_ok = False
        c.check(links_ok, "conv_vtx_ep/em_idx point to the most energetic leg of each charge")

    # ---- Summary ---------------------------------------------------------------
    def total(branch):
        return int(ak.sum(ak.num(a[branch], axis=1)))

    print("Content")
    print(f"  particles {total('particle_pdgid')}, of which photons {int(ak.sum(photon))}")
    print(f"  conversions {total('conv_vtx_x')} (primary photons {int(ak.sum(prim))}), legs {total('conv_el_q')}")
    creators = Counter(zip(ak.to_list(ak.flatten(a["conv_vtx_in_creator_type"][secondary])),
                           ak.to_list(ak.flatten(a["conv_vtx_in_creator_subtype"][secondary]))))
    print(f"  secondary-photon conversions by creator (type, subtype): {dict(creators.most_common(6))}")
    nprim = int(ak.sum(a["nucl_vtx_in_particle_idx"] >= 0))
    print(f"  nuclear interactions {total('nucl_vtx_x')} (primary hadrons {nprim}), daughters {total('nucl_dau_q')}")
    print(f"  legs reaching the calorimeter {int(ak.sum(a['conv_el_calo_reached']))} / {total('conv_el_q')}")
    for table in ("cell", "track", "topo", "pflow", "supercluster"):
        if table in length:
            print(f"  {table}_* rows {int(ak.sum(length[table]))}")
    return c


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("file")
    parser.add_argument("--tree", default=None, help="event tree (default: Out_Tree, or Low_Tree for high granularity)")
    parser.add_argument("--strict", action="store_true", help="known defects (KNOWN_DEFECTS) also fail")
    args = parser.parse_args()
    c = run_checks(load(args.file, args.tree))
    known = f", {len(c.known)} known defects ({', '.join(sorted({k.rsplit('(', 1)[1][:-1] for k in c.known}))})" if c.known else ""
    print(f"\n{c.passed} checks passed, {len(c.failures)} failed{known}")
    return 1 if c.failures or (args.strict and c.known) else 0


if __name__ == "__main__":
    sys.exit(main())

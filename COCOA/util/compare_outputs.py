#!/usr/bin/env python3
"""Compare two COCOA output files produced with the same configuration and seed.

Regression check for code changes:
- Branches present in both event trees must agree event by event (floats
  exactly, NaN == NaN) and have the same type. A branch of the reference that
  is missing in the candidate is a difference; a branch that is new in the
  candidate is reported.
- Truth-graph edges (node_edge_start, node_edge_end, and any further common
  node_edge_* column as an edge attribute) are compared per event as
  multisets (duplicates count, NaN attributes are equal), after checking that
  every attribute has one value per edge, that both files store them
  with the same types and that every endpoint is a valid node row. Against a
  schema-1 reference they are compared as sets, because schema 1 stored
  duplicates. --ignore must name both endpoints or neither (issue #159).
- The run-level trees are compared: Materials and Volumes completely, RunInfo
  except for provenance that differs by nature (PROVENANCE: host, times,
  paths, git commit, command line). The configuration is compared without its
  output paths and read as COCOA reads it (comments allowed, true is not 1).
  Fields new in the candidate are reported. Every RunInfo row is
  compared and the row counts must agree; a file with more than one row (e.g.
  merged with hadd) is reported, as its event and geometry indices are not
  checked (#124).
- If the reference uses output schema version 1 (primary_photon_* branches)
  and the candidate version 2, the former photon branches are compared with
  the corresponding particle_* columns, and the former conversion legs with
  the primary-photon legs of conv_el_*. Branches that schema 2 changes on
  purpose (LEGACY_REMAPPED) are then checked only through this mapping, and
  the branches schema 2 removed (LEGACY_REMOVED) are not reported as missing.
  Every former primary photon must be linked to a photon.
- Columns that are used together are checked first: a column with another
  number of rows than its table, or a link that is not an integer or out of
  range, is a named difference and only the checks that need it are skipped.

Usage:
    python3 util/compare_outputs.py REFERENCE.root CANDIDATE.root [--tree Out_Tree] [--ignore NAME ...]

--ignore names event-tree branches or RunInfo fields that are not compared.

Exits with status 1 if a compared quantity differs, 2 for invalid input.
"""

from __future__ import annotations

import argparse
import sys
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

sys.path.insert(0, str(Path(__file__).resolve().parent))
from validate_output import (fingerprint_problems, first_event, first_failure, link_type_problem, nesting_problem, parse_config,
                             table_branches)

# Tables whose columns are combined below; primary_photon only in schema 1.
TABLES = ("node", "particle", "conv_vtx", "conv_el", "cell", "primary_photon")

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
PROVENANCE = {"command_line", "config_path", "output_path", "macro_path", "calibration_paths", "start_time_utc", "end_time_utc", "host",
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


def edge_key(value):
    """An edge attribute as part of a Counter key: every NaN is the same (issue #312), lists become tuples."""
    if isinstance(value, list):
        return tuple(edge_key(x) for x in value)
    return "nan" if isinstance(value, float) and value != value else value


def edge_multisets(arrays: ak.Array, n_nodes: list | None, node_idx: ak.Array | None = None,
                   attributes: tuple = ()) -> tuple[list[Counter], int]:
    """Per event, the multiset of (start, end) edges, and the number of invalid endpoints.

    Schema 1 stored the endpoints as positions in the internal list of
    interesting particles, schema 2 stores node_* rows. With node_idx (the
    interesting-particle position of each node row), the node rows are mapped
    into the schema-1 numbering. An endpoint outside the n_nodes rows of the
    node table (including -1) is counted as invalid and never mapped.
    """
    starts = ak.to_list(arrays["node_edge_start"])
    ends = ak.to_list(arrays["node_edge_end"])
    # Further edge columns (attributes of an edge) are part of its key.
    extra = [ak.to_list(arrays[k]) for k in attributes]
    positions = ak.to_list(node_idx) if node_idx is not None else None
    result, invalid = [], 0
    for i, (s, e) in enumerate(zip(starts, ends)):
        edges = Counter()
        # Unequal start/end lengths: the unmatched endpoints are invalid.
        invalid += abs(len(s) - len(e))
        for j, (x, y) in enumerate(zip(s, e)):
            if n_nodes is not None and not (0 <= x < n_nodes[i] and 0 <= y < n_nodes[i]):
                invalid += 1
                continue
            key = (positions[i][x], positions[i][y]) if positions else (x, y)
            edges[key + tuple(edge_key(column[i][j]) for column in extra)] += 1
        result.append(edges)
    return result, invalid


class Side:
    """The event tree of one file. sound() reports a column that cannot be used for the checks across columns
    (edges, schema-1 mapping) as a named failure, once: absent, another number of rows than its table, or a link
    that is not an integer or points outside its target table (issues #184, #275)."""

    def __init__(self, name: str, arrays: ak.Array, failures: list) -> None:
        self.name, self.arrays, self.failures = name, arrays, failures
        self.links: dict = {}      # link column -> (rows per event of its target or None, lowest allowed value)
        self.results: dict = {}

    def rows(self, table: str) -> ak.Array | None:
        """Rows per event of a table: what most of its columns agree on. None without any."""
        counts = [ak.num(self.arrays[k], axis=1) for k in table_branches(self.arrays.fields, table) if self.arrays[k].ndim > 1]
        if not counts:
            return None
        common = Counter(ak.to_numpy(n).tobytes() for n in counts).most_common(1)[0][0]
        return next(n for n in counts if ak.to_numpy(n).tobytes() == common)

    def sound(self, column: str) -> bool:
        if column not in self.results:
            self.results[column] = self.check(column)
        return self.results[column]

    def report(self, failure: str, text: str) -> bool:
        print(f"  {text}")
        if failure not in self.failures:
            self.failures.append(failure)
        return False

    def check(self, column: str) -> bool:
        if column not in self.arrays.fields:
            return self.report(f"missing: {column}", f"missing in the {self.name}: {column}")
        values = self.arrays[column]
        table = next((t for t in TABLES if column in table_branches(self.arrays.fields, t)), None)
        if (nesting := nesting_problem(values)):   # every column used here has one value per row
            return self.report(f"shape: {column} ({self.name})", f"{column} ({self.name}) has {nesting}")
        if table:
            same = ak.num(values, axis=1) == self.rows(table)
            if not ak.all(same):
                return self.report(f"row count: {column} ({self.name})",
                                   f"{column} ({self.name}) has another number of rows than {table}_*{first_event(same)}")
        if column in self.links:
            upper, lower = self.links[column]
            stored = link_type_problem(values)
            if stored:
                return self.report(f"invalid link: {column} ({self.name})",
                                   f"{column} ({self.name}) is stored as {stored}, not as integers")
            inside = (values >= lower) & (values < upper) if upper is not None else values >= lower
            if not ak.all(inside, axis=None):
                return self.report(f"invalid link: {column} ({self.name})",
                                   f"{column} ({self.name}) has links outside [{lower}, rows){first_failure(inside)}")
        return True


    def unusable_edge_columns(self, endpoints: tuple, ignore: set) -> set[str]:
        """Reports and returns the node_edge_* columns that cannot be used."""
        bad = set()
        for k in endpoints:
            values = self.arrays[k]
            if (nesting := nesting_problem(values)):
                self.report(f"shape: {k} ({self.name})", f"{k} ({self.name}) has {nesting}")
            elif (stored := link_type_problem(values)):
                self.report(f"invalid link: {k} ({self.name})", f"{k} ({self.name}) is stored as {stored}, not as integers")
            else:
                continue
            bad.add(k)
        # Unequal start and end counts are reported with the edges, so either gives the number of edges.
        counted = next((k for k in endpoints if self.arrays[k].ndim > 1), None)
        for k in self.arrays.fields:
            if not k.startswith("node_edge_") or k in endpoints or k in ignore:
                continue
            values = self.arrays[k]
            if values.ndim == 1:
                self.report(f"shape: {k} ({self.name})", f"{k} ({self.name}) has one value per event")
            elif counted is None:
                pass   # not checkable, the endpoints are reported
            else:
                same = ak.num(values, axis=1) == ak.num(self.arrays[counted], axis=1)
                if ak.all(same):
                    continue
                self.report(f"row count: {k} ({self.name})", f"{k} ({self.name}) does not have one value per edge{first_event(same)}")
            bad.add(k)
        return bad


def normalized_config(text: str) -> dict | None:
    """The configuration without its output paths, read as COCOA does (comments allowed); None if it is not an object."""
    try:
        config = parse_config(text)
    except ValueError:
        return None
    if not isinstance(config, dict):
        return None
    return {k: v for k, v in config.items() if k not in CONFIG_PATH_KEYS}


def same_json(x, y) -> bool:
    """Equal JSON values. true and 1 are different, as for COCOA's configuration reader; Python has True == 1 (issue #312)."""
    if isinstance(x, dict) and isinstance(y, dict):
        return x.keys() == y.keys() and all(same_json(x[k], y[k]) for k in x)
    if isinstance(x, list) and isinstance(y, list):
        return len(x) == len(y) and all(map(same_json, x, y))
    return isinstance(x, bool) == isinstance(y, bool) and x == y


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
                     or not np.array_equal(r[k], n[k], equal_nan=r[k].dtype.kind == "f")]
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
    # Both files must have valid fingerprint fields before the older digest is
    # used in its place: it hid a missing geometry_fingerprint or an unknown
    # version in the newer file (issue #295).
    valid = True
    for side, info in (("reference", r), ("candidate", n)):
        for field, problem in fingerprint_problems(info):
            valid = False
            if field not in ignore:
                print(f"  RunInfo.{field} {problem} in the {side}: invalid geometry fingerprint")
                failures.append(f"RunInfo.{field} {problem} in the {side}")
    versioned = tuple("geometry_fingerprint_version" in info for info in (r, n))
    if valid and versioned[0] != versioned[1]:
        r, n = dict(r), dict(n)
        newer = n if versioned[1] else r
        newer["geometry_fingerprint"] = newer.pop("geometry_fingerprint_v1")
        newer.pop("geometry_fingerprint_version")
        print("  geometry_fingerprint compared with the version-1 algorithm (one file predates version 2)")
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
            same = True
            configs = {side: [normalized_config(str(text)) for text in info[k]] for side, info in (("reference", r), ("candidate", n))}
            for side, rows_of_side in configs.items():
                for row, config in enumerate(rows_of_side):
                    if config is None:
                        print(f"  RunInfo.config_json is not a JSON object in row {row} of the {side}")
                        failures.append(f"RunInfo.config_json is not a JSON object in row {row} ({side})")
            for x, y in zip(*configs.values()):
                same = same and (x is None or y is None or same_json(x, y))   # None: reported above
        else:
            same = np.array_equal(r[k], n[k], equal_nan=r[k].dtype.kind == "f")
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
    reference, candidate = Side("reference", r, failures), Side("candidate", n, failures)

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

    # The edge columns of each file on their own, also those that only one file
    # has: endpoints are used as indices, an attribute has one value per edge
    # (issue #275).
    unusable: set[str] = set()
    for side in (reference, candidate):
        if any(k in ignore or k not in side.arrays.fields for k in endpoints):
            continue
        unusable |= side.unusable_edge_columns(endpoints, ignore)
    if edges:
        # Same types first: the multisets compare numerically equal integer and
        # floating values as equal keys (issue #159).
        edge_retyped = [k for k in edges if leaf_dtype(r[k]) != leaf_dtype(n[k])]
        for k in edge_retyped:
            print(f"  type changed: {k} ({leaf_dtype(r[k])} -> {leaf_dtype(n[k])})")
        failures += edge_retyped
        attributes = [k for k in edges if k not in endpoints and k not in unusable]
        if attributes:
            print(f"edge attributes compared with their edges: {', '.join(attributes)}")
        # Against a schema-1 reference, bring the candidate's node-row endpoints
        # into the schema-1 numbering first (node_idx is compared raw above).
        normalize = legacy and "node_idx" in n.fields and "node_idx" not in ignore
        if not unusable & set(endpoints) and (not normalize or candidate.sound("node_idx")):
            def multisets(side, node_idx=None):
                rows = side.rows("node")
                return edge_multisets(side.arrays, None if rows is None else ak.to_list(rows), node_idx, tuple(attributes))
            ref_edges, ref_invalid = multisets(reference)
            new_edges, new_invalid = multisets(candidate, n["node_idx"] if normalize else None)
            if legacy:
                # Schema 1 stored duplicate edges (docs/output_schema.md); compare as sets.
                ref_edges = [set(e) for e in ref_edges]
                new_edges = [set(e) for e in new_edges]
            stored = f"{int(ak.sum(ak.num(r['node_edge_start'])))} vs {int(ak.sum(ak.num(n['node_edge_start'])))} stored edges"
            invalid = f"invalid endpoints {ref_invalid} vs {new_invalid}"
            same_edges = ref_invalid == 0 and new_invalid == 0
            if legacy and "node_idx" in ignore:
                # The two schemas number the endpoints differently (issue #312).
                print(f"truth-graph edges not compared: skipped, needs the ignored node_idx ({stored}; {invalid})")
            else:
                same_edges = same_edges and ref_edges == new_edges
                numbering = ", candidate mapped through node_idx" if normalize else ""
                print(f"truth-graph edges identical ({'as sets' if legacy else 'as multisets'}): {same_edges} ({stored}{numbering}; {invalid})")
            if not same_edges:
                failures.append("node_edge_*")

    compare_run_level(ref, new, failures, ignore)

    if legacy:
        print("Schema 1 -> 2 mapping")

        # Links are checked before they are used as indices: a negative index
        # would silently select the last row and could make a corrupt
        # association compare equal, a too large one raised IndexError (issue
        # #184). Only what a mapping needs is checked (issue #312).
        n_particles = candidate.rows("particle")
        reference.links = {"primary_photon_particle_idx": (n_particles, 0), "cell_conv_el_idx": (reference.rows("conv_el"), -1)}
        candidate.links = {"conv_el_vtx_idx": (candidate.rows("conv_vtx"), 0), "conv_vtx_in_particle_idx": (n_particles, -1),
                           "cell_conv_el_idx": (candidate.rows("conv_el"), -1), "node_final_state_idx": (n_particles, -1)}

        def usable(old_names, new_names):
            """A mapping is checked unless one of its columns is ignored; an unsound column is a failure."""
            if (set(old_names) | set(new_names)) & ignore:
                return False
            return all([side.sound(k) for side, names in ((reference, old_names), (candidate, new_names)) for k in names])

        photon_link = "primary_photon_particle_idx"
        if "particle_pdgid" in new_keys and usable([photon_link], ["particle_pdgid"]):
            is_photon = n["particle_pdgid"][r[photon_link]] == 22
            ok = bool(ak.all(is_photon))
            print(f"  {photon_link} points to photons: {ok}{first_failure(is_photon)}")
            if not ok:
                failures.append(f"{photon_link}: not a photon")
        for old, column in LEGACY_PHOTON_MAP.items():
            if not usable(["primary_photon_" + old, photon_link], [column]):
                continue
            ok = equal(r["primary_photon_" + old], n[column][r[photon_link]])
            print(f"  primary_photon_{old} == {column}: {ok}")
            if not ok:
                failures.append(f"primary_photon_{old}")
        if usable(["primary_photon_converted", photon_link], ["particle_end_process_type", "particle_end_process_subtype"]):
            idx = r[photon_link]
            converted = (n["particle_end_process_type"][idx] == 2) & (n["particle_end_process_subtype"][idx] == 14)
            ok = equal(r["primary_photon_converted"], ak.values_astype(converted, np.int32))
            print(f"  primary_photon_converted == ended by conversion: {ok}")
            if not ok:
                failures.append("primary_photon_converted")

        leg_columns = ["conv_vtx_in_particle_idx", "conv_el_vtx_idx"]

        def primary_leg():
            """Candidate legs of primary photons; only for mappings whose usable() includes leg_columns."""
            return n["conv_vtx_in_particle_idx"][n["conv_el_vtx_idx"]] >= 0

        for c in ("q", "px", "py", "pz"):
            if not usable(["conv_el_" + c], ["conv_el_" + c] + leg_columns):
                continue
            ok = equal(r["conv_el_" + c], n["conv_el_" + c][primary_leg()])
            print(f"  conv_el_{c} == primary-photon legs: {ok}")
            if not ok:
                failures.append(f"conv_el_{c} (legacy)")
        if usable(["conv_el_primary_photon_idx"], leg_columns):
            ok = equal(r["conv_el_primary_photon_idx"], n["conv_vtx_in_particle_idx"][n["conv_el_vtx_idx"]][primary_leg()])
            print(f"  conv_el_primary_photon_idx == conv_vtx_in_particle_idx: {ok}")
            if not ok:
                failures.append("conv_el_primary_photon_idx (legacy)")
        for c in "xyz":
            if not usable([f"conv_el_prod_{c}"], [f"conv_vtx_{c}"] + leg_columns):
                continue
            ok = equal(r[f"conv_el_prod_{c}"], n[f"conv_vtx_{c}"][n["conv_el_vtx_idx"]][primary_leg()])
            print(f"  conv_el_prod_{c} == conv_vtx_{c}: {ok}")
            if not ok:
                failures.append(f"conv_el_prod_{c} (legacy)")

        if "cell_conv_el_idx" in common and usable(["cell_conv_el_idx"], ["cell_conv_el_idx"] + leg_columns):
            # Schema-1 leg k is the k-th primary-photon leg in schema 2. The energy
            # attributed to primary-photon legs is unchanged, so a cell that had a
            # value keeps it unless the shower of a secondary-photon leg (absent in
            # schema 1) deposits more in the cell. It can neither become -1 nor
            # move to another primary-photon leg. A cell without a schema-1 value
            # can only gain a secondary-photon leg.
            leg_rows = ak.local_index(n["conv_el_vtx_idx"])[primary_leg()]
            ref_cell = r["cell_conv_el_idx"]
            new_cell = n["cell_conv_el_idx"]
            ok = bool(ak.all(ak.num(ref_cell) == ak.num(new_cell)))
            n_had = kept = to_secondary = gained = gained_primary = 0
            for is_primary, rows, rc, nc in zip(primary_leg(), leg_rows, ref_cell, new_cell) if ok else ():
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

        if "node_final_state_idx" in common and usable(["node_final_state_idx"], ["node_final_state_idx", "node_pdg_id", "particle_pdgid"]):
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
                broken = ak.any(ref_fs >= n_particles, axis=1)
                n_skipped = int(ak.sum(broken))
                ref_ok, new_ok = ref_fs[~broken], new_fs[~broken]
                linked = new_ok >= 0
                ok = (bool(ak.all((ref_ok >= 0) == linked))
                      and bool(ak.all(n["node_pdg_id"][~broken][linked] == n["particle_pdgid"][~broken][new_ok[linked]])))
                n_moved = int(ak.sum((ref_ok != new_ok) & linked)) if ok else -1
            print(f"  node_final_state_idx links the same nodes to particles of the same PDG ID: {ok} "
                  f"({n_moved} links to another particle row; {n_skipped} events skipped because schema 1 "
                  f"linked outside the particle table)")
            if not ok:
                failures.append("node_final_state_idx (legacy)")

        if "particle_isIso" in common and usable(["particle_isIso"], ["particle_isIso"]):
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

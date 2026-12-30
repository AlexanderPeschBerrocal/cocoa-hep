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
import hashlib
import json
import re
import sys
from collections import Counter
from contextlib import contextmanager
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
    "accepted tracks cross the calorimeter layers (multiply charged particles)": ("#362", "all"),
    "accepted tracks cross the calorimeter layers (tracks curling up in front of the calorimeter)": ("#10", "all"),
    "|track_d0| of accepted tracks <= distance of the production vertex from the beam axis (multiply charged particles)":
        ("#362", "all"),
}

# What each Type_of_running writes to the event tree in every run, if only with
# empty rows (OutputRunAction::BeginOfRunAction, issue #363): tables, and single
# columns. node_* depends on Save_truth_particle_graph and is checked with it.
TRUTH_RECORD = ("particle", "conv_vtx", "conv_el", "nucl_vtx", "nucl_dau")
MODE_TABLES = {
    "Standard": (*TRUTH_RECORD, "cell", "track", "topo"),
    "Detector_Response": (),
    "Detector_Geantino": (),
    "TopoClustering_debug": (),
    "PFlow_debug": (),
    "PFlow_debug_E_p_template": ("track",),
}
GEANTINO_LENGTHS = ("geantino_radiation_length_layers", "geantino_interaction_length_layers")
CLUSTER_COUNTS = tuple(f"{kind}_number_of_clusters_idx" for kind in ("neutral", "charge", "noise"))
MODE_COLUMNS = {
    "Detector_Response": tuple(f"response_{charge}_{e}" for charge in ("charge", "neutral") for e in ("transverse_energy", "energy")),
    "Detector_Geantino": ("geantino_init_eta", "geantino_init_phi", *GEANTINO_LENGTHS),
    "TopoClustering_debug": CLUSTER_COUNTS,
    "PFlow_debug": ("pion_in_tracks_list", "pion_eta", "pion_pt", "pion_epsilon_lead", "pion_n_90", "pion_rho",
                    "E_p_prime_list", "E_p_second_list", "deltaRPrime_prime_list", "deltaRPrime_second_list", "deltaR_list",
                    "S_prime_list", "is_leading_clust_eq_to_closest", "epsilon_matched_list", "rho_matched_list"),
    "PFlow_debug_E_p_template": ("pion_in_tracks_list", "pion_eta", "pion_pt", "E_div_p_template", "LHED",
                                 "pion_sigma_phi", "pion_sigma_eta"),
}
# Those with one value per event; the others have a list.
SCALAR_COLUMNS = {*MODE_COLUMNS["Detector_Response"], *CLUSTER_COUNTS, "geantino_init_eta", "geantino_init_phi"}

# Columns the checks read, by table. A column is required if its own table is in
# the checked tree and the other tables named with it have rows in this tree or
# in the companion tree: High_Tree has cell_* and track_* of its own, but not
# the particle_* and conv_el_* columns, which are in Low_Tree (issue #311).
# A missing column is a failure that names it, and only the checks that read it
# are skipped (issues #160, #296). tests/test_output_tools.py removes every
# column the checks read.
REQUIRED_COLUMNS = {
    ("particle",): (
        "pdgid", "q", "e", "pt", "eta", "phi", "g4_track_id", "truth_node_idx", "track_idx", "end_x", "end_y", "end_z",
        "end_e", "end_in_tracker", "end_material_idx", "end_volume_idx", "end_process_type", "end_process_subtype",
        "x0_tracker", "lambda_tracker", "n_scatters_tracker"),
    ("node",): ("idx", "pdg_id", "pt", "eta", "phi", "m", "isfinal", "prodx", "edge_start", "edge_end"),
    ("node", "particle"): ("final_state_idx",),
    **{(vtx,): (
        "x", "y", "z", "in_particle_idx", "in_ancestor_idx", "in_g4_track_id", "in_pdgid", "in_x0", "in_lambda",
        "material_idx", "volume_idx", *extra)
       for vtx, extra in (("conv_vtx", ("in_e", "in_creator_type", "in_creator_subtype", "ep_idx", "em_idx")),
                          ("nucl_vtx", ("process_subtype", "n_dau_total", "n_dau_charged")))},
    **{(out,): ("vtx_idx", "e", "px", "py", "pz", "q", "calo_reached", "calo_e", "calo_x", "calo_y", "calo_z", *extra)
       for out, extra in (("conv_el", ("pdgid",)), ("nucl_dau", ()))},
    ("cell",): ("e", "parent_idx", "parent_list", "parent_energy", "layer"),
    ("cell", "conv_el"): ("conv_el_idx",),
    ("cell", "topo"): ("topo_idx",),
    ("cell", "pflow"): ("pflow_object_idx",),
    ("track",): ("d0", "z0", "theta", "phi", "qoverp", "in_acceptance", "parent_idx", "pdgid"),
    ("track", "pflow"): ("pflow_object_idx",),
    ("supercluster",): ("topos", "N"),
    ("supercluster", "track"): ("track", "conv_track"),
    **{(f"{jet}_jet", table): ("constituents_jetIndex",) for jet, table in JETS.items()},
}
# Added within schema 2 (#118, #47, #345): absent in older files, but never in part.
OPTIONAL_GROUPS = (
    tuple(f"particle_calo_{k}" for k in ("reached", "e", "x", "y", "z")),
    tuple(f"gen_{k}" for k in ("n_final", "e_final", "n_dropped", "e_dropped")),
    tuple(f"particle_calo_{k}" for k in ("px", "py", "pz")),
    ("gen_n_lost", "gen_e_lost"),
    ("gen_event_number", "gen_weights", "gen_cross_section_pb", "gen_cross_section_error_pb"),
)
# Tables of Low_Tree that High_Tree points to.
COMPANION_TABLES = ("particle", "conv_el", "track", "cell")

# Columns that hold row numbers of a table, by the end of their name. They are
# used as indices, so they must be stored as integers (issue #275). topo_idx is
# a label, and particle_to_node_idx, cell_parent_list and supercluster_topos are
# vector<vector<float>>: those are only checked, never used as an index.
LINK_ENDINGS = ("_idx", "_jetIndex", "_edge_start", "_edge_end", "_cell_edge", "supercluster_track", "supercluster_conv_track")
FLOAT_LINKS = ("topo_idx", "particle_to_node_idx")
# Columns with a list per row; every other column of a table has one value per row.
NESTED_COLUMNS = ("cell_parent_list", "cell_parent_energy", "supercluster_topos", "particle_to_node_idx", "particle_to_node_weight")

ALL_TABLES = TRUTH_TABLES + ("cell", "track", "topo", "pflow", "supercluster") + tuple(f"{j}_jet" for j in JETS)

MD5_HEX = re.compile(r"[0-9a-f]{32}")
FINGERPRINT_FIELDS = ("geometry_fingerprint", "geometry_fingerprint_version", "geometry_fingerprint_v1")


def fingerprint_problems(run_info: dict) -> list[tuple[str, str]]:
    """(field, problem) for every missing or malformed geometry-fingerprint field, in all RunInfo rows.

    Also used by compare_outputs.py and merge_outputs.py. Files from before issue
    #171 have only geometry_fingerprint; files with a run_key (#124) are newer and
    have all three fields (#295). Only the format is checked: 32 lower-case
    hexadecimal digits, as TMD5 writes them (#160). A well-formed fingerprint does
    not authenticate the geometry; compare it with a reference file for that.
    """
    versioned = any(k in run_info for k in (*FINGERPRINT_FIELDS[1:], "run_key"))
    problems = []
    for name in FINGERPRINT_FIELDS if versioned else FINGERPRINT_FIELDS[:1]:
        if name not in run_info:
            problems.append((name, "missing"))
            continue
        for row, value in enumerate(run_info[name]):
            if name == "geometry_fingerprint_version":
                if value != 2:
                    problems.append((name, f"{value} instead of 2 in row {row}"))
            elif not MD5_HEX.fullmatch(str(value)):
                problems.append((name, f"{str(value)!r} is not an MD5 digest (32 hex digits) in row {row}"))
    return problems


class MissingColumn(Exception):
    """A check needs a column, or the row counts of a table, that the file does not have."""


class Columns:
    """The event tree; reading an absent column raises MissingColumn, and so does an unusable one:
    its nesting or row counts differ from those of its table, or it is a link that is not stored as integers."""

    def __init__(self, a: ak.Array, keys: list[str]) -> None:
        self.a, self.keys, self.read = a, set(keys), set()
        self.unusable: set[str] = set()

    def __getitem__(self, column: str) -> ak.Array:
        self.read.add(column)
        if column not in self.keys or column in self.unusable:
            raise MissingColumn(column)
        return self.a[column]


class Checker:
    def __init__(self, high_granularity: bool = False) -> None:
        self.high_granularity = high_granularity
        self.failures: list[str] = []
        self.known: list[str] = []
        self.passed = 0
        self.missing: set[str] = set()       # columns reported as missing or unusable
        self.columns: Columns | None = None  # what the checks read (for the tests)

    @contextmanager
    def block(self):
        """Checks that need the same columns: skipped from the first missing one on, the other blocks still run."""
        try:
            yield
        except MissingColumn as error:
            column = str(error)
            if column not in self.missing:   # not in REQUIRED_COLUMNS: must not go unnoticed
                self.missing.add(column)
                self.check(False, f"column {column} present")
            print(f"  skipped: checks that need {column}")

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
    n_high_cells: ak.Array | None = None     # cells per event in High_Tree (for Low_Tree)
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
    n_high = table_rows(f["High_Tree"], "cell") if tree == "Low_Tree" and "High_Tree" in names else None
    companion = {}
    if tree == "High_Tree" and "Low_Tree" in names:
        counts = {table: table_rows(f["Low_Tree"], table) for table in COMPANION_TABLES}
        companion = {table: n for table, n in counts.items() if n is not None}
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


def table_rows(tree, table: str) -> ak.Array | None:
    """Rows of a table per event, from the first of its columns in the tree; None without any."""
    for branch in table_branches(tree.keys(), table):
        column = tree[branch].array(library="ak")
        if column.ndim > 1:   # else malformed, reported when its own tree is checked
            return ak.num(column, axis=1)
    return None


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


def at_linked(column: ak.Array, index: ak.Array, otherwise) -> ak.Array:
    """column[index] with one entry per row of index: `otherwise` where the index is negative (no link).
    Keeps the rows, so that first_failure reports the right one (#293)."""
    return ak.fill_none(column[ak.mask(index, index >= 0)], otherwise, axis=1)


def root_random_seed(run_seed: int, version: int) -> int | None:
    """Seed of ROOT's gRandom for a run seed, as in include/Root_random_seed.hh; None for an unknown version."""
    if version not in (1, 2):
        return None
    if version == 2 and 1 <= run_seed < 2**32:   # one-to-one (#257)
        z = run_seed
        z = (z ^ z >> 16) * 0x85EBCA6B % 2**32
        z = (z ^ z >> 13) * 0xC2B2AE35 % 2**32
        return z ^ z >> 16
    z = (run_seed + 0x9E3779B97F4A7C15) % 2**64
    z = (z ^ z >> 30) * 0xBF58476D1CE4E5B9 % 2**64
    z = (z ^ z >> 27) * 0x94D049BB133111EB % 2**64
    z ^= z >> 31
    return (z ^ z >> 32) % 2**32 or 1


def root_seed_problems(run_info: dict) -> list[str]:
    """What is wrong with root_random_seed in each complete RunInfo row. Files without
    root_random_seed_version (issue #31 to #257) have version 1."""
    if "root_random_seed" not in run_info:
        return ["root_random_seed missing"]
    # Before any conversion: int() takes 2.9 for 2 and raises for NaN.
    problems = [f"{name} {value} in row {row} is {run_info[name].dtype}, not an integer"
                for name in ("run_seed", "root_random_seed", "root_random_seed_version")
                if name in run_info and run_info[name].dtype.kind not in "iu"
                for row, value in enumerate(run_info[name])]
    if problems:
        return problems
    versions = run_info.get("root_random_seed_version", np.ones(len(run_info["run_seed"]), dtype=int))
    for row, (seed, recorded, version) in enumerate(zip(run_info["run_seed"], run_info["root_random_seed"], versions)):
        expected = root_random_seed(int(seed), int(version))
        if expected is None:
            problems.append(f"unknown root_random_seed_version {version} in row {row}")
        elif int(recorded) != expected:
            problems.append(f"{recorded} instead of {expected} for run seed {seed} in row {row}, version {version}")
    return problems


OVERLAP_FIELDS = ("tracker_gdml_placements_checked", "tracker_gdml_placements_overlapping")


def overlap_problems(run_info: dict, configs: list[dict | None]) -> list[str]:
    """What is wrong with the result of the overlap check inside an imported tracker (#341) in each
    complete RunInfo row: 0 <= overlapping <= checked if a tracker was imported and the row's
    configuration has the check on, else both numbers are -1. Without a readable configuration
    (reported elsewhere) the numbers only have to agree with each other and with the import."""
    missing = [name for name in (*OVERLAP_FIELDS, "tracker_gdml_file") if name not in run_info]
    if missing:
        return [f"{name} missing" for name in missing]
    problems = [f"{name} is {run_info[name].dtype}, not an integer" for name in OVERLAP_FIELDS
                if run_info[name].dtype.kind not in "iu"]
    if problems:
        return problems
    for row, (checked, overlapping, file, config) in enumerate(
            zip(*(run_info[name] for name in OVERLAP_FIELDS), run_info["tracker_gdml_file"], configs)):
        unchecked = (checked, overlapping) == (-1, -1)
        if not unchecked and not 0 <= overlapping <= checked:
            problems.append(f"{overlapping} of {checked} placements overlap in row {row}")
            continue
        geometry = config.get("Geometry_definition") if config is not None else None
        if not str(file):
            if not unchecked:
                problems.append(f"{checked} placements checked without an imported tracker in row {row}")
        elif isinstance(geometry, dict):
            # Check_Geometry_overlap_only switches the check on as well.
            enabled = any(bool(geometry.get(key)) for key in ("Check_Geometry_overlap", "Check_Geometry_overlap_only"))
            if enabled == unchecked:
                problems.append(f"{checked} placements checked in row {row}, but its Check_Geometry_overlap is "
                                + ("on" if enabled else "off"))
    return problems


# Transport limits (0 = off): RunInfo field, key in Geometry_definition, value without the
# key, and the RunInfo counts of the tracks killed by the limit.
TRANSPORT_LIMITS = (
    ("max_charged_track_length_in_field_mm", "Max_charged_track_length_in_field_mm", 1.0e6,
     ("n_tracks_killed_field_length",)),
    ("calorimeter_neutron_ekin_cut_mev", "Calorimeter_neutron_ekin_cut_mev", 0.0, ("n_tracks_killed_neutron_ekin",)),
    ("calorimeter_time_cut_ns", "Calorimeter_time_cut_ns", 0.0, ("n_tracks_killed_time",)),
    ("kill_particles_entering_calorimeter", "Kill_particles_entering_calorimeter", False,
     ("n_tracks_killed_calorimeter_entry", "n_tracks_killed_calorimeter_start")),
)


def configured_limit(config: dict | None, key: str, default) -> float | None:
    """The value of a transport limit in the configuration, its default without the key, None if unknown."""
    geometry = config.get("Geometry_definition", {}) if config is not None else None
    if not isinstance(geometry, dict):
        return None
    value = geometry.get(key)
    if value is None:   # an explicit null was read as omitted before issue #193
        value = default
    return float(value) if isinstance(value, (int, float)) else None


def limit_problems(run_info: dict, configs: list[dict | None], limit: tuple) -> list[str]:
    """What is wrong with one of TRANSPORT_LIMITS in each complete RunInfo row (#289): it must be
    finite and >= 0, equal the configured value, and be on (> 0) if it killed tracks. Limits
    stored as float (before issues #194 and #223) are compared in float precision, in which a
    tiny limit is 0 and a huge one infinite."""
    name, key, default, counts = limit
    if name not in run_info:
        # Files from before the limit have neither the value nor the counts.
        return [f"{name} missing"] if any(count in run_info for count in counts) else []
    problems = [f"{field} is {run_info[field].dtype}, not {expected}"
                for field, kinds, expected in ((name, "iuf", "a number"), *((c, "iu", "an integer") for c in counts))
                if field in run_info and run_info[field].dtype.kind not in kinds]
    if problems:
        return problems
    legacy = run_info[name].dtype == np.float32
    for row, (value, config) in enumerate(zip(run_info[name], configs)):
        expected = configured_limit(config, key, default)
        with np.errstate(over="ignore", under="ignore"):
            stored = float(np.float32(expected)) if legacy and expected is not None else expected
        if not value >= 0 or (np.isinf(value) and not (legacy and stored == np.inf)):
            problems.append(f"{value} in row {row} is not a finite number >= 0")
            continue
        if stored is not None and float(value) != stored:
            problems.append(f"{value} in row {row}, but its configuration gives {expected}")
        for count in (c for c in counts if c in run_info):
            killed = run_info[count][row]
            if killed < 0:
                problems.append(f"{count} is {killed} in row {row}")
            # A positive limit can be stored as 0 in float precision: off only if the configuration says so.
            elif killed > 0 and value == 0 and not (legacy and expected != 0):
                problems.append(f"{killed} tracks killed ({count}) in row {row}, but the limit is off")
    return problems


def weight_names(run_info: dict, row: int) -> list[str] | None:
    """The names in RunInfo.gen_weight_names, or None if they are not a JSON list of strings."""
    try:
        names = json.loads(str(run_info["gen_weight_names"][row]))
    except ValueError:
        return None
    return names if isinstance(names, list) and all(isinstance(name, str) for name in names) else None


CALIBRATION_FIELDS = ("calibration_md5", "calibration_tables", "calibration_paths")


def calibration_problems(run_info: dict) -> list[str]:
    """Why RunInfo.calibration_* do not describe the tables a run has read (#102)."""
    problems = [f"{field} missing" for field in CALIBRATION_FIELDS if field not in run_info]
    if problems:
        return problems
    for row, (total, tables, paths) in enumerate(zip(*(run_info[field] for field in CALIBRATION_FIELDS))):
        try:
            tables, paths = json.loads(str(tables)), json.loads(str(paths))
            digests = [(t["path"] + "", t["md5"] + "", t["text"] + "") for t in tables]
            if not digests or not isinstance(paths, list) or len(paths) != len(digests) or not all(isinstance(p, str) and p for p in paths):
                raise ValueError
        except (ValueError, TypeError, KeyError):
            problems.append(f"calibration_tables or calibration_paths in row {row} is not a JSON list with one entry per table")
            continue
        for path, digest, text in digests:
            # Bytes that are not UTF-8 are stored as U+FFFD; the text then has another MD5.
            if "\ufffd" not in text and hashlib.md5(text.encode()).hexdigest() != digest:
                problems.append(f"MD5 of {path} in row {row} does not belong to its text")
        if hashlib.md5("".join(f"{path}={digest}\n" for path, digest, _ in digests).encode()).hexdigest() != str(total):
            problems.append(f"calibration_md5 in row {row} does not belong to calibration_tables")
    return problems


def hepmc_md5_problems(run_info: dict) -> list[str]:
    """Why RunInfo.hepmc_events_md5 is not what a run writes (#365). Empty is valid for
    HepMC input from a pipe, which COCOA cannot read twice."""
    problems = []
    for row, digest in enumerate(map(str, run_info["hepmc_events_md5"])):
        if digest and not re.fullmatch("[0-9a-f]{32}", digest):
            problems.append(f"'{digest}' in row {row} is not an MD5 digest")
        elif digest and generator(run_info, row) not in ("hepmcAscii", None):
            problems.append(f"set in row {row}, whose generator is not hepmcAscii")
    return problems


def missing_rows(run_info: dict) -> list[str]:
    """RunInfo fields with fewer entries than the tree has rows."""
    n_rows = max(map(len, run_info.values()))
    return [f"{name} in row {row}" for name, values in run_info.items() for row in range(len(values), n_rows)]


def same_rows(x: ak.Array, y: ak.Array) -> bool:
    """Both have the same number of rows in every event."""
    return np.array_equal(ak.to_numpy(ak.num(x, axis=1)), ak.to_numpy(ak.num(y, axis=1)))


def first_event(ok) -> str:
    """' (first at event E)' for the first False of one boolean per event, else ''."""
    bad = np.flatnonzero(~np.asarray(ok, dtype=bool))
    return f" (first at event {bad[0]})" if len(bad) else ""


def is_link(column: str) -> bool:
    # <kind>_number_of_clusters_idx (TopoClustering_debug) is a count per event.
    return column.endswith(LINK_ENDINGS) and column not in FLOAT_LINKS and column not in CLUSTER_COUNTS


def link_type_problem(column: ak.Array) -> str | None:
    """The type of a link column that cannot be used as an index, or None. Also used by compare_outputs.py."""
    # The stored type also counts without any value; only an array made in memory can have none (unknown).
    leaves = ak.flatten(column, axis=None).layout
    return None if leaves.is_unknown or np.dtype(leaves.dtype).kind in "iu" else str(leaves.dtype)


def nesting_problem(column: ak.Array, nested: bool = False) -> str | None:
    """How the nesting differs from one value (or, if nested, one list) per row of a table, or None."""
    if column.ndim == 1:
        return "one value per event"
    return None if column.ndim == 2 + nested else f"{column.ndim - 1} instead of {1 + nested} list levels"


def first_failure(ok: ak.Array) -> str:
    """' (first at event E, row R)' for the first False of a per-event boolean array, else ''.
    The array must have one entry per table row: a filtered one gives wrong row numbers."""
    for event, row in enumerate(ak.to_list(ok)):
        for index, value in enumerate(row):
            if not value:
                return f" (first at event {event}, row {index})"
    return ""


def parse_config(text: str):
    """Parse JSON as COCOA does (JsonCpp, issue #282): // and /* */ comments, trailing commas,
    and numbers such as "1.", "01" and "+1" are allowed. The content of strings is not touched."""
    def token(match):
        t = match[0]
        if t[0] == '"':
            return t
        if t[0] == "/":
            return " "
        try:
            json.loads(t)
            return t
        except ValueError:
            return repr(float(t))
    string = r'"(?:\\.|[^"\\])*"'
    text = re.sub(string + r"|/\*.*?\*/|//[^\r\n]*|[-+]?[0-9][-+.0-9eE]*", token, text.lstrip("\ufeff"), flags=re.S)
    text = re.sub(string + r"|,(?=\s*[]}])", lambda m: m[0] if m[0] != "," else "", text, flags=re.S)
    return json.loads(text, strict=False)


def run_configuration(run_info: dict, row: int = 0) -> dict | None:
    """The run's configuration from RunInfo.config_json, or None."""
    try:
        config = parse_config(str(run_info["config_json"][row]))
    except (KeyError, IndexError, ValueError):
        return None
    return config if isinstance(config, dict) else None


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


def layer_radii(config: dict | None, tree: str, r_inner: float, materials: dict) -> np.ndarray | None:
    """Radius of the middle of every calorimeter layer in the barrel (mm), to which COCOA extrapolates
    the tracks, computed as in Config_reader_func.cc; None if it cannot be determined. In the endcaps
    the layers have the same thickness in units of the tracker region's length, i.e. |z| = radius * z_max / r_max."""
    try:
        geometry = config["Geometry_definition"]
        layers = geometry["High_Granularity_detector" if tree == "High_Tree" else "Detector_granularity"]
        names = [str(name) for name in materials["name"]]
        radii, inner = [], r_inner
        for widths, material, unit in (("Width_of_ECAL_layers_in_X0", "Material_ECAL", "x0_mm"),
                                       ("Width_of_HCAL_layers_in_Lambda_int", "Material_HCAL", "lambda_mm")):
            if radii:
                inner += geometry.get("Layer_gap") or 0.0
            length = float(materials[unit][names.index(material)])
            for width in np.concatenate([np.atleast_1d(w) for w in layers[widths]]).astype(float):
                radii.append(inner + 0.5 * width * length)
                inner += width * length
        return np.array(radii)
    except (TypeError, KeyError, ValueError):
        return None


def on_layers(points: np.ndarray, radii: np.ndarray, r_max: float, z_max: float, slack: np.ndarray) -> np.ndarray:
    """For each track, whether its points (track, layer, xyz) lie on the calorimeter layers, all in the
    barrel or all in one endcap, on a line that leaves the tracker region through that surface.
    slack: tolerance of each track in mm, in addition to the rounding.

    The radius in an endcap is not limited by itself: a track that curls up in the field enters
    it at a large angle to the axis, and its line can end far outside. Its entry point cannot."""
    x, y, z = (points[..., i].astype(np.float64) for i in range(3))
    with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
        r = np.hypot(x, y)
        depth = radii * z_max / r_max
        # Single precision of the extrapolation, which grows with the distance.
        tol = slack[:, None] + 1e-5 * np.sqrt(r**2 + z**2)
        barrel = np.all(np.abs(r - radii) < tol, axis=1)
        endcap = np.all(np.abs(np.abs(z) - depth) < tol, axis=1) & (np.abs(np.sum(np.sign(z), axis=1)) == len(radii))
        if len(radii) > 1:
            dx, dy, dz = (v[:, 1] - v[:, 0] for v in (x, y, z))
            tol = tol[:, 0]
            # Barrel: the outward crossing of the line with r = r_max.
            a, b = dx**2 + dy**2, x[:, 0] * dx + y[:, 0] * dy
            t = (-b + np.sqrt(np.maximum(b**2 - a * (r[:, 0]**2 - r_max**2), 0))) / a
            barrel &= np.abs(z[:, 0] + t * dz) <= z_max + tol
            # Endcap: the crossing with |z| = z_max.
            t = (z_max - np.abs(z[:, 0])) / (np.abs(z[:, 1]) - np.abs(z[:, 0]))
            endcap &= np.hypot(x[:, 0] + t * dx, y[:, 0] + t * dy) <= r_max + tol * (1 + np.abs(t))
    return barrel | endcap


def check_accepted_tracks(c: Checker, length: dict, field: np.ndarray, smeared: bool, radii: np.ndarray | None,
                          r_max: float, z_max: float) -> None:
    """Tracks with track_in_acceptance 1 are possible in the configured detector (#363).

    Other tracks are not checked: a track that misses the calorimeter has placeholders
    (-1e7 for the perigee, -1e6 for a projection). field is the magnetic field (T) of each event;
    without a field, d0 and z0 are always placeholders."""
    a = c.columns
    n_tracks = ak.to_numpy(length["track"])
    per_track = lambda values: np.repeat(values, n_tracks)
    flat = lambda column: ak.to_numpy(ak.flatten(column)).astype(np.float64)
    with c.block():
        flag = a["track_in_acceptance"]
        valid = (flag == 0) | (flag == 1)
        c.check(bool(ak.all(valid)), "track_in_acceptance is 0 or 1" + first_failure(valid))
    with c.block():
        accepted = flat(a["track_in_acceptance"]) == 1
        in_field = per_track(field) != 0

        def check(ok, message, **known):
            """ok for every accepted track. The tracks of each known defect (label=mask) are
            checked separately, so that it does not hide a failure of the others."""
            rest = accepted.copy()
            for label, mask in known.items():
                selected, rest = rest & mask, rest & ~mask
                if np.any(selected):
                    name = f"{message} ({label.replace('_', ' ')})"
                    c.check(bool(np.all(ok[selected])), name + first_failure(ak.unflatten(ok | ~selected, n_tracks)), name)
            c.check(bool(np.all(ok[rest])), message + first_failure(ak.unflatten(ok | ~rest, n_tracks)))

        with c.block():
            finite = np.ones(len(accepted), dtype=bool)
            for k in ("d0", "z0", "theta", "phi", "qoverp"):
                finite &= np.isfinite(flat(a[f"track_{k}"]))
            check(finite, "track_{d0,z0,theta,phi,qoverp} of accepted tracks finite")

        # Charge, q/p and production radius of the particle, or of the conversion of a leg.
        multiple, vertex_r = np.zeros(len(accepted), dtype=bool), None
        if "particle" in length:
            parent, n = a["track_parent_idx"], length["particle"]
            if not valid_index(parent, n + length.get("conv_el", 0), 0):
                return   # reported by the link checks
            to_particle = ak.where(parent < n, parent, -1)
            multiple = np.abs(flat(at_linked(a["particle_q"], to_particle, 1))) > 1
            vertex_r = at_linked(np.hypot(a["particle_prod_x"], a["particle_prod_y"]), to_particle, 0)
            q_over_p = at_linked(a["particle_q"] / (a["particle_pt"] * np.cosh(a["particle_eta"])), to_particle, 0)
            if ak.any(parent >= n):
                vertex = a["conv_el_vtx_idx"]
                if not valid_index(vertex, length.get("conv_vtx", 0), 0):
                    return
                leg_r = np.hypot(a["conv_vtx_x"], a["conv_vtx_y"])[vertex]
                to_leg = ak.where(parent < n, -1, parent - n)
                vertex_r = vertex_r + at_linked(leg_r, to_leg, 0)
                leg_p = np.sqrt(a["conv_el_px"]**2 + a["conv_el_py"]**2 + a["conv_el_pz"]**2)
                q_over_p = q_over_p + at_linked(a["conv_el_q"] / leg_p, to_leg, 0)
            vertex_r = flat(vertex_r)
            if not smeared:
                # Also decides below which tracks curl up, i.e. are excused by #10.
                q_over_p = flat(q_over_p)
                check(np.abs(flat(a["track_qoverp"]) - q_over_p) <= 1e-5 * np.abs(q_over_p),
                      "track_qoverp of accepted tracks is q/p of the particle or conversion leg")
        d0 = np.abs(flat(a["track_d0"]))
        with np.errstate(divide="ignore", invalid="ignore"):   # radius of the helix; the charge cancels
            rho = np.sin(flat(a["track_theta"])) / np.abs(flat(a["track_qoverp"]) * per_track(field) * 0.299792458)

        if radii is not None:
            columns = [[f"track_{axis}_layer_{i}" for axis in "xyz"] for i in range(len(radii))]
            usable = all(k in a.keys and k not in a.unusable and same_rows(a[k], a["track_in_acceptance"])
                         for layer in columns for k in layer)   # else reported with the table
            if usable:
                points = np.stack([np.stack([flat(a[k]) for k in layer], axis=1) for layer in columns], axis=1)
                # COCOA leaves out d0 where the helix reaches r_max if rounding puts
                # d0 beyond the vertex: up to d0^2 / (2 r_max) in radius.
                offset = vertex_r if vertex_r is not None else np.nan_to_num(np.minimum(d0, r_max))
                ok = on_layers(points, radii, r_max, z_max, 1.0 + offset**2 / (2 * r_max))
                # Without a field: straight from the vertex over the length R of
                # the layer, also beyond the barrel's length.
                if vertex_r is not None:
                    off = np.abs(np.hypot(points[..., 0], points[..., 1]) - radii)
                    straight = np.all((off <= vertex_r[:, None] + 1.0) & np.isfinite(points[..., 2]), axis=1)
                    ok = np.where(in_field, ok, straight)
                else:
                    ok |= ~in_field
                # The largest distance of the helix from the axis, as the extrapolation takes it.
                curling = in_field & (2 * rho + d0 < r_max + 1.0)
                check(ok, "accepted tracks cross the calorimeter layers", multiply_charged_particles=multiple,
                      tracks_curling_up_in_front_of_the_calorimeter=curling)
        if vertex_r is not None and not smeared:
            # The vertex is on the circle, so the closest approach to the axis is
            # not farther away. COCOA computes d0 as the difference of the circle's
            # radius rho and the distance of its centre, in single precision.
            check(~in_field | (d0 <= vertex_r + 0.01 + 1e-6 * np.where(np.isfinite(rho), rho, 0)),
                  "|track_d0| of accepted tracks <= distance of the production vertex from the beam axis",
                  multiply_charged_particles=multiple)


def check_geantino(c: Checker, d: Data, n_layers: int | None) -> None:
    """The material scan (Detector_Geantino, #363). A ray through a gap may have no material in any layer."""
    a = c.columns
    usable = {k for k in MODE_COLUMNS["Detector_Geantino"] if k in d.keys and k not in c.missing}
    for column, limit, name in (("geantino_init_eta", 10.0, "10"), ("geantino_init_phi", 2 * np.pi, "2 pi")):
        if column in usable:
            ok = np.abs(ak.to_numpy(a[column])) <= limit   # false for NaN
            c.check(bool(np.all(ok)), f"|{column}| <= {name}" + first_event(ok))
    for column in (k for k in GEANTINO_LENGTHS if k in usable):
        if n_layers is not None:
            # In front of the calorimeter, then the ECAL layers, the iron gap and the HCAL layers.
            ok = ak.to_numpy(ak.num(a[column], axis=1)) == n_layers + 2
            c.check(bool(np.all(ok)), f"{column} has {n_layers + 2} values" + first_event(ok))
        ok = np.isfinite(a[column]) & (a[column] >= 0)
        c.check(bool(ak.all(ok)), f"{column} finite and >= 0" + first_failure(ok))


def run_checks(d: Data) -> Checker:
    c = Checker(high_granularity=d.tree in ("Low_Tree", "High_Tree"))
    keys = d.keys
    a = c.columns = Columns(d.a, keys)
    n_events = len(d.a)
    print(f"{d.path} [{d.tree}]: {n_events} events, {len(keys)} branches")

    # ---- Run-level trees ----------------------------------------------------
    print("Run-level trees")
    for name, content in (("RunInfo", d.run_info), ("Materials", d.materials), ("Volumes", d.volumes)):
        c.check(bool(content), f"tree {name} present")
    run_info, materials, volumes = d.run_info, d.materials, d.volumes
    if not (run_info and materials and volumes):
        return c
    lost = missing_rows(run_info)
    c.check(not lost, f"every RunInfo field has a value in every row (missing: {', '.join(lost)})")
    if lost:
        if any(len(values) == 0 for values in run_info.values()):
            return c
        # Reported; the last value stands in, so that the other checks can go on.
        n_rows = max(map(len, run_info.values()))
        run_info = {name: values[np.minimum(np.arange(n_rows), len(values) - 1)] for name, values in run_info.items()}
    n_runs = len(run_info["schema_version"])
    merged = n_runs > 1
    if merged:
        print(f"  {n_runs} RunInfo rows (merged file)")
    c.check(bool(np.all(run_info["schema_version"] == 2)), "RunInfo.schema_version == 2")
    c.check(int(np.sum(run_info["n_events_processed"])) == n_events,
            "RunInfo.n_events_processed (summed over the RunInfo rows) equals the number of entries")
    problems = fingerprint_problems(run_info)
    for name in FINGERPRINT_FIELDS:
        found = [problem for field, problem in problems if field == name]
        c.check(not found, f"RunInfo.{name} valid ({'; '.join(found)})")
    if merged:
        # One Materials/Volumes index space for all runs needs one geometry (#124).
        for name in (k for k in FINGERPRINT_FIELDS if k in run_info):
            c.check(len(set(map(str, run_info[name]))) == 1,
                    f"all RunInfo rows have the same {name} (files with different geometries "
                    "cannot share Materials and Volumes)")
        c.check("run_key" in run_info, "RunInfo.run_key present (needed to assign the events of a merged file to its runs)")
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
    # Files from before issue #31 have none of these; run_key (#124) is newer than the ROOT seed.
    if any(k in run_info for k in ("root_random_seed", "root_random_seed_version", "run_key")):
        problems = root_seed_problems(d.run_info)
        c.check(not problems, f"RunInfo.root_random_seed belongs to run_seed ({'; '.join(problems)})")

    configs = [run_configuration(run_info, i) for i in range(n_runs)]
    # Files from before issue #341 have neither field.
    if any(k in run_info for k in OVERLAP_FIELDS):
        problems = overlap_problems(run_info, configs)
        c.check(not problems, f"RunInfo.tracker_gdml_placements_* valid ({'; '.join(problems)})")
        if not problems:
            for row, (checked, overlapping) in enumerate(zip(*(run_info[k] for k in OVERLAP_FIELDS))):
                if overlapping > 0:
                    print(f"  note: {overlapping} of {checked} placements inside the imported tracker overlap (RunInfo row {row})")

    # Files from before issue #102 have none of these.
    if any(k in run_info for k in CALIBRATION_FIELDS):
        problems = calibration_problems(run_info)
        c.check(not problems, f"RunInfo.calibration_* valid ({'; '.join(problems)})")

    # Files from before issue #365 do not have it.
    if "hepmc_events_md5" in run_info:
        problems = hepmc_md5_problems(run_info)
        c.check(not problems, f"RunInfo.hepmc_events_md5 valid ({'; '.join(problems)})")

    # Written since the first schema-2 file, and valid because COCOA read it.
    # Missing or unreadable means that the layer and truth-graph checks below
    # cannot be done: not a pass (#282).
    c.check("config_json" in run_info, "RunInfo.config_json present (needed for the layer and truth-graph checks)")
    if "config_json" in run_info:
        c.check(None not in configs, "RunInfo.config_json is readable (needed for the layer and truth-graph checks)")
    for limit in TRANSPORT_LIMITS:
        problems = limit_problems(run_info, configs, limit)
        c.check(not problems, f"RunInfo.{limit[0]} valid ({'; '.join(problems)})")
    c.check("in_tracker" in volumes, "Volumes.in_tracker present")
    # COCOA's default is Standard. RunInfo has the mode also without a configuration.
    modes = {config.get("Type_of_running", "Standard") if config is not None
             else str(run_info["type_of_running"][i]) if "type_of_running" in run_info else None
             for i, config in enumerate(configs)}
    mode = modes.pop() if len(modes) == 1 else None
    if mode not in MODE_TABLES:
        mode = None
        print("  note: running mode undetermined; the truth tables are required")

    # ---- Event-level and table structure --------------------------------------
    print("Structure")
    event_run = np.zeros(n_events, dtype=int)  # also single-run files without run_key
    if d.tree != "High_Tree":
        c.check("event_id" in keys and "run_seed" in keys, "event_id and run_seed present")
        has_key = "run_key" in keys and "run_key" in run_info
        if merged:
            c.check("run_key" in keys, "run_key present in every event of a merged file")
        elif not has_key:
            # Files from before issue #124 have it neither here nor in RunInfo.
            c.check("run_key" not in keys and "run_key" not in run_info, "run_key and RunInfo.run_key both present (or both absent)")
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
                c.check(bool(np.all(ak.to_numpy(a["run_seed"]) == run_info["run_seed"][0])), "run_seed equals RunInfo.run_seed in every event")
        if "gen_weights" in keys or "gen_weight_names" in run_info:
            # Weights of the generator event, named once per run (#112).
            # Another nesting is reported below.
            nested = "gen_weights" in keys and nesting_problem(d.a["gen_weights"]) is None
            c.check("gen_weights" in keys and "gen_weight_names" in run_info,
                    "gen_weights and RunInfo.gen_weight_names are both present")
            if "gen_weight_names" in run_info:
                names = [weight_names(run_info, i) for i in range(n_runs)]
                c.check(None not in names, "RunInfo.gen_weight_names is a JSON list of names")
                if nested and None not in names:
                    expected = np.array([len(n) for n in names])[event_run]
                    ok = ak.to_numpy(ak.num(d.a["gen_weights"], axis=1)) == expected
                    c.check(bool(np.all(ok)), "gen_weights has one value per name in RunInfo.gen_weight_names" + first_event(ok))
            if nested:
                ok = ak.to_numpy(ak.all(np.isfinite(d.a["gen_weights"]), axis=1))
                c.check(bool(np.all(ok)), "gen_weights finite" + first_event(ok))
            if "gen_cross_section_pb" in keys and "gen_cross_section_error_pb" in keys:
                value, error = (ak.to_numpy(d.a[f"gen_cross_section_{k}"]) for k in ("pb", "error_pb"))
                ok = (np.isfinite(value) & np.isfinite(error)) | (np.isnan(value) & np.isnan(error))
                c.check(bool(np.all(ok)), "gen_cross_section_pb and its error are finite, or both NaN" + first_event(ok))
    removed = [k for k in keys if k.startswith(("primary_photon_", "nucl_int_")) or k in ("conv_el_primary_photon_idx", "conv_el_prod_x")]
    c.check(not removed, f"schema-1 branches removed (found: {removed[:3]})")

    wrong_nesting = {k: problem for k in keys if is_link(k) or k == "gen_weights" or any(k.startswith(t + "_") for t in ALL_TABLES)
                     if (problem := nesting_problem(d.a[k], k in NESTED_COLUMNS))}
    c.check(not wrong_nesting, "columns have one value or list per table row (not: "
            + ", ".join(f"{k} ({problem})" for k, problem in wrong_nesting.items()) + ")")
    a.unusable.update(wrong_nesting)
    c.missing.update(wrong_nesting)
    length = {}
    for table in ALL_TABLES:
        branches = table_branches(keys, table)
        if table.endswith("_jet"):
            branches = [b for b in branches if b != f"{table}_constituents_jetIndex"]
        if table == "supercluster":
            branches = [b for b in branches if b != "supercluster_topos"]
        if not branches:
            if table in MODE_TABLES.get(mode, TRUTH_RECORD) and not (table in TRUTH_RECORD + ("topo",) and d.tree == "High_Tree"):
                c.check(False, f"table {table}_* present")
            continue
        branches = [b for b in branches if b not in wrong_nesting]
        if not branches:
            continue
        counts = {b: ak.to_numpy(ak.num(d.a[b], axis=1)) for b in branches}
        # The row counts most columns agree on, so that one bad column does not
        # take the table with it. Checks that need a bad column are skipped.
        reference = Counter(n.tobytes() for n in counts.values()).most_common(1)[0][0]
        mismatched = [b for b, n in counts.items() if n.tobytes() != reference]
        a.unusable.update(mismatched)
        c.missing.update(mismatched)
        c.check(not mismatched, f"{table}_* branches have equal lengths (mismatch: {mismatched[:3]})")
        length[table] = ak.num(d.a[next(b for b in branches if b not in mismatched)], axis=1)
    wrong_type = {k: t for k in keys if is_link(k) and (t := link_type_problem(d.a[k]))}
    c.check(not wrong_type, "link columns are stored as integers (not: "
            + ", ".join(f"{k} ({t})" for k, t in wrong_type.items()) + ")")
    a.unusable.update(wrong_type)
    c.missing.update(wrong_type)
    if mode in MODE_COLUMNS:
        # The other running modes write single columns instead of (or next to) tables (#363).
        lost = [k for k in MODE_COLUMNS[mode] if k not in keys]
        c.check(not lost, f"columns of {mode} present (missing: {', '.join(lost)})")
        wrong = [k for k in MODE_COLUMNS[mode] if k in keys and d.a[k].ndim != (1 if k in SCALAR_COLUMNS else 2)]
        c.check(not wrong, f"columns of {mode} have one value or one list per event (not: {', '.join(wrong)})")
        c.missing.update(lost + wrong)
    if mode == "Detector_Geantino":
        check_geantino(c, d, layer_count(configs[0], d.tree))
    if d.tree != "High_Tree" and any(config and config.get("Type_of_running", "Standard") == "Standard"
                                     and config.get("Do_superclustering", False) for config in configs):
        c.check("supercluster" in length, "table supercluster_* present (Do_superclustering)")   # #314
    # Row counts of the other tree (High_Tree -> Low_Tree, Low_Tree -> cells of
    # High_Tree). Without usable counts the checks that need them are skipped
    # and the reason is a failure (#311).
    other = {}
    if d.tree == "High_Tree":
        other = {("Low_Tree", table): d.companion_rows.get(table) for table in COMPANION_TABLES}
    elif "high_cell_to_low_cell_edge" in keys or "low_cell_to_high_cell_edge" in keys:
        other = {("High_Tree", "cell"): d.n_high_cells}
    for (tree, table), n in other.items():
        c.check(n is not None, f"{tree} has the table {table}_* that {d.tree} points to")
        if n is not None:
            c.check(len(n) == n_events, f"{tree} ({table}_*) has as many events as {d.tree} ({len(n)} and {n_events})")
        if n is None or len(n) != n_events:
            c.missing.add(f"the rows of {tree} {table}_*")

    def other_rows(tree, table):
        n = other.get((tree, table))
        if n is None or len(n) != n_events:
            raise MissingColumn(f"the rows of {tree} {table}_*")
        return n

    def rows(table):
        """Rows per event of the table that this tree's indices point to (none if it is absent)."""
        if table in length:
            return length[table]
        if ("Low_Tree", table) in other:
            return other_rows("Low_Tree", table)
        return np.zeros(n_events, dtype=np.int64)

    def graph_tracks():
        """The high-granularity graph is built from the high cells and the tracks of Low_Tree."""
        return other_rows("Low_Tree", "track") if d.tree == "High_Tree" else rows("track")

    if "cell" in length:
        if "cell_pflow_object_idx" in keys:
            with c.block():
                c.check(np.array_equal(ak.to_numpy(ak.num(a["cell_pflow_object_idx"], axis=1)), ak.to_numpy(length["cell"])),
                        "cell_pflow_object_idx has one row per cell")
        if "cell_parent_list" in keys and "cell_parent_energy" in keys:   # else reported below
            with c.block():
                c.check(bool(ak.all(ak.num(a["cell_parent_energy"], axis=2) == ak.num(a["cell_parent_list"], axis=2))),
                        "cell_parent_energy entries align with cell_parent_list")
    if "track" in length:
        layers = [k for k in keys if k.startswith("track_") and "_layer_" in k]
        ok = all(np.array_equal(ak.to_numpy(ak.num(a[k], axis=1)), ak.to_numpy(length["track"])) for k in layers if k not in wrong_nesting)
        c.check(ok, "track_{x,y,z}_layer_* have one row per track", "track_{x,y,z}_layer_* have one row per track")
        # One x, y, z column per calorimeter layer of this tree (#296).
        n_track_layers = layer_count(configs[0], d.tree)
        if n_track_layers is None:
            print("  note: calorimeter layer count undetermined; track layers only checked up to the highest one present")
            n_track_layers = 1 + max((int(k.rsplit("_", 1)[1]) for k in layers), default=-1)
        lost = [k for k in (f"track_{axis}_layer_{i}" for i in range(n_track_layers) for axis in "xyz") if k not in keys]
        c.check(not lost, f"track_{{x,y,z}}_layer_<i> present for the {n_track_layers} calorimeter layers (missing: {', '.join(lost)})")
    if "supercluster" in length and "supercluster_topos" in keys:
        with c.block():
            topos_ok = np.array_equal(ak.to_numpy(ak.num(a["supercluster_topos"], axis=1)), ak.to_numpy(length["supercluster"]))
            c.check(topos_ok, "supercluster_topos has one row per supercluster")
            if topos_ok and "supercluster_N" in keys:
                same = ak.num(a["supercluster_topos"], axis=2) == a["supercluster_N"]
                c.check(bool(ak.all(same)), "supercluster_N is the number of supercluster_topos entries" + first_failure(same))
    if "particle_to_node_idx" in keys and "particle_to_node_weight" in keys and "particle" in length:
        for column in ("particle_to_node_idx", "particle_to_node_weight"):
            with c.block():
                one_each = ak.num(a[column], axis=1) == length["particle"]
                c.check(bool(ak.all(one_each)), f"{column} has one row per particle" + first_event(one_each))
        with c.block():
            if same_rows(a["particle_to_node_idx"], a["particle_to_node_weight"]):   # else reported above
                aligned = ak.num(a["particle_to_node_idx"], axis=2) == ak.num(a["particle_to_node_weight"], axis=2)
                c.check(bool(ak.all(aligned)), "particle_to_node_weight entries align with particle_to_node_idx" + first_failure(aligned))
    for jet, constituents in JETS.items():
        branch = f"{jet}_jet_constituents_jetIndex"
        if branch in keys and constituents in length:
            with c.block():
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
            with c.block():
                c.check(same_rows(a[start], a[end]), f"{start} and {end} have equal lengths")

    # Columns read below (REQUIRED_COLUMNS, issues #160, #296, #311).
    present = set(length) | {table for _, table in other}
    missing = [f"{tables[0]}_{column}" for tables, columns in REQUIRED_COLUMNS.items()
               if tables[0] in length and all(t in present for t in tables[1:])
               for column in columns if f"{tables[0]}_{column}" not in keys]
    for group in OPTIONAL_GROUPS:
        if any(k in keys for k in group):
            missing += [k for k in group if k not in keys]
    c.missing.update(missing)
    c.check(not missing, f"required columns present (missing: {', '.join(missing)})")

    # ---- Links ------------------------------------------------------------------
    print("Links")
    if "particle" in length:
        if "track" in length:
            with c.block():
                c.check(valid_index(a["particle_track_idx"], rows("track")), "particle_track_idx -> track_*")
        with c.block():
            c.check(valid_index(a["particle_end_material_idx"], n_materials), "particle_end_material_idx -> Materials")
        with c.block():
            c.check(valid_index(a["particle_end_volume_idx"], n_volumes), "particle_end_volume_idx -> Volumes")
        with c.block():
            # Also without a node table: a link cannot point into it (#283).
            c.check(valid_index(a["particle_truth_node_idx"], rows("node")), "particle_truth_node_idx -> node_*")
        # Whether a graph is expected follows from the run, not from the nodes
        # present (#196, #283): with Save_truth_particle_graph and a HepMC/Pythia
        # generator every particle passed to Geant4 is a node (#57), also in
        # an event whose graph was lost; without it there are no nodes and no
        # links, whatever the generator. Particle-gun runs are exempt.
        for i, config in enumerate(configs):
            source = generator(run_info, i)
            events = event_run == i
            label = f" (RunInfo row {i})" if merged else ""
            if config is None:
                print("  note: truth graph not checked against the run (configuration undetermined)" + label)
            elif not config.get("Save_truth_particle_graph", False):
                no_graph = all(bool(ak.all(ak.num(d.a[k][events], axis=1) == 0)) for k in keys
                               if k.startswith("node_") and k not in wrong_nesting)
                with c.block():
                    c.check(no_graph and bool(ak.all(a["particle_truth_node_idx"][events] == -1)),
                            "no truth graph without Save_truth_particle_graph (node_* empty, particle_truth_node_idx -1)" + label)
            elif source is None:
                print("  note: graph completeness not checked (generator undetermined)" + label)
            elif source in ("hepmcAscii", "pythia8"):
                c.check("node" in length or not np.any(ak.to_numpy(rows("particle"))[events]),
                        f"table node_* present (Save_truth_particle_graph, {source})" + label)
                with c.block():
                    c.check(bool(ak.all(a["particle_truth_node_idx"][events] >= 0)),
                            f"every particle has a truth-graph node (Save_truth_particle_graph, {source})" + label)
    if "node" in length:
        if "particle" in length:
            with c.block():
                fs, tn = a["node_final_state_idx"], a["particle_truth_node_idx"]
                fs_ok = valid_index(fs, rows("particle"))
                c.check(fs_ok, "node_final_state_idx -> particle_*")
                if fs_ok and valid_index(tn, length["node"]):
                    # Only linked nodes: an event can have nodes but an empty particle_* table
                    # (e.g. only neutrinos), so -1 must not be used as an index.
                    linked = fs >= 0
                    back = tn[fs[linked]]
                    forward = fs[tn[tn >= 0]]
                    c.check(bool(ak.all(back == ak.local_index(fs)[linked])) and bool(ak.all(forward == ak.local_index(tn)[tn >= 0])),
                            "node_final_state_idx and particle_truth_node_idx are inverse (both directions)")
                    pdg_match = a["node_pdg_id"][linked] == a["particle_pdgid"][fs[linked]]
                    c.check(bool(ak.all(pdg_match)), "linked node and particle have the same PDG ID")
        with c.block():
            # node_idx is the row number (#188).
            c.check(bool(ak.all(a["node_idx"] == ak.local_index(a["node_idx"], axis=1))), "node_idx equals the node_* row")
        for side in ("node_edge_start", "node_edge_end"):
            with c.block():
                c.check(valid_index(a[side], length["node"], 0), f"{side} -> node_*")
        with c.block():
            edges = list(zip(ak.to_list(a["node_edge_start"]), ak.to_list(a["node_edge_end"])))
            duplicates = sum(len(s) - len(set(zip(s, e))) for s, e in edges)
            c.check(duplicates == 0, f"truth-graph edges unique ({duplicates} duplicates)")
            self_edges = sum(sum(1 for x, y in zip(s, e) if x == y) for s, e in edges)
            c.check(self_edges == 0, f"no truth-graph self-edges ({self_edges})")
        with c.block():
            if valid_index(a["node_edge_end"], length["node"], 0):
                # Beams are the roots of the graph (#197): HepMC status 4 or no parents. A
                # particle without production vertex has no parents. One with a vertex but
                # without parents is known only from node_is_root (missing before #301).
                root = (a["node_isfinal"] == 4) | np.isnan(a["node_prodx"])
                if "node_is_root" in keys:
                    flag = a["node_is_root"]
                    ok = (flag == 1) | ((flag == 0) & ~root)
                    c.check(bool(ak.all(ok)), "node_is_root is 0 or 1, and 1 for status 4 or no production vertex" + first_failure(ok))
                    root = root | (flag == 1)
                into_root = root[a["node_edge_end"]]
                c.check(not bool(ak.any(into_root)), "no truth-graph edge ends at a beam or another particle without parents"
                        + first_failure(~into_root))

    for vtx, out, legs in (("conv_vtx", "conv_el", True), ("nucl_vtx", "nucl_dau", False)):
        if vtx not in length:
            continue
        for column, target, n_target, lower in (
                ("in_particle_idx", "particle_*", rows("particle"), -1), ("in_ancestor_idx", "particle_*", rows("particle"), -1),
                ("material_idx", "Materials", n_materials, 0), ("volume_idx", "Volumes", n_volumes, 0)):
            with c.block():
                c.check(valid_index(a[f"{vtx}_{column}"], n_target, lower), f"{vtx}_{column} -> {target}")
        if out in length:
            with c.block():
                c.check(valid_index(a[f"{out}_vtx_idx"], length[vtx], 0), f"{out}_vtx_idx -> {vtx}_*")
        with c.block():
            primary = a[f"{vtx}_in_particle_idx"]
            is_primary = primary >= 0
            if valid_index(primary, rows("particle")):
                with c.block():
                    c.check(bool(ak.all(a["particle_pdgid"][primary[is_primary]] == a[f"{vtx}_in_pdgid"][is_primary])),
                            f"{vtx}_in_pdgid equals the PDG ID of the linked primary")
                with c.block():
                    c.check(bool(ak.all(a[f"{vtx}_in_ancestor_idx"][is_primary] == primary[is_primary])),
                            f"{vtx}_in_ancestor_idx of a primary is the primary itself")
        if legs and out in length:
            for leg, sign in (("ep", 1), ("em", -1)):
                with c.block():
                    idx = a[f"conv_vtx_{leg}_idx"]
                    ok = valid_index(idx, length["conv_el"], 0)
                    c.check(ok, f"conv_vtx_{leg}_idx -> conv_el_* (always set)")
                    if ok:
                        with c.block():
                            c.check(bool(ak.all(a["conv_el_vtx_idx"][idx] == ak.local_index(idx))), f"conv_el_vtx_idx[conv_vtx_{leg}_idx] points back")
                        with c.block():
                            c.check(bool(ak.all(np.sign(a["conv_el_q"][idx]) == sign)), f"conv_vtx_{leg}_idx has charge {sign:+d}")
            with c.block():
                c.check(bool(ak.all(abs(a["conv_el_pdgid"]) == 11)) and bool(ak.all(a["conv_el_pdgid"] * a["conv_el_q"] == -11)),
                        "conv_el_pdgid is ±11 and matches conv_el_q")

    if "cell" in length:
        with c.block():
            c.check(valid_index(a["cell_parent_idx"], rows("particle")), "cell_parent_idx -> particle_*")
        if "conv_el" in present:
            with c.block():
                c.check(valid_index(a["cell_conv_el_idx"], rows("conv_el")), "cell_conv_el_idx -> conv_el_*")
        with c.block():
            c.check(valid_index(a["cell_parent_list"], rows("particle"), 0), "cell_parent_list -> particle_*")
        # Bounded by the configured layers (sublayers in High_Tree), #189.
        n_layers = layer_count(configs[0], d.tree)
        if configs[0] is not None:
            c.check(n_layers is not None, "RunInfo.config_json has the calorimeter layers (needed to check cell_layer and the track layers)")
        if n_layers is None:
            print("  note: calorimeter layer count undetermined; cell_layer only checked against 64")
        with c.block():
            c.check(valid_index(a["cell_layer"], n_layers or 64, 0),
                    f"cell_layer in [0, {n_layers or 64})" + ("" if n_layers else " (layer count undetermined)"))
        if "topo" in length and d.tree != "High_Tree":
            # cell_topo_idx is the 1-based topo-cluster label (topo row + 1).
            with c.block():
                c.check(valid_index(a["cell_topo_idx"], rows("topo") + 1, 1), "topo_* has one row per cell_topo_idx label")
        if "pflow" in length:
            with c.block():
                c.check(valid_index(a["cell_pflow_object_idx"], length["pflow"]), "cell_pflow_object_idx -> pflow_*")
        for start, end, first in (("cell_to_cell_edge_start", "cell_to_cell_edge_end", lambda: rows("cell")),
                                  ("track_to_cell_edge_start", "track_to_cell_edge_end", graph_tracks)):
            if start in keys and end in keys:
                with c.block():
                    c.check(valid_index(a[start], first(), 0) and valid_index(a[end], rows("cell"), 0), f"{start}/{end} in range")
        for column, tree in (("low_cell_to_high_cell_edge", "Low_Tree"), ("high_cell_to_low_cell_edge", "High_Tree")):
            if column in keys:
                with c.block():
                    n = rows("cell") if tree == d.tree else other_rows(tree, "cell")
                    c.check(valid_index(a[column], n, 0), f"{column} -> cell_* of {tree}")
    if "track" in length:
        with c.block():
            n_legs = rows("conv_el")
            # Conversion-leg tracks (superclustering) have track_parent_idx = <particle rows> + conv_el row.
            if mode == "PFlow_debug_E_p_template":   # has no particle_* to point to
                c.check(bool(ak.all(a["track_parent_idx"] >= 0)), "track_parent_idx >= 0")
            else:
                parent_ok = valid_index(a["track_parent_idx"], rows("particle") + n_legs, 0)
                c.check(parent_ok, "track_parent_idx -> particle_* (+ conv_el_* legs)")
            # The tracking makes at most one track per particle or leg (#272).
            single = ak.Array([[p not in row[:i] for i, p in enumerate(row)] for row in ak.to_list(a["track_parent_idx"])])
            c.check(bool(ak.all(single)), "every particle or conversion leg has at most one track" + first_failure(single))
        if "particle" in length:
            with c.block():
                to_track, parent = a["particle_track_idx"], a["track_parent_idx"]
                if valid_index(to_track, rows("track")) and valid_index(parent, rows("particle") + rows("conv_el"), 0):
                    # The writer derives particle_track_idx from track ownership, so a
                    # particle may only point at its own track, and the track of a
                    # particle (not of a conversion leg) must be the one it points at
                    # (issue #185: bounds alone let any particle claim any track).
                    claimed = to_track >= 0
                    own = parent[to_track[claimed]] == ak.local_index(to_track)[claimed]
                    of_particle = parent < rows("particle")
                    mutual = to_track[parent[of_particle]] == ak.local_index(parent)[of_particle]
                    c.check(bool(ak.all(own)) and bool(ak.all(mutual)),
                            "particle_track_idx and track_parent_idx are inverse (both directions)")
            with c.block():
                parent, n = a["track_parent_idx"], rows("particle")
                if valid_index(parent, n + rows("conv_el"), 0):
                    # A track copies the PDG ID of its charged particle; that of a
                    # conversion leg has the photon's, 22 (#272).
                    to_particle = ak.where(parent < n, parent, -1)
                    with c.block():
                        charged = at_linked(a["particle_q"], to_particle, 1) != 0
                        c.check(bool(ak.all(charged)), "the particle of a track is charged" + first_failure(charged))
                    with c.block():
                        same = (to_particle < 0) | (at_linked(a["particle_pdgid"], to_particle, 0) == a["track_pdgid"])
                        c.check(bool(ak.all(same)), "track_pdgid is the PDG ID of the track's particle" + first_failure(same))
                    with c.block():
                        same = (parent < n) | (a["track_pdgid"] == 22)
                        c.check(bool(ak.all(same)), "track_pdgid is 22 for the track of a conversion leg" + first_failure(same))
        if "pflow" in length:
            with c.block():
                c.check(valid_index(a["track_pflow_object_idx"], length["pflow"]), "track_pflow_object_idx -> pflow_*")
    if "particle_to_node_idx" in keys and "particle_to_node_weight" in keys and "cell" in length:
        # Graph nodes are the cells followed by the tracks.
        with c.block():
            c.check(valid_index(a["particle_to_node_idx"], rows("cell") + graph_tracks(), 0),
                    "particle_to_node_idx -> graph nodes (cells, then tracks)")
        with c.block():
            weights = a["particle_to_node_weight"]
            c.check(bool(ak.all(weights >= 0)) and bool(ak.all(weights <= 1 + 1e-6)), "particle_to_node_weight in [0, 1]")
    for jet, constituents in JETS.items():
        branch = f"{jet}_jet_constituents_jetIndex"
        if branch in keys and f"{jet}_jet" in length:
            with c.block():
                c.check(valid_index(a[branch], length[f"{jet}_jet"]), f"{branch} -> {jet}_jet_*")
    if "supercluster" in length:
        if "topo" in length:
            with c.block():
                c.check(valid_index(a["supercluster_topos"], rows("topo"), 0), "supercluster_topos -> topo_* rows")
        if "track" in length:
            with c.block():
                # A supercluster is seeded by a track; only the partner is optional (#314).
                c.check(valid_index(a["supercluster_track"], rows("track"), 0), "supercluster_track -> track_* (always set)")
            with c.block():
                c.check(valid_index(a["supercluster_conv_track"], rows("track")), "supercluster_conv_track -> track_*")
            if "particle" in length and "conv_el" in length:
                with c.block():
                    seed, partner, parent = a["supercluster_track"], a["supercluster_conv_track"], a["track_parent_idx"]
                    leg_vertex, n = a["conv_el_vtx_idx"], rows("particle")
                    if (valid_index(seed, rows("track"), 0) and valid_index(partner, rows("track"))
                            and valid_index(parent, n + rows("conv_el"), 0)):
                        # Conversion vertex of every track, -1 for the track of a particle.
                        vertex = at_linked(leg_vertex, ak.where(parent < n, -1, parent - n), -1)
                        ok = (partner < 0) | ((at_linked(parent, partner, -1) != parent[seed]) & (vertex[seed] >= 0)
                                              & (at_linked(vertex, partner, -1) == vertex[seed]))
                        c.check(bool(ak.all(ok)), "supercluster_track and supercluster_conv_track are different legs of one conversion"
                                + first_failure(ok))

    # ---- Accepted tracks (#363) ------------------------------------------------
    if "track" in length:
        radii = layer_radii(configs[0], d.tree, r_max, materials)
        if configs[0] is not None:
            c.check(radii is not None, "calorimeter layer radii known from RunInfo.config_json and Materials (needed to check the tracks)")
        with c.block():
            if "magnetic_field_tesla" not in run_info:
                raise MissingColumn("RunInfo.magnetic_field_tesla")
            field = np.asarray(run_info["magnetic_field_tesla"], dtype=float)
            wrong = [f"{value:g} instead of {expected:g} in row {i}" for i, (value, config) in enumerate(zip(field, configs))
                     if (expected := configured_limit(config, "Magnetic_field", 0.0)) is not None
                     and not abs(value - expected) <= 1e-6 * abs(expected)]
            c.check(not wrong, f"RunInfo.magnetic_field_tesla is the configured field ({'; '.join(wrong)})")
            field = field[event_run]
            check_accepted_tracks(c, length, field, mode != "Standard", radii, r_max, z_max)

    # ---- Physics consistency ---------------------------------------------------
    if not all(t in length for t in ("particle", "conv_vtx", "conv_el", "nucl_vtx", "nucl_dau")):
        return c
    print("Physics consistency")
    # Material and volume of the same step point (#170): every logical volume
    # has one material (no parameterised volumes), so the recorded material is
    # the volume's. Truth vertices are recorded in the tracker only.
    volume_material = np.asarray(volumes["material_idx"])
    volume_in_tracker = np.asarray(volumes["in_tracker"]) if "in_tracker" in volumes else None

    def of_volume(column, volume):
        """Volumes column at every volume index; arbitrary where the index is -1."""
        return ak.unflatten(column[ak.to_numpy(ak.flatten(volume)).astype(np.int64)], ak.num(volume))

    for prefix in ("conv_vtx", "nucl_vtx", "particle_end"):
        with c.block():
            material, volume = a[f"{prefix}_material_idx"], a[f"{prefix}_volume_idx"]
            if valid_index(material, n_materials) and valid_index(volume, n_volumes):   # else reported by the link checks
                same = (material < 0) | (volume < 0) | (material == of_volume(volume_material, volume))
                c.check(bool(ak.all(same)), f"{prefix}_material_idx is the material of {prefix}_volume_idx (Volumes.material_idx)"
                        + first_failure(same))
        if volume_in_tracker is None:
            continue
        with c.block():
            # The volume is enough, also if the material is unknown (#293).
            volume = a[f"{prefix}_volume_idx"]
            if not valid_index(volume, n_volumes):
                continue
            in_tracker = of_volume(volume_in_tracker, volume)
            if prefix == "particle_end":
                consistent = (volume < 0) | (in_tracker == a["particle_end_in_tracker"])
                c.check(bool(ak.all(consistent)), "particle_end_in_tracker matches Volumes.in_tracker of the end volume"
                        + first_failure(consistent))
            else:
                inside = (volume < 0) | (in_tracker == 1)
                c.check(bool(ak.all(inside)), f"{prefix}_volume_idx is a tracker volume" + first_failure(inside))
    with c.block():
        # Recorded nuclear processes (#172): hadronic inelastic, capture, fission.
        subtype_ok = (a["nucl_vtx_process_subtype"] == 121) | (a["nucl_vtx_process_subtype"] == 131) | \
                     (a["nucl_vtx_process_subtype"] == 141)
        c.check(bool(ak.all(subtype_ok)), "nucl_vtx_process_subtype is 121, 131 or 141" + first_failure(subtype_ok))
    # Incoming Geant4 track IDs (#172): positive, and a primary's is its own.
    for vtx in ("conv_vtx", "nucl_vtx"):
        with c.block():
            track_id = a[f"{vtx}_in_g4_track_id"]
            positive = track_id > 0
            c.check(bool(ak.all(positive)), f"{vtx}_in_g4_track_id > 0" + first_failure(positive))
            primary = a[f"{vtx}_in_particle_idx"]
            if valid_index(primary, rows("particle")):
                own = (primary < 0) | (at_linked(a["particle_g4_track_id"], primary, 0) == track_id)
                c.check(bool(ak.all(own)), f"{vtx}_in_g4_track_id equals particle_g4_track_id of the linked primary"
                        + first_failure(own))
    gen = OPTIONAL_GROUPS[1]
    if any(k in keys for k in gen):
        # Generator particles removed by the fiducial cuts (#47).
        with c.block():
            n_final, e_final, n_dropped, e_dropped = (ak.to_numpy(a[k]) for k in gen)
            c.check(bool(np.all((n_dropped >= 0) & (n_dropped <= n_final))), "0 <= gen_n_dropped <= gen_n_final")
            c.check(bool(np.all((e_dropped >= 0) & (e_dropped <= e_final * (1 + 1e-6) + 1e-3))), "0 <= gen_e_dropped <= gen_e_final")
    if "gen_n_lost" in keys or "n_generator_particles_lost" in run_info:
        # Particles that passed the cuts, but had nothing to start (#61).
        c.check("gen_n_lost" in keys and "n_generator_particles_lost" in run_info and
                "generator_particles_lost_e_mev" in run_info, "gen_n_lost and its RunInfo totals are both present")
        with c.block():
            n_final, n_dropped, n_lost = (ak.to_numpy(a[f"gen_n_{k}"]).astype(np.int64) for k in ("final", "dropped", "lost"))
            e_final, e_lost = (ak.to_numpy(a[f"gen_e_{k}"]).astype(float) for k in ("final", "lost"))
            c.check(bool(np.all((n_lost >= 0) & (n_dropped + n_lost <= n_final))),
                    "gen_n_lost >= 0 and gen_n_dropped + gen_n_lost <= gen_n_final")
            c.check(bool(np.all((e_lost >= 0) & (e_lost <= e_final * (1 + 1e-6) + 1e-3) & ((e_lost == 0) | (n_lost > 0)))),
                    "0 <= gen_e_lost <= gen_e_final, and 0 without lost particles")
            if "n_generator_particles_lost" in run_info and "generator_particles_lost_e_mev" in run_info:
                totals = [(int(n_lost[event_run == i].sum()), float(e_lost[event_run == i].sum())) for i in range(n_runs)]
                c.check(all(int(n) == total for n, (total, _) in zip(run_info["n_generator_particles_lost"], totals)),
                        "RunInfo.n_generator_particles_lost is the sum of gen_n_lost")
                c.check(all(abs(float(e) - total) <= 1e-6 * total + 1e-3
                            for e, (_, total) in zip(run_info["generator_particles_lost_e_mev"], totals)),
                        "RunInfo.generator_particles_lost_e_mev is the sum of gen_e_lost")
    for column in ("particle_pt", "particle_phi", "particle_e"):
        with c.block():
            c.check(bool(ak.all(np.isfinite(a[column]))), f"{column} finite")
    with c.block():
        c.check(bool(ak.all(a["particle_pt"] >= 0)), "particle_pt >= 0")
    with c.block():
        c.check(bool(ak.all(abs(a["particle_phi"]) <= np.pi + 1e-6)), "particle_phi in [-pi, pi]")
    # Pseudorapidity is undefined only along the beam axis (pT = 0).
    with c.block():
        c.check(bool(ak.all(np.isfinite(a["particle_eta"]) | (a["particle_pt"] == 0))), "particle_eta finite (except along the beam axis)")
    if "node" in length:
        with c.block():
            c.check(bool(ak.all(np.isfinite(a["node_pt"]) & (a["node_pt"] >= 0))), "node_pt finite and >= 0")
        with c.block():
            c.check(bool(ak.all(np.isfinite(a["node_phi"]) & (abs(a["node_phi"]) <= np.pi + 1e-6))), "node_phi finite and in [-pi, pi]")
        with c.block():
            c.check(bool(ak.all(np.isfinite(a["node_eta"]) | ((a["node_pt"] == 0) & np.isnan(a["node_eta"])))),
                    "node_eta finite (NaN along the beam axis)")
        with c.block():
            c.check(bool(ak.all(np.isfinite(a["node_m"]))), "node_m finite")
    for column in ("conv_el_px", "conv_el_py", "conv_el_pz", "conv_el_e",
                   "nucl_dau_px", "nucl_dau_py", "nucl_dau_pz", "nucl_dau_e"):
        with c.block():
            c.check(bool(ak.all(np.isfinite(a[column]))), f"{column} finite")
    for vtx in ("conv_vtx", "nucl_vtx"):
        with c.block():
            r = np.hypot(a[f"{vtx}_x"], a[f"{vtx}_y"])
            c.check(bool(ak.all((r <= r_max + 1e-3) & (abs(a[f"{vtx}_z"]) <= z_max + 1e-3))), f"{vtx} inside the tracker region")
        with c.block():
            c.check(bool(ak.all(a[f"{vtx}_in_x0"] >= 0)) and bool(ak.all(a[f"{vtx}_in_lambda"] >= 0)), f"{vtx}_in_x0/lambda >= 0")
    with c.block():
        c.check(bool(ak.all(a["conv_vtx_in_pdgid"] == 22)), "conv_vtx_in_pdgid == 22")
    with c.block():
        secondary = a["conv_vtx_in_particle_idx"] < 0
        e_min = run_info["truth_record_conversion_secondary_photon_e_min_mev"][event_run].astype(float)
        c.check(bool(ak.all(a["conv_vtx_in_e"][secondary] >= e_min * (1 - 1e-6))), "secondary conversions above the recording threshold")

    with c.block():
        if valid_index(a["conv_el_vtx_idx"], length["conv_vtx"], 0):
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
    with c.block():
        p = a["conv_vtx_in_particle_idx"]
        prim = p >= 0
        if valid_index(p, rows("particle")):
            for axis in "xyz":
                with c.block():
                    diff = ak.flatten(abs(a[f"particle_end_{axis}"][p[prim]] - a[f"conv_vtx_{axis}"][prim]))
                    c.check(bool(ak.all(diff < 1e-3)), f"particle_end_{axis} equals conv_vtx_{axis} for primary photons")
            with c.block():
                diff = ak.flatten(abs(a["particle_end_e"][p[prim]] - a["conv_vtx_in_e"][prim]))
                c.check(bool(ak.all(diff < 1e-3)), "particle_end_e equals conv_vtx_in_e for primary photons")
    with c.block():
        prim = a["conv_vtx_in_particle_idx"] >= 0
        converted = (a["particle_pdgid"] == 22) & (a["particle_end_process_type"] == 2) & (a["particle_end_process_subtype"] == 14) & (a["particle_end_in_tracker"] == 1)
        c.check(bool(np.array_equal(ak.to_numpy(ak.sum(converted, axis=1)), ak.to_numpy(ak.sum(prim, axis=1)))),
                "every primary photon converting in the tracker has one conv_vtx row (per event)")
    with c.block():
        photon = a["particle_pdgid"] == 22
        c.check(bool(ak.all(a["particle_end_e"][photon] <= a["particle_e"][photon] * (1 + 1e-6))), "photon energy at its end <= production energy")
    # particle_n_scatters_tracker counts scatters up to the photon's first exit
    # from the tracker region (#94). Compare energies only over that stretch
    # (#176): an unscattered photon reaches the calorimeter with its production
    # energy; its final energy is compared only if it never reached the
    # calorimeter (it may come back and lose energy after that). Files without
    # particle_calo_* (before #118) cannot tell, so all photons ending in the
    # tracker are compared there. Particles started outside the region (#61) may
    # have lost energy in the calorimeter before; on its boundary (1e-2 mm) the
    # start can be on either side.
    with c.block():
        prod_r, prod_z = np.hypot(a["particle_prod_x"], a["particle_prod_y"]), abs(a["particle_prod_z"])
        from_inside = (prod_r < r_max - 1e-2) & (prod_z < z_max - 1e-2)
        from_outside = (prod_r > r_max + 1e-2) | (prod_z > z_max + 1e-2)
        if any(k in keys for k in OPTIONAL_GROUPS[0]):
            with c.block():
                c.check(bool(ak.all(a["particle_calo_reached"][from_outside] == 0)),
                        "particle_calo_reached is 0 for particles started outside the tracker region")
        e0 = a["particle_e"]
        unscattered = (a["particle_pdgid"] == 22) & (a["particle_n_scatters_tracker"] == 0) & from_inside
        stayed = unscattered & (a["particle_end_in_tracker"] == 1)
        if any(k in keys for k in OPTIONAL_GROUPS[0]):
            entered = unscattered & (a["particle_calo_reached"] == 1)
            with c.block():
                c.check(bool(ak.all(abs(a["particle_calo_e"][entered] - e0[entered]) <= 1e-3 * e0[entered])),
                        "photons reaching the calorimeter without scatters arrive with their production energy")
            stayed = stayed & (a["particle_calo_reached"] == 0)
        c.check(bool(ak.all(abs(a["particle_end_e"][stayed] - e0[stayed]) <= 1e-3 * e0[stayed])),
                "photons ending in the tracker without scatters (and without reaching the calorimeter) keep their energy")
    for column in ("particle_x0_tracker", "particle_lambda_tracker", "particle_n_scatters_tracker"):
        with c.block():
            c.check(bool(ak.all(a[column] >= 0)), f"{column} >= 0")

    # particle_calo_* (primaries, #118) has the same definition; older files lack it.
    for out in ("particle", "conv_el", "nucl_dau"):
        if not any(k.startswith(f"{out}_calo_") for k in keys):
            continue
        with c.block():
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
            calo_e = a[f"{out}_calo_e"][reached]
            c.check(bool(ak.all(np.isfinite(calo_e) & (calo_e > 0))), f"{out}_calo_e is finite and positive when reached")
            c.check(bool(ak.all(a[f"{out}_calo_e"][reached] <= a[f"{out}_e"][reached] * (1 + 1e-6))), f"{out}_calo_e <= production energy")
            if "calorimeter_max_abs_eta" in run_info:
                # Leaving through the |eta| > max opening into the hall is not reaching the calorimeter.
                eta_max = float(run_info["calorimeter_max_abs_eta"][0])
                eta = np.arcsinh(a[f"{out}_calo_z"][reached] / r)
                c.check(bool(ak.all(abs(eta) <= eta_max + 1e-3)), f"{out}_calo_* lies within the calorimeter acceptance |eta| <= {eta_max:g}")
    # Momentum of the primaries at the calorimeter face (#345); older files lack it.
    if any(k in keys for k in OPTIONAL_GROUPS[2]):
        with c.block():
            reached = a["particle_calo_reached"] == 1
            px, py, pz = (a[k] for k in OPTIONAL_GROUPS[2])
            c.check(all(bool(ak.all(np.isnan(p[~reached]))) for p in (px, py, pz)), "particle_calo_px/py/pz are NaN when not reached")
            flat = lambda k: ak.to_numpy(ak.flatten(a[f"particle_{k}"][reached])).astype(np.float64)
            px, py, pz, x, y, z, e = (flat(f"calo_{k}") for k in ("px", "py", "pz", "x", "y", "z", "e"))
            c.check(bool(np.all(np.isfinite(px) & np.isfinite(py) & np.isfinite(pz))), "particle_calo_px/py/pz are finite when reached")
            p = np.sqrt(px**2 + py**2 + pz**2)
            c.check(bool(np.all(p > 0)), "particle_calo_px/py/pz is not zero when reached")
            # Float rounding at the energy of the entry point, not at the (possibly much larger) production energy.
            tol = 1e-6 * e
            c.check(bool(np.all(p <= e + tol)), "|particle_calo_p| <= particle_calo_e")
            # Photons, electrons and muons: at most the mass of the species. A
            # generator can make leptons massless, and COCOA keeps its mass.
            pdg = np.abs(flat("pdgid"))
            for code, mass, name in ((22, 0.0, "photons"), (11, 0.51099895, "electrons"), (13, 105.6583755, "muons")):
                k = pdg == code
                c.check(bool(np.all(e[k] <= np.hypot(p[k], mass * (1 + 1e-4)) + tol[k])),
                        f"particle_calo_e and particle_calo_px/py/pz allow at most the mass of {name}")
            # All species: the mass squared at production, as well as the stored
            # floats determine it. Along the beam axis (pt = 0, eta = +-inf) they do not.
            e0, pt0, eta0 = (flat(k) for k in ("e", "pt", "eta"))
            k = (pt0 > 0) & np.isfinite(eta0)
            difference = (e[k]**2 - p[k]**2) - (e0[k]**2 - (pt0[k] * np.cosh(eta0[k]))**2)
            c.check(bool(np.all(np.abs(difference) <= 1e-6 * (1 + np.abs(eta0[k])) * e0[k]**2)),
                    "particle_calo_e and particle_calo_px/py/pz give the mass of the particle at production")
            # It leaves the tracker region: outwards through the barrel or an endcap.
            tol = 1e-2   # mm
            r = np.hypot(x, y)
            barrel = (abs(r - r_max) < tol) & (x * px + y * py >= -1e-3 * r * p)
            endcap = (abs(abs(z) - z_max) < tol) & (z * pz >= -1e-3 * abs(z) * p)
            c.check(bool(np.all(barrel | endcap)), "particle_calo_px/py/pz points out of the tracker region")
    with c.block():
        if valid_index(a["nucl_dau_vtx_idx"], length["nucl_vtx"], 0):
            n_stored = ak.Array([np.bincount(ak.to_numpy(v), minlength=n) for v, n in zip(a["nucl_dau_vtx_idx"], length["nucl_vtx"])])
            c.check(bool(ak.all(n_stored <= a["nucl_vtx_n_dau_total"])), "stored daughters <= nucl_vtx_n_dau_total")
    with c.block():
        c.check(bool(ak.all(a["nucl_vtx_n_dau_total"] >= 1)), "every nuclear vertex has at least one daughter")
    with c.block():
        c.check(bool(ak.all(a["nucl_vtx_n_dau_charged"] <= a["nucl_vtx_n_dau_total"])), "nucl_vtx_n_dau_charged <= nucl_vtx_n_dau_total")

    with c.block():
        if (valid_index(a["conv_el_vtx_idx"], length["conv_vtx"], 0) and valid_index(a["conv_vtx_ep_idx"], length["conv_el"], 0)
                and valid_index(a["conv_vtx_em_idx"], length["conv_el"], 0)):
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
    def total(table):
        return int(ak.sum(length[table]))

    print("Content")
    with c.block():
        print(f"  particles {total('particle')}, of which photons {int(ak.sum(a['particle_pdgid'] == 22))}")
    with c.block():
        secondary = a["conv_vtx_in_particle_idx"] < 0
        print(f"  conversions {total('conv_vtx')} (primary photons {int(ak.sum(~secondary))}), legs {total('conv_el')}")
        creators = Counter(zip(ak.to_list(ak.flatten(a["conv_vtx_in_creator_type"][secondary])),
                               ak.to_list(ak.flatten(a["conv_vtx_in_creator_subtype"][secondary]))))
        print(f"  secondary-photon conversions by creator (type, subtype): {dict(creators.most_common(6))}")
    with c.block():
        nprim = int(ak.sum(a["nucl_vtx_in_particle_idx"] >= 0))
        print(f"  nuclear interactions {total('nucl_vtx')} (primary hadrons {nprim}), daughters {total('nucl_dau')}")
    with c.block():
        print(f"  legs reaching the calorimeter {int(ak.sum(a['conv_el_calo_reached']))} / {total('conv_el')}")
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

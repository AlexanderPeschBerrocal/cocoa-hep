"""Regressions for util/validate_output.py and util/compare_outputs.py.

Run in the COCOA runtime: python COCOA/tests/test_output_tools.py EXECUTABLE
Requires uproot, awkward and numpy. Retains artifacts in a temporary directory.

Simulates one small sample with tracks, topo-clusters, particle flow,
superclusters, jets, conversions, nuclear interactions and truth-graph edges.
Then:
- the validator passes on it (known defects allowed, conversion-leg tracks
  included) and reports a new failure for each deliberate corruption, applied
  in memory, including particles that claim another particle's track (#185)
  and the validator batch #176-#178, #186-#189, #196 (each with a valid
  control that must not fail), and valid but inconsistent material/volume
  links, process codes and incoming track IDs (#170, #172); the #15
  exemption applies only to high-granularity files; a geometry fingerprint
  that is not 32 hex digits is a failure;
- a file without any one of the columns the checks read gets a failure that
  names it, without an exception, and an independent corruption is still
  found (#160, #296); missing track_{x,y,z}_layer_<i> are named (#296);
- the sample's configuration has the comments, trailing commas and number
  forms JsonCpp accepts, and is checked like plain JSON (#282);
- a missing truth graph, and a graph although recording was disabled (also
  with an undetermined generator), are failures; particle-gun runs and events
  without particles may lack it (#283);
- a second, high-granularity sample: Low_Tree and High_Tree pass, with all
  link checks done; missing High_Tree columns and invalid references into
  Low_Tree are failures (#311);
- two tracks of one conversion leg and a track whose PDG ID or charge
  contradicts its particle are failures (#272); particle_end_in_tracker is
  checked with unknown material, and messages give the row of the table (#293);
- an incomplete geometry fingerprint is a named failure of the validator and
  of the comparator, in both directions; legacy files still match (#295);
- the comparator finds the file identical to itself and reports a difference
  for a missing branch, a changed run-level tree (values, columns, types), a
  duplicated, invalid or unpaired truth-graph edge and a changed branch type,
  but not for a new branch or different provenance;
- #159: the comparator reports an endpoint changed while only the other one
  is --ignore'd (either side), an endpoint stored as float32, a changed edge
  attribute, a second RunInfo row that differs and unequal RunInfo row
  counts; it accepts reordered edges (with an attribute) and both endpoints
  ignored;
- against a synthetic schema-1 reference, the comparator reports a named
  failure, without raising, for each out-of-range or negative link of the
  schema-1 mapping, and accepts a valid secondary-photon leg (#184);
- every other running mode passes with the columns it writes, and a missing one
  is named; accepted tracks with an impossible perigee or projection are
  failures, unusable ones with placeholders are not, and tracks affected by
  #10 and #362 are known defects that do not hide the others (#363);
- transport limits that are negative, not finite, off although they killed
  tracks, or different from the configured value or the default are failures;
  limits stored as float are compared in float precision (#289);
- every column with too few or too many rows, and every link stored as floats,
  is a named failure of the validator, and unrelated checks go on (#275);
- the comparator does the same for edge attributes and the columns of the
  schema-1 mapping (#275), treats NaN edge attributes as equal, reads the
  configuration as COCOA does with true different from 1, names a
  configuration that is not an object, skips the checks of ignored links, and
  reports a schema-1 primary photon that is not a photon (#312).
"""

from concurrent.futures import ThreadPoolExecutor
import contextlib
import copy
import dataclasses
import importlib.util
import io
import json
import math
import multiprocessing
from pathlib import Path
import random
import re
import resource
import subprocess
import sys
import tempfile

import awkward as ak
import numpy as np
import uproot


def module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    loaded = importlib.util.module_from_spec(spec)
    sys.modules[name] = loaded   # dataclasses look up their module while it executes
    spec.loader.exec_module(loaded)
    return loaded


def four_vector(mass, energy, eta, phi):
    p = math.sqrt(energy * energy - mass * mass)
    theta = 2.0 * math.atan(math.exp(-eta))
    return np.array([energy, p * math.sin(theta) * math.cos(phi), p * math.sin(theta) * math.sin(phi), p * math.cos(theta)])


def boost(rest, parent):
    """Boost a rest-frame four-vector (E, px, py, pz) into the frame where the parent has four-momentum `parent`."""
    m = math.sqrt(parent[0] ** 2 - np.dot(parent[1:], parent[1:]))
    beta = parent[1:] / parent[0]
    gamma = parent[0] / m
    bp = np.dot(beta, rest[1:])
    b2 = np.dot(beta, beta)
    energy = gamma * (rest[0] + bp)
    momentum = rest[1:] + ((gamma - 1.0) * bp / b2 + gamma * rest[0]) * beta
    return np.array([energy, *momentum])


# Events of the common sample. The checks need every kind of row at least once
# (nuclear interactions, conversion-leg tracks, ...). With 6 events that depended
# on the random sequence, which any change of the nominal geometry shifts.
N_EVENTS = 16
MODES = ("Detector_Response", "TopoClustering_debug", "PFlow_debug", "PFlow_debug_E_p_template")


def write_hepmc(path, n_events, seed):
    """Per event: a pi0 decaying 0.1 mm from the origin (graph edges), a pi+, an e- and a photon."""
    rng = random.Random(seed)
    masses = {111: 134.9768, 211: 139.57039, 11: 0.51099895, 22: 0.0}

    def line(barcode, pdg, p4, status, end_vertex=0):
        mass = masses[pdg]
        p = math.sqrt(np.dot(p4[1:], p4[1:]))
        energy = math.sqrt(p * p + mass * mass)
        return (f"P {barcode} {pdg} {p4[1]:.15e} {p4[2]:.15e} {p4[3]:.15e} {energy:.15e} {mass} {status} 0 0 {end_vertex} 0\n")

    with open(path, "w") as f:
        f.write("HepMC::Version 2.06.11\nHepMC::IO_GenEvent-START_EVENT_LISTING\n")
        for event in range(n_events):
            direction = lambda: (rng.uniform(-2.0, 2.0), rng.uniform(0.0, 2.0 * math.pi))
            pi0 = four_vector(masses[111], 10000.0, *direction())
            cos_theta, phi = rng.uniform(-1, 1), rng.uniform(0, 2 * math.pi)
            sin_theta = math.sqrt(1 - cos_theta ** 2)
            half = masses[111] / 2
            rest = np.array([half, half * sin_theta * math.cos(phi), half * sin_theta * math.sin(phi), half * cos_theta])
            photon1 = boost(rest, pi0)
            photon2 = boost(np.array([half, *(-rest[1:])]), pi0)
            decay = 0.1 * pi0[1:] / math.sqrt(np.dot(pi0[1:], pi0[1:]))
            f.write(f"E {event} -1 -1.0 -1.0 -1.0 0 0 2 0 0 0 1 1.0\nU MEV MM\n")
            f.write("V -1 0 0 0 0 0 0 4 0\n")
            f.write(line(1, 111, pi0, 2, -2))
            f.write(line(2, 211, four_vector(masses[211], 10000.0, *direction()), 1))
            f.write(line(3, 11, four_vector(masses[11], 5000.0, *direction()), 1))
            f.write(line(4, 22, four_vector(0.0, 20000.0, *direction()), 1))
            f.write(f"V -2 0 {decay[0]:.10e} {decay[1]:.10e} {decay[2]:.10e} 0 0 2 0\n")
            f.write(line(5, 22, photon1, 1))
            f.write(line(6, 22, photon2, 1))
        f.write("HepMC::IO_GenEvent-END_EVENT_LISTING\n")


def set_value(arrays, branch, value, event=0, index=0):
    values = ak.to_list(arrays[branch])
    values[event][index] = value
    return ak.with_field(arrays, ak.Array(values), branch)


def commented(config):
    """The configuration with everything COCOA's JSON reader accepts beyond the JSON standard (#282)."""
    text = json.dumps(config, indent=1)
    assert text.startswith("{\n") and text.endswith("\n}") and "32,\n" in text
    text = "{ /* block comment, \" and\n two lines */\n// whole line\n" + text[2:-2] + ", // trailing comma, it's allowed\n}"
    return text.replace("32,\n", "32., /* , ] */ // number\n", 1)


def check_json(validate):
    for text, expected in {'{"a": "http://x /* no */ ,]", /* "b": 1, */ "c": [1, 2, ], }': {"a": "http://x /* no */ ,]", "c": [1, 2]},
                           r'{"a": "\"//", "b": [08, +8, 8., -1.5e3]} // end': {"a": '"//', "b": [8, 8, 8, -1500]}}.items():
        assert validate.parse_config(text) == expected, validate.parse_config(text)
    for text in ('{"a": 1', '{"a": 1 /* open }', "[1]", ""):
        assert validate.run_configuration({"config_json": [text]}) is None, text
    print("PASS validator reads JSON as COCOA does (#282)", flush=True)


def call_failures_without(column):
    return failures_without(column)


def check_columns(validate, data, new_failures):
    """Remove each column the checks read (#160, #296)."""
    a = data.a
    with contextlib.redirect_stdout(io.StringIO()):
        read = validate.run_checks(data).columns.read | {"cell_e", "track_d0"}   # read by the loader for the other tree
    read.remove("node_is_root")   # missing in files from before #301; test_truth_graph.py
    layers = {f"track_{axis}_layer_{i}" for axis in "xyz" for i in range(6)}
    # At least the columns whose absence went unnoticed or raised.
    assert layers | {"nucl_vtx_in_g4_track_id", "conv_vtx_material_idx", "conv_vtx_volume_idx", "particle_g4_track_id",
                     "cell_parent_list", "cell_parent_energy", "node_idx", "node_isfinal"} <= read, sorted(read)
    # An independent corruption that must still be found: the seed is checked
    # before the columns, so use late checks, one of which never reads the column.
    late = {"true_jet_constituents_jetIndex": "true_jet_constituents_jetIndex -> true_jet_*", "particle_lambda_tracker": "particle_lambda_tracker >= 0"}
    corrupted = a
    for column, value in zip(late, (99999, -5.0)):
        event = next(i for i, n in enumerate(ak.to_list(ak.num(a[column], axis=1))) if n)
        corrupted = set_value(corrupted, column, value, event)
    global failures_without   # inherited by the forked workers with the sample in memory
    def failures_without(column):
        try:
            return new_failures(ak.without_field(corrupted, column))
        except Exception as error:
            return {f"raised {type(error).__name__}: {error}"}
    with multiprocessing.get_context("fork").Pool(8) as pool:
        results = pool.map(call_failures_without, sorted(read), chunksize=4)
    for column, failures in zip(sorted(read), results):
        named = [f for f in failures if "present" in f and column in re.split(r"[ ,():]+", f)]
        assert named, (column, failures)
        expected = {message for name, message in late.items() if name != column}
        assert expected <= failures, (column, expected - failures)
    print(f"PASS validator names each of its {len(read)} columns when it is missing, and still runs the other checks (#160, #296)", flush=True)

    # Without particle_g4_track_id a wrong incoming ID passed silently.
    wrong = ak.with_field(a, a["nucl_vtx_in_g4_track_id"] + 1, "nucl_vtx_in_g4_track_id")
    assert any("equals particle_g4_track_id" in f for f in new_failures(wrong))
    assert any("particle_g4_track_id" in f for f in new_failures(ak.without_field(wrong, "particle_g4_track_id")))
    # Track coordinates: all missing, or one with fewer rows.
    failures = new_failures(a[[k for k in a.fields if k not in layers]])
    assert any(all(k in f for k in layers) for f in failures), failures
    assert "track_{x,y,z}_layer_* have one row per track" in new_failures(ak.with_field(a, a["track_x_layer_0"][:, :0], "track_x_layer_0"))
    # Files from before #345, #118 and #47 have none of these columns. The last
    # do not have the RunInfo fields of #61 and #112 either: alone, they are a failure.
    old_info = {k: v for k, v in data.run_info.items() if k != "gen_weight_names" and "generator_particles_lost" not in k}
    old = a[[k for k in a.fields if not k.startswith("gen_")]]
    with contextlib.redirect_stdout(io.StringIO()):
        accepted = validate.run_checks(dataclasses.replace(data, a=old, keys=list(old.fields), run_info=old_info)).failures
        reference = validate.run_checks(data).failures
    assert set(accepted) <= set(reference) and new_failures(old), accepted
    for prefix in ("particle_calo_p", "particle_calo_"):
        assert not new_failures(a[[k for k in a.fields if not k.startswith(prefix)]]), prefix
    # COCOA's default mode is Standard: the same tables are required without the key.
    config = validate.run_configuration(data.run_info)
    del config["Type_of_running"]
    for change in ({}, {"config_json": [json.dumps(config)]}):
        assert not new_failures(a, **change), change
        for table in ("cell", "track", "topo"):
            assert f"table {table}_* present" in new_failures(a[[k for k in a.fields if not k.startswith(table + "_")]], **change), (table, change)
    print("PASS validator reports missing track coordinates and tables, and accepts files from before #118 and #47 (#296)", flush=True)


def check_limits(validate, data, new_failures):
    """Transport limits in RunInfo (#289): values, kill counts and the configuration."""
    def failures(field, value, killed=None, configured=..., dtype=np.float64, count=None, config_text=None):
        """New failures with RunInfo.field = value and `killed` tracks; configured: the value in config_json
        (... = as in the sample, None = key omitted)."""
        key, count = next((limit[1], count or limit[3][0]) for limit in validate.TRANSPORT_LIMITS if limit[0] == field)
        with np.errstate(over="ignore", under="ignore"):
            changed = {field: np.array([value]).astype(dtype)}
        if killed is not None:
            changed[count] = np.array([killed])
        if configured is not ...:
            config = validate.run_configuration(data.run_info)
            config["Geometry_definition"].pop(key, None)
            if configured is not None:
                config["Geometry_definition"][key] = configured
            changed["config_json"] = np.array([json.dumps(config)], dtype=object)
        if config_text is not None:
            changed["config_json"] = np.array([config_text], dtype=object)
        return {f for f in new_failures(data.a, **changed) if f"RunInfo.{field} valid" in f}

    f32 = np.float32
    for field, key, default, counts in validate.TRANSPORT_LIMITS[:3]:
        bad = {
            "negative": dict(value=-1.0, configured=-1.0), "NaN": dict(value=np.nan, configured=None),
            "inf": dict(value=np.inf, configured=1e6), "-inf": dict(value=-np.inf, configured=1e6),
            "off with kills": dict(value=0.0, killed=3, configured=0),
            "off with kills, configured tiny": dict(value=0.0, killed=3, configured=1e-50),
            "off, configured tiny": dict(value=0.0, killed=0, configured=1e-50),
            "not the configured value": dict(value=1000.0, killed=0, configured=1000.0000001),
            "not the default": dict(value=default + 1, killed=0, configured=None),
            "negative count": dict(value=1000.0, killed=-1, configured=1000),
            "fractional count": dict(value=1000.0, killed=1.5, configured=1000),
            "off with kills, no configuration": dict(value=0.0, killed=1, config_text="{"),
            "float: negative": dict(value=-1.0, configured=-1.0, dtype=f32), "float: NaN": dict(value=np.nan, configured=None, dtype=f32),
            "float: inf": dict(value=np.inf, configured=1e6, dtype=f32),
            "float: off with kills, configured off": dict(value=0.0, killed=3, configured=0, dtype=f32),
            "float: not the configured value": dict(value=1000.0, killed=0, configured=1001, dtype=f32),
        }
        good = {
            "off without kills": dict(value=0.0, killed=0, configured=0), "-0.0": dict(value=-0.0, killed=0, configured=0),
            "tiny with kills": dict(value=1e-50, killed=3, configured=1e-50),
            "smallest double": dict(value=5e-324, killed=3, configured=5e-324),
            "default": dict(value=default, killed=0, configured=None),
            "no configuration": dict(value=7.0, killed=3, config_text="{"),
            "float: tiny with kills": dict(value=1e-50, killed=3, configured=1e-50, dtype=f32),
            "float: huge": dict(value=1e300, killed=0, configured=1e300, dtype=f32),
            "float: rounded": dict(value=1000.0000001, killed=3, configured=1000.0000001, dtype=f32),
            "float: off with kills, no configuration": dict(value=0.0, killed=3, config_text="{", dtype=f32),
        }
        for name, case in bad.items():
            assert failures(field, **case), f"validator accepts {field}: {name}"
        for name, case in good.items():
            found = failures(field, **case)
            assert not found, f"validator rejects a valid {field} ({name}): {found}"
    field, _, _, counts = validate.TRANSPORT_LIMITS[3]
    for value, killed, configured, valid in ((0, 0, None, True), (0, 0, False, True), (1, 3, True, True), (1, 0, True, True),
                                             (0, 3, False, False), (1, 0, False, False), (0, 0, True, False), (1, 0, None, False)):
        for count in counts:
            found = failures(field, value, killed, configured, np.int32, count)
            assert bool(found) != valid, (field, value, killed, configured, count, found)
    # Old files have neither the limits nor the counts; one without the other is a failure.
    names = [(limit[0], limit[3]) for limit in validate.TRANSPORT_LIMITS]
    def without(*dropped):
        old = dataclasses.replace(data, run_info={k: v for k, v in data.run_info.items() if k not in dropped})
        with contextlib.redirect_stdout(io.StringIO()):
            return [f for f in validate.run_checks(old).failures if any(f"RunInfo.{name} valid" in f for name, _ in names)]
    assert not without(*(field for name, counts in names for field in (name, *counts))), "validator rejects a file without limits"
    for name, _ in names:
        assert len(without(name)) == 1, f"validator misses the missing {name}"
    print("PASS validator: transport limits checked against kill counts and configuration, in double and float (#289)", flush=True)


def check_graph(validate, data, new_failures):
    """Whether a truth graph is needed follows from the run (#283)."""
    a = data.a
    config = validate.run_configuration(data.run_info)
    off = dict(config_json=[json.dumps({**config, "Save_truth_particle_graph": False})])
    gun = dict(macro_applied=["/generator/select particleGun\n/run/beamOn 6\n"], hepmc_events_md5=[""])
    nested = dict(macro_applied=["/control/execute nested.mac\n/run/beamOn 6\n"])
    nodes = [k for k in a.fields if k.startswith("node_")]
    unlinked = ak.with_field(a, 0 * a["particle_truth_node_idx"] - 1, "particle_truth_node_idx")
    no_table = unlinked[[k for k in a.fields if k not in nodes]]
    empty = unlinked
    for k in nodes:
        empty = ak.with_field(empty, a[k][:, :0], k)
    no_particles = a[[k for k in a.fields if k not in nodes]]
    for k in [k for k in a.fields if a[k].ndim > 1 and k not in (*nodes, "gen_weights")]:
        no_particles = ak.with_field(no_particles, a[k][:, :0], k)
    present, disabled, link = "table node_* present", "no truth graph without", "particle_truth_node_idx -> node_*"
    # name -> (arrays, RunInfo changes, expected failure or None)
    cases = {
        "node table missing": (a[[k for k in a.fields if k not in nodes]], {}, present),
        "node table missing, links into it": (a[[k for k in a.fields if k not in nodes]], {}, link),
        "node table missing, no links": (no_table, {}, present),
        "node table empty": (empty, {}, "every particle has a truth-graph node"),
        "graph although disabled": (a, off, disabled),
        "graph although disabled, generator undetermined": (a, {**off, **nested}, disabled),
        "links although disabled, generator undetermined": (a[[k for k in a.fields if k not in nodes]], {**off, **nested}, disabled),
        "disabled, no graph": (empty, off, None),
        "disabled, no graph, generator undetermined": (empty, {**off, **nested}, None),
        "enabled, no graph, generator undetermined": (empty, nested, None),
        "particle gun without graph": (empty, gun, None),
        "particle gun without node table": (no_table, gun, None),
        "no simulated particles": (no_particles, {}, None),
    }
    for name, (arrays, run_info, expected) in cases.items():
        failures = new_failures(arrays, **run_info)
        assert any(expected in f for f in failures) if expected else not failures, (name, failures)
    # An edge into a beam, with and without the column that identifies beams.
    event = next(i for i, n in enumerate(ak.to_list(ak.num(a["node_idx"], axis=1))) if n > 2)
    beam = set_value(a, "node_isfinal", 4, event, ak.to_list(a["node_edge_end"])[event][0])
    assert any("ends at a beam" in f for f in new_failures(beam))
    assert any("node_isfinal" in f for f in new_failures(ak.without_field(beam, "node_isfinal")))
    print(f"PASS validator: {len(cases)} cases of missing, empty, disabled and undetermined truth graphs, and beams without node_isfinal (#283)", flush=True)

    # The same configuration with comments gives the same failures (#282).
    layer = ak.with_field(a, ak.where(a["cell_layer"] == 0, 6, a["cell_layer"]), "cell_layer")
    off_config = json.loads(off["config_json"][0])
    plain, with_comments = (new_failures(layer, config_json=[text]) for text in (json.dumps(off_config), commented(off_config)))
    assert plain == with_comments and any(disabled in f for f in plain) and any("cell_layer in [0, 6)" in f for f in plain), (plain, with_comments)
    # Missing, unreadable or without layers: named, and independent checks still run.
    bad = set_value(layer[[k for k in a.fields if not k.startswith("topo_")]], "particle_lambda_tracker", -5.0, event)
    without = {k: v for k, v in data.run_info.items() if k != "config_json"}
    no_layers = json.loads(json.dumps(config))
    del no_layers["Geometry_definition"]["Detector_granularity"]
    for message, run_info in (("config_json present", without), ("config_json is readable", {**without, "config_json": ['{"Type_of_running": ']}),
                              ("config_json has the calorimeter layers", {**without, "config_json": [json.dumps(no_layers)]})):
        for arrays, others in ((a, set()), (bad, {"particle_lambda_tracker >= 0", "table topo_* present"})):
            changed = dataclasses.replace(data, a=arrays, keys=list(arrays.fields), run_info=run_info)
            with contextlib.redirect_stdout(io.StringIO()):
                failures = set(validate.run_checks(changed).failures)
            assert any(message in f for f in failures) and others <= failures, (message, failures)
    changed = dataclasses.replace(data, volumes={k: v for k, v in data.volumes.items() if k != "in_tracker"})
    with contextlib.redirect_stdout(io.StringIO()):
        assert "Volumes.in_tracker present" in validate.run_checks(changed).failures
    print("PASS validator: comments in config_json do not change the checks; missing, unreadable or without layers is a failure (#282)", flush=True)


def check_tracks(validate, data, new_failures):
    """Track ownership and identity (#272)."""
    a = data.a
    n_part, parents = ak.to_list(ak.num(a["particle_e"], axis=1)), ak.to_list(a["track_parent_idx"])
    event, legs = next((e, legs) for e, row in enumerate(parents)
                       if len(legs := [i for i, p in enumerate(row) if p >= n_part[e]]) >= 2)
    first, second = legs[:2]
    assert parents[event][first] != parents[event][second]   # two legs, two tracks: valid in the unmodified sample
    failures = new_failures(set_value(a, "track_parent_idx", parents[event][first], event, second))
    assert f"every particle or conversion leg has at most one track (first at event {event}, row {second})" in failures, failures
    # A leg without a track: drop the track_* row (and what points to tracks).
    columns = [k for k in a.fields if k.startswith("track_") and "_edge_" not in k]
    fewer = a[[k for k in a.fields if not k.startswith(("track_to_cell_", "particle_to_node_", "supercluster_"))]]
    for k in columns:
        fewer = ak.with_field(fewer, ak.Array([[x for i, x in enumerate(row) if (e, i) != (event, second)]
                                               for e, row in enumerate(ak.to_list(a[k]))]), k)
    links = ak.to_list(a["particle_track_idx"])
    links[event] = [t - (t > second) for t in links[event]]
    fewer = ak.with_field(fewer, ak.Array(links), "particle_track_idx")
    config = dict(validate.run_configuration(data.run_info), Do_superclustering=False)
    failures = new_failures(fewer, config_json=np.array([json.dumps(config)], dtype=object))
    assert not failures, failures

    # The pion's track given to a photon, with both links changed.
    pdg, track = ak.to_list(a["particle_pdgid"])[0], ak.to_list(a["particle_track_idx"])[0]
    pion, photon = pdg.index(211), pdg.index(22)
    k = track[pion]
    stolen = set_value(set_value(set_value(a, "particle_track_idx", k, 0, photon), "particle_track_idx", -1, 0, pion),
                       "track_parent_idx", photon, 0, k)
    assert {f"the particle of a track is charged (first at event 0, row {k})",
            f"track_pdgid is the PDG ID of the track's particle (first at event 0, row {k})"} <= new_failures(stolen)
    wrong = set_value(a, "track_pdgid", 11, event, first)
    assert new_failures(wrong) == {f"track_pdgid is 22 for the track of a conversion leg (first at event {event}, row {first})"}
    print("PASS validator: one track per particle or leg, with its PDG ID; a leg without track is valid (#272)", flush=True)


def check_accepted_tracks(validate, data):
    """Impossible accepted tracks (#363)."""
    # The sample can have tracks affected by #10 itself; leave them out.
    r_max, z_max = (float(data.run_info[f"tracker_region_{k}_max_mm"][0]) for k in ("r", "abs_z"))
    a = data.a
    rho = np.sin(a["track_theta"]) / abs(a["track_qoverp"] * float(data.run_info["magnetic_field_tesla"][0]) * 0.299792458)
    curling = 2 * rho + abs(a["track_d0"]) < r_max + 1
    flags = a["track_in_acceptance"]
    natural = [(e, i) for e, r in enumerate(ak.to_list(curling & (flags == 1))) for i, x in enumerate(r) if x]
    assert natural, "sample has no accepted track that curls up"
    a = ak.with_field(a, ak.where(curling, 0, a["track_in_acceptance"]), "track_in_acceptance")
    layers = "accepted tracks cross the calorimeter layers"
    distance = "|track_d0| of accepted tracks <= distance of the production vertex from the beam axis"
    curl_up = f"{layers} (tracks curling up in front of the calorimeter)"
    def reports(arrays, **changes):
        changed = dataclasses.replace(data, a=arrays, keys=list(arrays.fields), **changes)
        with contextlib.redirect_stdout(io.StringIO()):
            c = validate.run_checks(changed)
        return set(c.failures), set(c.known)
    valid = reports(a)
    assert not valid[0] and not any(layers in k or distance in k for k in valid[1]), valid
    def new(arrays, **changes):
        failures, known = reports(arrays, **changes)
        return failures - valid[0], known - valid[1]
    radii = validate.layer_radii(validate.run_configuration(data.run_info), data.tree, r_max, data.materials)
    assert len(radii) == 6 and r_max < radii[0] and np.all(np.diff(radii) > 0), radii
    n_part = ak.to_list(ak.num(a["particle_e"], axis=1))
    tracks = [(e, i, abs(z) < 0.99 * radii[0] * z_max / r_max)
              for e, (parents, flags, zs) in enumerate(zip(*(ak.to_list(a[f"track_{k}"]) for k in ("parent_idx", "in_acceptance", "z_layer_0"))))
              for i, (p, flag, z) in enumerate(zip(parents, flags, zs)) if flag == 1 and p < n_part[e]]
    event, row, _ = next(t for t in tracks if t[2])
    forward = next(t for t in tracks if not t[2])
    at = lambda e, i: f" (first at event {e}, row {i})"
    def scaled(d, factor, axes, e, i, only=range(6)):
        for axis in axes:
            for layer in only:
                k = f"track_{axis}_layer_{layer}"
                d = set_value(d, k, factor * ak.to_list(a[k])[e][i], e, i)
        return d
    # Barrel and endcap tracks: too far away or too close, in one or all layers.
    for e, i, barrel in ((event, row, True), forward):
        for name, broken in {
                "all layers x 100": scaled(a, 100.0, "xyz", e, i),
                "first layer x 1.01": scaled(a, 1.01, "xyz", e, i, [0]),
                "last layer x 0.99": scaled(a, 0.99, "xyz", e, i, [5]),
                "projection missing": ak.with_field(scaled(a, 1.0, "xyz", e, i), scaled(a, 0.0, "x", e, i, [2])["track_x_layer_2"] - 1e6, "track_x_layer_2"),
                "projection NaN": set_value(a, "track_y_layer_3", float("nan"), e, i),
                # On the layers, but on a line that does not come from the tracker region.
                "outside in z" if barrel else "outside in r": scaled(a, 1e4, "z" if barrel else "xy", e, i)}.items():
            failures, known = new(broken)
            assert any(f.startswith(layers + " (first") for f in failures) and not known, (name, barrel, failures, known)
    # The perigee is not farther from the axis than the vertex.
    assert new(set_value(a, "track_d0", 219450.0, event, row))[0] >= {distance + at(event, row)}
    vertex = float(np.hypot(*(ak.to_list(a[f"particle_prod_{k}"])[event][ak.to_list(a["track_parent_idx"])[event][row]] for k in "xy")))
    assert new(set_value(a, "track_d0", -vertex - 1.0, event, row)) == ({distance + at(event, row)}, set())
    for k in ("d0", "z0", "theta", "phi", "qoverp"):
        assert "track_{d0,z0,theta,phi,qoverp} of accepted tracks finite" + at(event, row) in new(
            set_value(a, f"track_{k}", float("nan"), event, row))[0], k
    assert new(set_value(a, "track_in_acceptance", 2, event, row))[0] == {"track_in_acceptance is 0 or 1" + at(event, row)}
    # An unusable track has placeholders; with track_in_acceptance 1 they are impossible.
    unusable = a
    for k in ("d0", "z0", "theta", "phi", "qoverp"):
        unusable = set_value(unusable, f"track_{k}", -1e7, event, row)
    for k in [f"track_{axis}_layer_{i}" for axis in "xyz" for i in range(6)]:
        unusable = set_value(unusable, k, -1e6, event, row)
    assert {layers + at(event, row), distance + at(event, row)} <= new(unusable)[0]
    assert new(set_value(unusable, "track_in_acceptance", 0, event, row)) == (set(), set())
    # Open issues: carbon (#362) and a track that cannot reach the calorimeter (#10).
    far = scaled(set_value(a, "track_d0", 219450.0, event, row), 100.0, "xyz", event, row)
    parent = ak.to_list(a["track_parent_idx"])[event][row]
    carbon = set_value(far, "particle_q", 6, event, parent)
    carbon = set_value(carbon, "track_qoverp", 6 * abs(ak.to_list(a["track_qoverp"])[event][row]), event, row)
    expected = {f"{message} (multiply charged particles){at(event, row)} (#362)" for message in (layers, distance)}
    assert new(carbon) == (set(), expected), new(carbon)
    slow = set_value(a, "track_in_acceptance", 1, *natural[0])
    assert new(slow) == (set(), {f"{curl_up}{at(*natural[0])} (#10)"}), new(slow)
    # A wrong q/p or field must not turn an impossible track into one that curls up.
    momentum = "track_qoverp of accepted tracks is q/p of the particle or conversion leg"
    leg = next((e, i) for e, (parents, flag) in enumerate(zip(ak.to_list(a["track_parent_idx"]), ak.to_list(a["track_in_acceptance"])))
               for i, p in enumerate(parents) if p >= n_part[e] and flag[i] == 1)
    for e, i in ((event, row), leg):
        q_over_p = ak.to_list(a["track_qoverp"])[e][i]
        for factor in (1000, -1, 1.0001):
            broken = set_value(scaled(a, 100.0, "xyz", e, i), "track_qoverp", factor * q_over_p, e, i)
            assert momentum + at(e, i) in new(broken)[0], (e, i, factor, new(broken))
    info = dict(data.run_info, magnetic_field_tesla=np.array([3800.0], dtype=np.float32))
    assert "RunInfo.magnetic_field_tesla is the configured field (3800 instead of 3.8 in row 0)" in new(a, run_info=info)[0]
    # They do not hide another impossible track.
    e, i, _ = forward
    both = scaled(slow, 100.0, "xyz", e, i)
    assert new(both) == ({layers + at(e, i)}, {f"{curl_up}{at(*natural[0])} (#10)"}), new(both)
    # The radii come from the configuration: other layers do not fit these tracks.
    config = validate.run_configuration(data.run_info)
    config["Geometry_definition"]["Layer_gap"] = 200
    info = dict(data.run_info, config_json=np.array([json.dumps(config)], dtype=object))
    assert any(f.startswith(layers) for f in new(a, run_info=info)[0])
    print(f"PASS validator: impossible accepted tracks are failures ({len(tracks)} valid ones pass), "
          "unusable tracks are not; #10 and #362 are known and hide nothing (#363)", flush=True)


def check_modes(validate, output):
    """The columns of each running mode (#363); Detector_Geantino is in test_geantino_scan.py."""
    for mode in MODES:
        data = validate.load(str(output / f"{mode}.root"))
        def failures(arrays):
            with contextlib.redirect_stdout(io.StringIO()):
                return validate.run_checks(dataclasses.replace(data, a=arrays, keys=list(arrays.fields))).failures
        assert not failures(data.a), (mode, failures(data.a))
        # The list is what COCOA writes, not only what the validator knows.
        written = {k for k in data.a.fields if not k.startswith(("event_", "run_", "gen_", "track_"))}
        assert written == set(validate.MODE_COLUMNS[mode]), (mode, written ^ set(validate.MODE_COLUMNS[mode]))
        for column in validate.MODE_COLUMNS[mode]:
            assert failures(ak.without_field(data.a, column)) == [f"columns of {mode} present (missing: {column})"], (mode, column)
        column = validate.MODE_COLUMNS[mode][0]
        assert failures(ak.with_field(data.a, [[[0]]] * len(data.a), column)) == [
            f"columns of {mode} have one value or one list per event (not: {column})"], failures(ak.with_field(data.a, [[[0]]] * len(data.a), column))
        if mode == "PFlow_debug_E_p_template":
            assert int(ak.sum(ak.num(data.a["track_d0"], axis=1))) > 0, "no tracks"
            assert "table track_* present" in failures(data.a[[k for k in data.a.fields if not k.startswith("track_")]])
        # Another mode writes other columns: the recorded mode decides.
        config = dict(validate.run_configuration(data.run_info), Type_of_running="Standard")
        standard = dataclasses.replace(data, run_info=dict(data.run_info, config_json=np.array([json.dumps(config)], dtype=object)))
        with contextlib.redirect_stdout(io.StringIO()):
            assert "table particle_* present" in validate.run_checks(standard).failures
    print(f"PASS validator: {', '.join(MODES)} pass with the columns they write, and each missing one is named (#363)", flush=True)


def check_rows(validate, data, new_failures):
    """End state with unknown material or volume, and row numbers in the messages (#293)."""
    a = data.a
    pdg = ak.to_list(a["particle_pdgid"])[0]
    tracker = "particle_end_in_tracker matches Volumes.in_tracker of the end volume"
    for row in (pdg.index(11), pdg.index(211)):
        unknown = set_value(a, "particle_end_material_idx", -1, 0, row)
        assert not new_failures(unknown), new_failures(unknown)
        flag = 1 - ak.to_list(a["particle_end_in_tracker"])[0][row]
        assert new_failures(set_value(unknown, "particle_end_in_tracker", flag, 0, row)) == {f"{tracker} (first at event 0, row {row})"}
        # Without a volume there is nothing to compare the flag with.
        nowhere = set_value(set_value(unknown, "particle_end_volume_idx", -1, 0, row), "particle_end_in_tracker", flag, 0, row)
        assert not new_failures(nowhere), new_failures(nowhere)
        # An invalid material index does not hide the flag either.
        invalid = set_value(set_value(a, "particle_end_material_idx", 99999, 0, row), "particle_end_in_tracker", flag, 0, row)
        assert f"{tracker} (first at event 0, row {row})" in new_failures(invalid)
    material = ak.to_list(a["particle_end_material_idx"])[0][1]
    shifted = set_value(set_value(a, "particle_end_material_idx", -1, 0, 0), "particle_end_material_idx",
                        (material + 1) % len(data.materials["material_idx"]), 0, 1)
    assert any("particle_end_material_idx is the material" in f and "(first at event 0, row 1)" in f for f in new_failures(shifted))
    # A secondary vertex in front of the primary whose incoming ID is wrong.
    event = next(e for e, row in enumerate(ak.to_list(a["conv_vtx_in_particle_idx"])) if row and row[0] >= 0)
    double = a
    for k in [k for k in a.fields if k.startswith("conv_vtx_")]:
        rows = ak.to_list(a[k])
        rows[event] = rows[event][:1] + rows[event]
        double = ak.with_field(double, ak.Array(rows), k)
    double = set_value(double, "conv_vtx_in_particle_idx", -1, event, 0)
    track_id = ak.to_list(double["conv_vtx_in_g4_track_id"])[event][1]
    double = set_value(double, "conv_vtx_in_g4_track_id", track_id + 1, event, 1)
    message = "conv_vtx_in_g4_track_id equals particle_g4_track_id of the linked primary"
    assert f"{message} (first at event {event}, row 1)" in new_failures(double), new_failures(double)
    print("PASS validator: tracker flag checked with unknown material, messages give the row of the table (#293)", flush=True)


def check_fingerprint(validate, compare, data, sample):
    """Incomplete geometry fingerprints in the validator and the comparator (#295)."""
    fields = ("geometry_fingerprint", "geometry_fingerprint_version", "geometry_fingerprint_v1")
    def validator(run_info):
        with contextlib.redirect_stdout(io.StringIO()):
            return validate.run_checks(dataclasses.replace(data, run_info=run_info)).failures
    def without(info, *names):
        return {k: v for k, v in info.items() if k not in names}
    for field in fields:
        failures = validator(without(data.run_info, field))
        assert len(failures) == 1 and field in failures[0], (field, failures)
    assert validator({**data.run_info, "geometry_fingerprint_version": np.array([1])}) == [
        "RunInfo.geometry_fingerprint_version valid (1 instead of 2 in row 0)"]
    legacy = without(data.run_info, *fields, "run_key")
    legacy["geometry_fingerprint"] = data.run_info["geometry_fingerprint_v1"]
    old = dataclasses.replace(data, run_info=legacy, a=ak.without_field(data.a, "run_key"), keys=[k for k in data.keys if k != "run_key"])
    with contextlib.redirect_stdout(io.StringIO()):
        assert not validate.run_checks(old).failures
    # A file with a run_key is newer than version 2.
    assert any("geometry_fingerprint_v1" in f for f in validator(without(data.run_info, *fields[1:])))

    current = compare.load(str(sample), "Out_Tree")
    def output(info):
        return compare.Output("", current.arrays, {**current.run_level, "RunInfo": info})
    def comparator(ref, new, ignore=frozenset()):
        failures = []
        with contextlib.redirect_stdout(io.StringIO()):
            compare.compare_run_level(output(ref), output(new), failures, ignore)
        return failures
    info = current.run_level["RunInfo"]
    legacy = {**without(info, *fields, "run_key"), "geometry_fingerprint": info["geometry_fingerprint_v1"]}
    assert comparator(legacy, info) == comparator(info, legacy, {"run_key"}) == comparator(legacy, legacy) == []
    assert comparator(info, legacy) == ["RunInfo.run_key"]
    # A file with a run_key is not a legacy file, also if both files are the same.
    stripped = {**legacy, "run_key": info["run_key"]}
    for ref, new in ((stripped, stripped), (stripped, info), (info, stripped)):
        failures = comparator(ref, new)
        for side, output_info in (("reference", ref), ("candidate", new)):
            for field in fields[1:]:
                assert (f"RunInfo.{field} missing in the {side}" in failures) == (output_info is stripped), (field, side, failures)
    # The version-1 digest must not stand in for invalid version-2 fields.
    text = lambda value: np.array([value], dtype=object)
    for field, value in ((fields[1], np.array([99])), (fields[0], text("")), (fields[0], text("Z" * 32)), (fields[2], text(""))):
        invalid = {**info, field: value}
        for ref, new, side in ((legacy, invalid, "candidate"), (invalid, legacy, "reference"), (invalid, invalid, "candidate")):
            failures = comparator(ref, new)
            assert any(f.startswith(f"RunInfo.{field} ") and f.endswith(f"in the {side}") for f in failures), (field, side, failures)
    other = {**legacy, "geometry_fingerprint": np.array(["0" * 32], dtype=object)}
    assert comparator(other, info) == comparator(info, other, {"run_key"}) == ["RunInfo.geometry_fingerprint"]
    for field in fields:
        broken = without(info, field)
        for good in (info, legacy):
            assert f"RunInfo.{field} missing in the candidate" in comparator(good, broken), field
            assert f"RunInfo.{field} missing in the reference" in comparator(broken, good), field
    broken = without(legacy, "geometry_fingerprint")
    assert "RunInfo.geometry_fingerprint missing in the candidate" in comparator(info, broken)
    assert "RunInfo.geometry_fingerprint missing in the reference" in comparator(broken, info)
    assert comparator(without(info, fields[0]), info, {fields[0]}) == []
    print("PASS validator and comparator name each missing geometry-fingerprint field, legacy files still match (#295)", flush=True)


def call_damaged(case):
    return damaged(case)


def check_damaged_columns(validate, data, new_failures):
    """Columns with too few or too many rows or another nesting, and links stored as floats: reported,
    no exception, independent checks go on (#272, #275, #314)."""
    a = data.a
    columns = [k for k in a.fields if a[k].ndim > 1]
    links = [k for k in columns if validate.is_link(k)]
    assert {"track_parent_idx", "particle_track_idx", "node_edge_end", "conv_el_vtx_idx", "supercluster_track"} <= set(links)
    assert not any("float" in validate.link_type_problem(a[k]) for k in links if validate.link_type_problem(a[k]))
    changes = {
        "short": lambda x: x[:, :-1],
        "empty": lambda x: x[:, :0],
        "long": lambda x: ak.concatenate([x, x[:, :1]], axis=1),
        "float": lambda x: ak.values_astype(x, np.float32),
        "empty float": lambda x: ak.values_astype(x[:, :0], np.float32),
        "scalar": lambda x: ak.num(x, axis=1),
        "nested": lambda x: ak.unflatten(x, np.ones(int(ak.sum(ak.num(x, axis=1))), dtype=int), axis=1),
        "flat": lambda x: ak.flatten(x, axis=2),
    }
    for_nested = [k for k in columns if a[k].ndim > 2]
    assert set(for_nested) == set(validate.NESTED_COLUMNS), for_nested
    applies = {"float": links, "empty float": links, "nested": [k for k in columns if k not in for_nested], "flat": for_nested}
    cases = [(change, k) for change in changes for k in applies.get(change, columns)]
    # An unrelated corruption in every one of them, except where it needs the column itself.
    event = next(e for e, n in enumerate(ak.to_list(ak.num(a["cell_layer"], axis=1))) if n)
    nucl = next(e for e, n in enumerate(ak.to_list(ak.num(a["nucl_dau_px"], axis=1))) if n)
    def other_failure(column):
        return "nucl_dau_px finite" if column != "nucl_dau_px" else "cell_layer in [0, 6)"
    global damaged   # inherited by the forked workers with the sample in memory
    def damaged(case):
        change, column = case
        try:
            d = ak.with_field(a, changes[change](a[column]), column)
            return new_failures(set_value(d, "nucl_dau_px", float("nan"), nucl) if column != "nucl_dau_px"
                                else set_value(d, "cell_layer", 99, event))
        except Exception as error:
            return {f"raised {type(error).__name__}: {error}"}
    with multiprocessing.get_context("fork").Pool(16) as pool:
        results = dict(zip(cases, pool.map(call_damaged, cases, chunksize=4)))
    silent = set()
    for (change, column), failures in results.items():
        other = other_failure(column)
        assert other in failures, (change, column, failures)
        if failures == {other}:
            silent.add(column)
        nesting = {"scalar": "one value per event", "nested": "2 instead of 1 list levels", "flat": "1 instead of 2 list levels"}
        if change in nesting:
            assert f"columns have one value or list per table row (not: {column} ({nesting[change]}))" in failures, (change, column, failures)
        if change in ("float", "empty float"):
            assert f"link columns are stored as integers (not: {column} (float32))" in failures, (column, failures)
    # The known defect #37 exempts the row count of this one.
    assert silent <= {"cell_pflow_object_idx"}, silent
    for column in ("particle_q", "track_pdgid", "supercluster_track", "supercluster_conv_track", "track_parent_idx", "particle_track_idx"):
        table = column.split("_")[0]
        assert results["short", column] == {"nucl_dau_px finite",
                                            f"{table}_* branches have equal lengths (mismatch: ['{column}'])"}, results["short", column]
    for change in ("short", "long"):
        for column in ("particle_to_node_idx", "particle_to_node_weight"):
            assert results[change, column] == {"nucl_dau_px finite", f"{column} has one row per particle (first at event 0)"}, results[change, column]
    # No edges in any event: the stored type is checked all the same, integers and arrays without a type are valid.
    for dtype, expected in ((np.int32, set()), (np.float32, {"link columns are stored as integers (not: node_edge_end (float32))"})):
        no_edges = ak.with_field(a, a["node_edge_start"][:, :0], "node_edge_start")
        no_edges = ak.with_field(no_edges, ak.values_astype(a["node_edge_end"][:, :0], dtype), "node_edge_end")
        assert new_failures(no_edges) == expected, (dtype, new_failures(no_edges))
    assert not new_failures(ak.with_field(no_edges, ak.Array([[]] * len(a)), "node_edge_end"))
    # Same rows, but one weight too few in a row.
    inner = [[list(row) for row in e] for e in ak.to_list(a["particle_to_node_weight"])]
    event, row = next((e, i) for e, rows in enumerate(inner) for i, w in enumerate(rows) if w)
    inner[event][row].pop()
    assert new_failures(ak.with_field(a, ak.Array(inner), "particle_to_node_weight")) == {
        f"particle_to_node_weight entries align with particle_to_node_idx (first at event {event}, row {row})"}
    print(f"PASS validator: {len(columns)} columns with too few or too many rows or another nesting and {len(links)} links stored as floats, "
          "one at a time: reported, independent checks go on (#272, #275, #314)", flush=True)


def check_comparator(validate, compare, sample):
    """Edge attributes, configurations and unusable columns in the comparator (#275, #312)."""
    current = compare.load(str(sample), "Out_Tree")
    def failures_of(ref, new, ignore=()):
        with contextlib.redirect_stdout(io.StringIO()):
            return compare.compare(ref, new, set(ignore))
    start, end = current.arrays["node_edge_start"], current.arrays["node_edge_end"]
    assert ak.all(ak.num(start) >= 2), "every event needs two edges"
    def weighted(values, reverse=False):
        arrays = ak.with_field(current.arrays, values, "node_edge_weight")
        if reverse:
            for k in ("node_edge_start", "node_edge_end", "node_edge_weight"):
                arrays = ak.with_field(arrays, arrays[k][:, ::-1], k)
        return dataclasses.replace(current, arrays=arrays)
    weight = ak.values_astype(ak.local_index(start) + 1, np.float32)
    nan = weight * np.float32("nan")
    mixed = ak.where(ak.local_index(start) == 0, np.float32("nan"), weight)
    for values in (weight, nan, mixed):
        assert failures_of(weighted(values), weighted(values)) == []
        assert failures_of(weighted(values), weighted(values, reverse=True)) == []
    assert failures_of(weighted(nan), weighted(mixed)) == failures_of(weighted(mixed), weighted(weight)) == ["node_edge_*"]
    # The NaN of another edge, and one NaN more: multiplicity counts.
    other = ak.where(ak.local_index(start) == 1, np.float32("nan"), ak.where(ak.local_index(start) == 0, np.float32(2), weight))
    assert failures_of(weighted(mixed), weighted(other)) == ["node_edge_*"]
    twice = {k: ak.concatenate([weighted(nan).arrays[k], weighted(nan).arrays[k][:, :1]], axis=1)
             for k in ("node_edge_start", "node_edge_end", "node_edge_weight")}
    doubled = weighted(nan)
    for k, v in twice.items():
        doubled.arrays = ak.with_field(doubled.arrays, v, k)
    assert failures_of(weighted(nan), doubled) == ["node_edge_*"]
    for wrong in (weight[:, :-1], weight[:, :0], ak.concatenate([weight, weight], axis=1)):
        assert failures_of(weighted(weight), weighted(wrong)) == ["row count: node_edge_weight (candidate)"]
        assert failures_of(weighted(wrong), weighted(weight)) == ["row count: node_edge_weight (reference)"]
    # The endpoints are still compared without the unusable attribute.
    moved = weighted(weight[:, :-1])
    moved.arrays = ak.with_field(moved.arrays, end, "node_edge_start")
    assert set(failures_of(weighted(weight), moved)) == {"row count: node_edge_weight (candidate)", "node_edge_*"}
    as_float = dataclasses.replace(current, arrays=ak.with_field(current.arrays, ak.values_astype(end, np.float32), "node_edge_end"))
    assert set(failures_of(current, as_float)) == {"node_edge_end", "invalid link: node_edge_end (candidate)"}
    # Also a file against itself: float endpoints without any edge, and endpoints with one value per event.
    def with_column(name, values):
        return dataclasses.replace(current, arrays=ak.with_field(current.arrays, values, name))
    def no_edges(dtype):
        arrays = ak.with_field(current.arrays, start[:, :0], "node_edge_start")
        return dataclasses.replace(current, arrays=ak.with_field(arrays, ak.values_astype(end[:, :0], dtype), "node_edge_end"))
    assert failures_of(no_edges(np.int32), no_edges(np.int32)) == []
    empty = no_edges(np.float32)
    assert failures_of(empty, empty) == [f"invalid link: node_edge_end ({side})" for side in ("reference", "candidate")]
    for endpoint in ("node_edge_start", "node_edge_end"):
        scalar = with_column(endpoint, ak.num(end, axis=1))
        assert failures_of(scalar, scalar) == [f"shape: {endpoint} ({side})" for side in ("reference", "candidate")]
        assert f"shape: {endpoint} (candidate)" in failures_of(current, scalar)
        assert failures_of(current, scalar, ["node_edge_start", "node_edge_end"]) == []
    # An attribute that only one file has is checked against that file's edges.
    assert failures_of(current, weighted(weight)) == []
    assert failures_of(weighted(weight), current) == ["missing: node_edge_weight"]
    for wrong, kind in ((weight[:, :0], "row count"), (weight[:, :-1], "row count"), (ak.num(weight, axis=1), "shape")):
        assert failures_of(current, weighted(wrong)) == [f"{kind}: node_edge_weight (candidate)"]
        assert failures_of(weighted(wrong), current) == ["missing: node_edge_weight", f"{kind}: node_edge_weight (reference)"]
        assert failures_of(current, weighted(wrong), ["node_edge_weight"]) == []
    print("PASS comparator: edge attributes with NaN, reordered edges, wrong lengths and float endpoints (#275, #312)", flush=True)

    rows = {k: np.repeat(v, 2) for k, v in current.run_level["RunInfo"].items()}
    def with_config(text):
        config_json = rows["config_json"].copy()
        config_json[1] = text
        return dataclasses.replace(current, run_level={**current.run_level, "RunInfo": {**rows, "config_json": config_json}})
    original = str(rows["config_json"][0])
    config = validate.parse_config(original)
    assert config["Save_truth_particle_graph"] is True and "//" in original
    plain = json.dumps(config)
    nested = copy.deepcopy(config)
    nested["Particle_flow"]["flags"] = [{"x": True}]
    numbered = copy.deepcopy(nested)
    numbered["Particle_flow"]["flags"] = [{"x": 1}]
    for reference_text, text in ((original, original), (original, plain), (plain, json.dumps({**config, "Output_file_path": "elsewhere"})),
                                 (original, json.dumps({**config, "Output_file_path": "elsewhere"}))):
        assert failures_of(with_config(reference_text), with_config(text)) == [], text
    for reference_text, change in ((plain, {**config, "Save_truth_particle_graph": 1}), (plain, {**config, "Save_truth_particle_graph": False}),
                                   (original, {**config, "Save_truth_particle_graph": 1}), (json.dumps(nested), numbered)):
        assert failures_of(with_config(reference_text), with_config(json.dumps(change))) == ["RunInfo.config_json"], change
    for text in ("[]", "null", "1", "", "{"):
        message = "RunInfo.config_json is not a JSON object in row 1"
        assert failures_of(with_config(plain), with_config(text)) == [f"{message} (candidate)"], text
        assert failures_of(with_config(text), with_config(plain)) == [f"{message} (reference)"], text
        assert failures_of(with_config(text), with_config(plain), ["config_json"]) == []
    print("PASS comparator: configurations read as COCOA does, true is not 1, non-objects named with row and side (#312)", flush=True)


def check_supercluster_table(validate, data):
    """The supercluster table is required where the writer creates it (#314)."""
    def failures_of(tree="Out_Tree", **options):
        config = validate.run_configuration(data.run_info)
        config.update(options)
        kept = data.a[[k for k in data.a.fields if not k.startswith("supercluster_")]]
        changed = dataclasses.replace(data, a=kept, keys=list(kept.fields), tree=tree,
                                      run_info=dict(data.run_info, config_json=np.array([json.dumps(config)], dtype=object)))
        with contextlib.redirect_stdout(io.StringIO()):
            return validate.run_checks(changed).failures
    message = "table supercluster_* present (Do_superclustering)"
    assert failures_of() == failures_of("Low_Tree") == [message]
    assert failures_of(Do_superclustering=False) == []
    assert message not in failures_of("High_Tree") and message not in failures_of(Type_of_running="Detector_response")
    print("PASS validator: missing supercluster table reported only if the run writes one (#314)", flush=True)


def check_high_granularity(validate, sample):
    """High_Tree against the tables of Low_Tree (#311)."""
    def failures_of(data, arrays=None, **changes):
        changed = dataclasses.replace(data, **changes)
        if arrays is not None:
            changed.a, changed.keys = arrays, list(arrays.fields)
        with contextlib.redirect_stdout(io.StringIO()) as printed:
            checker = validate.run_checks(changed)
        return set(checker.failures), printed.getvalue(), checker
    for tree in ("Low_Tree", "High_Tree"):
        data = validate.load(str(sample), tree)
        failures, printed, checker = failures_of(data)
        assert not failures and "skipped" not in printed and "note: calorimeter" not in printed, (tree, failures, printed)
        print(f"PASS validator: {checker.passed} checks pass on {tree} (#311)", flush=True)

    # Low_Tree: links to the cells of High_Tree need the cell count of High_Tree.
    low = validate.load(str(sample), "Low_Tree")
    column = "high_cell_to_low_cell_edge"
    assert int(ak.sum(ak.num(low.a[column], axis=1))) > 0, "sample has no links between low and high cells"
    beyond = ak.with_field(low.a, low.a[column] + 100000, column)
    range_failure, count_failure = f"{column} -> cell_* of High_Tree", "High_Tree has the table cell_* that Low_Tree points to"
    assert range_failure in failures_of(low, beyond)[0]
    assert failures_of(low, beyond, n_high_cells=None)[0] == {count_failure}
    # The same with files: without cell_e the count comes from another column.
    with uproot.open(sample, handler=uproot.source.file.MultithreadedFileSource) as f:
        class WithoutColumns:
            def __init__(self, tree, dropped):
                self.tree, self.dropped = tree, dropped
            def keys(self):
                return [k for k in self.tree.keys() if not self.dropped(k)]
            def __getitem__(self, key):
                return self.tree[key]
        high = f["High_Tree"]
        n_cells = validate.table_rows(WithoutColumns(high, lambda k: k == "cell_e"), "cell")
        assert ak.to_list(n_cells) == ak.to_list(low.n_high_cells) and ak.sum(n_cells) > 0
        assert range_failure in failures_of(low, beyond, n_high_cells=n_cells)[0]
        assert validate.table_rows(WithoutColumns(high, lambda k: k.startswith("cell_")), "cell") is None
    # One event too few: named with both counts, other checks go on.
    beyond = set_value(beyond, "particle_lambda_tracker", -5.0)
    assert failures_of(low, beyond, n_high_cells=low.n_high_cells[:-1])[0] == {
        f"High_Tree (cell_*) has as many events as Low_Tree ({N_EVENTS - 1} and {N_EVENTS})", "particle_lambda_tracker >= 0"}
    a = data.a
    assert {"cell_parent_idx", "cell_parent_list", "cell_conv_el_idx", "cell_layer", "track_parent_idx", "particle_to_node_idx"} <= checker.columns.read
    # 3 + 3 layers in Low_Tree, 4 + 3 sublayers in High_Tree.
    assert "track_x_layer_6" in a.fields and "track_x_layer_7" not in a.fields
    # High_Tree has no pflow_* table that cell_pflow_object_idx could point to.
    for column in sorted((checker.columns.read | {"cell_e", "track_d0"}) - {"cell_pflow_object_idx"}):
        assert any(column in f for f in failures_of(data, ak.without_field(a, column))[0]), column
    # (track_* of High_Tree has no rows, #15; its graph edges use the tracks of Low_Tree.)
    for column in ("cell_parent_idx", "cell_conv_el_idx", "track_to_cell_edge_start"):
        event = next(i for i, n in enumerate(ak.to_list(ak.num(a[column], axis=1))) if n)
        assert any(f.startswith(column) for f in failures_of(data, set_value(a, column, 99999, event))[0]), column
    assert any("cell_layer in [0, 7)" in f for f in failures_of(data, ak.with_field(a, 0 * a["cell_layer"] + 7, "cell_layer"))[0])
    for table in ("cell", "track"):
        kept = a[[k for k in a.fields if not k.startswith(table + "_")]]
        assert f"table {table}_* present" in failures_of(data, kept)[0], table
    for table in data.companion_rows:
        # No count, or one event too few: one failure that says so, local checks go on.
        local = ak.with_field(a, 0 * a["cell_layer"] + 7, "cell_layer")
        for rows, message in ((None, f"Low_Tree has the table {table}_* that High_Tree points to"),
                              (data.companion_rows[table][:-1], f"Low_Tree ({table}_*) has as many events as High_Tree ({N_EVENTS - 1} and {N_EVENTS})")):
            companion = {k: v for k, v in {**data.companion_rows, table: rows}.items() if v is not None}
            failures, printed, _ = failures_of(data, local, companion_rows=companion)
            assert failures == {message, "cell_layer in [0, 7)"} and f"the rows of Low_Tree {table}_*" in printed, (table, failures)
    # Links between the cells of the two trees are checked in High_Tree too.
    assert "low_cell_to_high_cell_edge" in a.fields and "high_cell_to_low_cell_edge" in a.fields
    for column, tree in (("low_cell_to_high_cell_edge", "Low_Tree"), ("high_cell_to_low_cell_edge", "High_Tree")):
        linked = ak.with_field(a, ak.Array([[99999]] * len(a)), column)
        assert f"{column} -> cell_* of {tree}" in failures_of(data, linked)[0], column
    print("PASS validator: missing High_Tree columns and invalid references into Low_Tree reported (#311)", flush=True)


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-output-tools-"))
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    validate = module(cocoa / "util/validate_output.py", "validate_output")
    compare = module(cocoa / "util/compare_outputs.py", "compare_outputs")

    # --- One sample with every table -------------------------------------------
    config = json.loads((cocoa / "config/config_minbias.json").read_text())
    geometry = config["Geometry_definition"]
    geometry["Detector_granularity"]["Number_of_pixels_ECAL"] = [32, 32, 16]
    geometry["Detector_granularity"]["Number_of_pixels_HCAL"] = [16, 16, 8]
    config["Fiducial_cuts"].update({"pt_min_gev": 0.0, "eta_max": 4.0})
    config["Particle_flow"] = json.loads((cocoa / "config/config_Wlep.json").read_text())["Particle_flow"]
    config["Do_superclustering"] = True
    config["Output_file_path"] = str(output / "unused.root")
    for asset in ("tracking_configuration", "pflow_configuration"):
        (output / asset).symlink_to(cocoa / asset, target_is_directory=True)
    (output / "config.json").write_text(commented(config))
    high = copy.deepcopy(config)
    high["Use_high_granularity"] = True
    high["Do_superclustering"] = False
    high["Geometry_definition"]["Detector_granularity"].update(Number_of_pixels_ECAL=[8, 8, 8], Number_of_pixels_HCAL=[8, 8, 8])
    high["Geometry_definition"]["High_Granularity_detector"] = {
        "Number_of_pixels_ECAL": [[16, 16], [16], [16]], "Number_of_pixels_HCAL": [[16], [16], [16]],
        "Width_of_ECAL_layers_in_X0": [[2, 2], [16], [2]], "Width_of_HCAL_layers_in_Lambda_int": [[1.5], [4.1], [1.8]]}
    (output / "high.json").write_text(json.dumps(high))
    write_hepmc(output / "events.hmc", N_EVENTS, 7)
    (output / "input.mac").write_text(f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {output / 'events.hmc'}\n/run/beamOn {N_EVENTS}\n")
    sample = output / "events.root"
    def simulate(config_name, root_file, log_name):
        with (output / log_name).open("w") as log:
            result = subprocess.run([str(executable), "-c", str(output / config_name), "-m", str(output / "input.mac"),
                                     "-s", "5", "-o", str(root_file)], cwd=output, stdout=log, stderr=subprocess.STDOUT, timeout=1200)
        assert result.returncode == 0, f"simulation failed, see {output / log_name}"
    high_sample = output / "high.root"
    for mode in MODES:
        (output / f"{mode}.json").write_text(json.dumps(dict(config, Type_of_running=mode, Do_superclustering=False)))
    with ThreadPoolExecutor(2 + len(MODES)) as pool:
        list(pool.map(simulate, ("config.json", "high.json", *(f"{mode}.json" for mode in MODES)),
                      (sample, high_sample, *(output / f"{mode}.root" for mode in MODES)),
                      ("run.log", "high.log", *(f"{mode}.log" for mode in MODES))))

    data = validate.load(str(sample))
    a = data.a
    for branch in ("track_d0", "topo_e", "pflow_e", "supercluster_e", "node_edge_start", "conv_vtx_x", "nucl_vtx_x", "true_jet_pt"):
        assert int(ak.sum(ak.num(a[branch], axis=1))) > 0, f"sample has no {branch} rows"
    baseline = validate.run_checks(data)
    assert not baseline.failures, f"validator fails on a valid sample: {baseline.failures}"
    print(f"PASS validator: {baseline.passed} checks pass on the sample (known defects: {len(baseline.known)})", flush=True)

    # --- Corruptions the validator must report -----------------------------------
    first = lambda branch: next(i for i, n in enumerate(ak.to_list(ak.num(a[branch], axis=1))) if n)
    # Two runs with different secondary-photon thresholds (#331). Use the
    # same event twice and make one conversion in the second run secondary. The
    # event must not have secondary conversions of its own.
    event = next(i for i, p in enumerate(ak.to_list(a["conv_vtx_in_particle_idx"])) if p and min(p) >= 0)
    merged = copy.copy(data)
    merged.a = a[[event, event]]
    merged.a = ak.with_field(merged.a, [0, 0], "event_id")
    merged.a = ak.with_field(merged.a, [10, 20], "run_key")
    photon = int(a["conv_vtx_in_particle_idx"][event][0])
    assert photon >= 0
    merged.a = set_value(merged.a, "conv_vtx_in_particle_idx", -1, event=1)
    merged.a = set_value(merged.a, "particle_end_process_subtype", 0, event=1, index=photon)
    merged.run_info = {name: np.repeat(values, 2) for name, values in data.run_info.items()}
    merged.run_info["n_events_processed"][:] = 1
    merged.run_info["run_key"][:] = [10, 20]
    threshold = merged.run_info["truth_record_conversion_secondary_photon_e_min_mev"]
    energy = float(a["conv_vtx_in_e"][event][0])
    threshold[:] = [2 * energy, 0]
    assert not validate.run_checks(merged).failures
    threshold[:] = [0, 2 * energy]
    assert validate.run_checks(merged).failures == ["secondary conversions above the recording threshold"]
    print("PASS secondary conversions checked against their own run's threshold (#331)", flush=True)

    corruptions = {
        "truth-graph edge start out of range": lambda d: set_value(d, "node_edge_start", 99999, first("node_edge_start")),
        "truth-graph edge end -1": lambda d: set_value(d, "node_edge_end", -1, first("node_edge_end")),
        "cell_parent_idx out of range": lambda d: set_value(d, "cell_parent_idx", 99999, first("cell_parent_idx")),
        "cell_conv_el_idx out of range": lambda d: set_value(d, "cell_conv_el_idx", 99999, first("cell_conv_el_idx")),
        "track_parent_idx out of range": lambda d: set_value(d, "track_parent_idx", 99999, first("track_parent_idx")),
        "cell_e row dropped": lambda d: ak.with_field(d, ak.Array([v[1:] if i == first("cell_e") else v
                                                                  for i, v in enumerate(ak.to_list(d["cell_e"]))]), "cell_e"),
        "track_d0 row dropped": lambda d: ak.with_field(d, ak.Array([v[1:] if i == first("track_d0") else v
                                                                    for i, v in enumerate(ak.to_list(d["track_d0"]))]), "track_d0"),
        "run_seed differs from RunInfo": lambda d: ak.with_field(d, d["run_seed"] + 1, "run_seed"),
        "NaN particle_pt": lambda d: set_value(d, "particle_pt", float("nan"), first("particle_pt")),
        "particle_phi + 2 pi": lambda d: set_value(d, "particle_phi", 4.0, first("particle_phi")),
        "conv_el_pdgid 211": lambda d: set_value(d, "conv_el_pdgid", 211, first("conv_el_pdgid")),
        "negative particle_lambda_tracker": lambda d: set_value(d, "particle_lambda_tracker", -5.0, first("particle_lambda_tracker")),
        "nucl_dau_vtx_idx -1": lambda d: set_value(d, "nucl_dau_vtx_idx", -1, first("nucl_dau_vtx_idx")),
        "supercluster_track out of range": lambda d: set_value(d, "supercluster_track", 99999, first("supercluster_track")),
        "jet constituent index out of range": lambda d: set_value(d, "true_jet_constituents_jetIndex", 99999, first("true_jet_constituents_jetIndex")),
        "cell-to-cell edge out of range": lambda d: set_value(d, "cell_to_cell_edge_end", 99999, first("cell_to_cell_edge_end")),
        "graph node index out of range": lambda d: ak.with_field(d, ak.Array([[[99999.0] + row[1:] if row else row for row in ev]
                                                                              for ev in ak.to_list(d["particle_to_node_idx"])]),
                                                                 "particle_to_node_idx"),
        "fractional graph node index": lambda d: ak.with_field(d, ak.Array([[[0.5] + row[1:] if row else row for row in ev]
                                                                            for ev in ak.to_list(d["particle_to_node_idx"])]),
                                                               "particle_to_node_idx"),
        "NaN particle_eta": lambda d: set_value(d, "particle_eta", float("nan"), first("particle_eta")),
        "node_phi out of range": lambda d: set_value(d, "node_phi", 4.0, first("node_phi")),
        "cell_topo_idx out of range": lambda d: set_value(d, "cell_topo_idx", 99999, first("cell_topo_idx")),
    }
    # Particle <-> track ownership (#185). The sample must contain tracks of
    # particles and of conversion legs (track_parent_idx >= len(particle_*)).
    to_track, parent = ak.to_list(a["particle_track_idx"]), ak.to_list(a["track_parent_idx"])
    n_part = [len(v) for v in to_track]
    owned = [e for e, p in enumerate(parent) if sum(x < n_part[e] for x in p) >= 2]
    assert owned, "sample has no event with two particle tracks"
    assert any(x >= n_part[e] for e, p in enumerate(parent) for x in p), "sample has no conversion-leg track"
    event = owned[0]
    tracked = [i for i, t in enumerate(to_track[event]) if t >= 0]
    untracked = [i for i, t in enumerate(to_track[event]) if t < 0]
    def swap_links(d):
        values = ak.to_list(d["particle_track_idx"])
        i, j = tracked[:2]
        values[event][i], values[event][j] = values[event][j], values[event][i]
        return ak.with_field(d, ak.Array(values), "particle_track_idx")
    corruptions["swapped particle_track_idx links"] = swap_links
    if untracked:
        corruptions["particle claims another particle's track"] = lambda d: set_value(
            d, "particle_track_idx", to_track[event][tracked[0]], event, untracked[0])
    corruptions["track_parent_idx points to another particle"] = lambda d: set_value(
        d, "track_parent_idx", tracked[1], event, to_track[event][tracked[0]])

    # Calorimeter-face fields must be NaN for legs that did not reach it. Use a
    # leg that did not reach the calorimeter if there is one; without the
    # ID-support iron (config_minbias, #82) usually every leg reaches it, so
    # mark a reached leg as not reached instead.
    reached = ak.to_list(a["conv_el_calo_reached"])
    legs = [(e, i, v) for e, row in enumerate(reached) for i, v in enumerate(row)]
    unreached = [(e, i) for e, i, v in legs if v == 0]
    if unreached:
        event, index = unreached[0]
        corruptions["calo_x set although not reached"] = lambda d: set_value(d, "conv_el_calo_x", 1.0, event, index)
    else:
        event, index = next((e, i) for e, i, v in legs if v == 1)
        corruptions["calo_x set although not reached"] = lambda d: set_value(d, "conv_el_calo_reached", 0, event, index)
    # --- Validator batch #176-#178, #186-#189, #196 ------------------------------
    def leg_appended(sign):
        """A leg at rest appended to the first conversion vertex of every event with one (#178)."""
        def change(d):
            for key in [k for k in d.fields if k.startswith("conv_el_")]:
                extra = dict(q=sign, pdgid=-11 * sign, e=0.51099895, px=0., py=0., pz=0.,
                             g4_track_id=999999, vtx_idx=0, calo_reached=0).get(key[len("conv_el_"):], float("nan"))
                rows = ak.to_list(d[key])
                for row in rows:
                    if row:
                        row.append(extra)
                d = ak.with_field(d, ak.Array(rows), key)
            return d
        return change
    r_max = float(data.run_info["tracker_region_r_max_mm"][0])
    z_max = float(data.run_info["tracker_region_abs_z_max_mm"][0])
    def legs_at(x, z):
        """Every leg that reached the calorimeter moved to (x, 0, z) (#177)."""
        def change(d):
            reached = d["conv_el_calo_reached"] == 1
            for axis, value in zip("xyz", (x, 0.0, z)):
                d = ak.with_field(d, ak.where(reached, value, d[f"conv_el_calo_{axis}"]), f"conv_el_calo_{axis}")
            return d
        return change
    photons = [(e, i) for e, (pdg, n, reach) in enumerate(zip(ak.to_list(a["particle_pdgid"]),
                                                              ak.to_list(a["particle_n_scatters_tracker"]),
                                                              ak.to_list(a["particle_calo_reached"])))
               for i in range(len(pdg)) if pdg[i] == 22 and n[i] == 0 and reach[i] == 1]
    assert photons, "sample has no unscattered photon reaching the calorimeter"
    pe, pi = photons[0]
    e_photon = ak.to_list(a["particle_e"])[pe][pi]
    def returned(d):
        """The photon comes back from the calorimeter and is absorbed in the tracker with less energy (#176)."""
        d = set_value(d, "particle_end_in_tracker", 1, pe, pi)
        inside = int(np.flatnonzero(np.asarray(data.volumes["in_tracker"]) == 1)[0])   # ends in a tracker volume
        d = set_value(d, "particle_end_volume_idx", inside, pe, pi)
        d = set_value(d, "particle_end_material_idx", int(data.volumes["material_idx"][inside]), pe, pi)
        d = set_value(d, "particle_end_process_type", 2, pe, pi)       # electromagnetic,
        d = set_value(d, "particle_end_process_subtype", 12, pe, pi)   # photoelectric absorption
        return set_value(d, "particle_end_e", 0.3 * e_photon, pe, pi)
    def inwards(d):
        for axis in "xyz":
            d = ak.with_field(d, -d[f"particle_calo_p{axis}"], f"particle_calo_p{axis}")
        return d
    node_event = first("node_idx")
    def nodes_reordered(d):
        values = ak.to_list(d["node_idx"])
        values[node_event][0], values[node_event][1] = values[node_event][1], values[node_event][0]
        return ak.with_field(d, ak.Array(values), "node_idx")
    def graph_lost(d, event=1):
        """The whole truth graph of one event removed (#196)."""
        for key in [k for k in d.fields if k.startswith("node_")]:
            rows = ak.to_list(d[key])
            rows[event] = []
            d = ak.with_field(d, ak.Array(rows), key)
        rows = ak.to_list(d["particle_truth_node_idx"])
        rows[event] = [-1] * len(rows[event])
        return ak.with_field(d, ak.Array(rows), "particle_truth_node_idx")
    n_layers = validate.layer_count(validate.run_configuration(data.run_info), data.tree)
    assert n_layers == 6, n_layers
    n_mat = len(data.materials["material_idx"])
    outside = int(np.flatnonzero(np.asarray(data.volumes["in_tracker"]) == 0)[0])
    outside_material = int(data.volumes["material_idx"][outside])
    def shift_material(column):
        return lambda d: ak.with_field(d, (d[column] + 1) % n_mat, column)
    def vertex_outside_tracker(d):
        e = first("conv_vtx_volume_idx")
        return set_value(set_value(d, "conv_vtx_volume_idx", outside, e), "conv_vtx_material_idx", outside_material, e)
    primary_nucl = next(e for e, row in enumerate(ak.to_list(a["nucl_vtx_in_particle_idx"])) if row and row[0] >= 0)
    corruptions.update({
        "conv_vtx_material_idx not the volume's material (#170)": shift_material("conv_vtx_material_idx"),
        "nucl_vtx_material_idx not the volume's material (#170)": shift_material("nucl_vtx_material_idx"),
        "particle_end_material_idx not the volume's material (#170)": shift_material("particle_end_material_idx"),
        "conversion in a non-tracker volume (#170)": vertex_outside_tracker,
        "particle_end_in_tracker flipped (#170)": lambda d: ak.with_field(d, 1 - d["particle_end_in_tracker"],
                                                                          "particle_end_in_tracker"),
        "nucl_vtx_process_subtype 14 (#172)": lambda d: ak.with_field(d, 0 * d["nucl_vtx_process_subtype"] + 14,
                                                                     "nucl_vtx_process_subtype"),
        "conv_vtx_in_g4_track_id -1 (#172)": lambda d: ak.with_field(d, 0 * d["conv_vtx_in_g4_track_id"] - 1,
                                                                    "conv_vtx_in_g4_track_id"),
        "nucl_vtx_in_g4_track_id of another track (#172)": lambda d: set_value(
            d, "nucl_vtx_in_g4_track_id", ak.to_list(d["nucl_vtx_in_g4_track_id"])[primary_nucl][0] + 1000, primary_nucl),
        "particle_pt -1 (#187)": lambda d: set_value(d, "particle_pt", -1.0, first("particle_pt")),
        "NaN nucl_dau_px (#187)": lambda d: set_value(d, "nucl_dau_px", float("nan"), first("nucl_dau_px")),
        "NaN nucl_dau_pz (#187)": lambda d: set_value(d, "nucl_dau_pz", float("nan"), first("nucl_dau_pz")),
        "node_idx 99999 (#188)": lambda d: set_value(d, "node_idx", 99999, node_event),
        "node_idx reordered (#188)": nodes_reordered,
        "cell_layer = number of layers (#189)": lambda d: set_value(d, "cell_layer", n_layers, first("cell_layer")),
        "cell_to_cell_edge_start missing (#186)": lambda d: ak.without_field(d, "cell_to_cell_edge_start"),
        "track_to_cell_edge_start missing (#186)": lambda d: ak.without_field(d, "track_to_cell_edge_start"),
        "track_to_cell_edge_end missing (#186)": lambda d: ak.without_field(d, "track_to_cell_edge_end"),
        "particle_to_node_weight missing (#186)": lambda d: ak.without_field(d, "particle_to_node_weight"),
        "conversion with two positrons (#178)": leg_appended(+1),
        "calorimeter entry outside the barrel radius (#177)": legs_at(2 * r_max, 0.0),
        "calorimeter entry on the endcap plane at 2 r_max (#177)": legs_at(2 * r_max, z_max),
        "calorimeter entry on the barrel beyond z_max (#177)": legs_at(r_max, z_max + 100.0),
        "unscattered photon loses energy before the calorimeter (#176)": lambda d: set_value(d, "particle_calo_e", 0.5 * e_photon, pe, pi),
        "truth graph of one event lost (#196)": graph_lost,
        "momentum at the calorimeter of another energy (#345)": lambda d: ak.with_field(d, 0.5 * d["particle_calo_pz"], "particle_calo_pz"),
        "momentum at the calorimeter pointing inwards (#345)": lambda d: inwards(d),
        "momentum at the calorimeter NaN although reached (#345)": lambda d: set_value(d, "particle_calo_px", float("nan"), pe, pi),
        "momentum at the calorimeter although not reached (#345)": lambda d: set_value(d, "particle_calo_reached", 0, pe, pi),
    })
    # Energy at the calorimeter face of every table (#215, #345).
    for table in ("particle", "conv_el", "nucl_dau"):
        rows = [(e, i) for e, row in enumerate(ak.to_list(a[f"{table}_calo_reached"])) for i, v in enumerate(row) if v == 1]
        assert rows, f"sample has no {table} row that reached the calorimeter"
        for value in (-1.0, 0.0, -np.inf, np.inf, np.nan):
            corruptions[f"{table}_calo_e = {value} although reached (#215)"] = (
                lambda d, table=table, value=value, row=rows[0]: set_value(d, f"{table}_calo_e", value, *row))
    # Valid variations the validator must accept.
    controls = {
        "triplet e+ e- e- (#178)": leg_appended(-1),
        "cell_layer = last layer (#189)": lambda d: set_value(d, "cell_layer", n_layers - 1, first("cell_layer")),
        "calorimeter entry at the barrel/endcap corner (#177)": legs_at(r_max, z_max),
        "photon returning from the calorimeter (#176)": returned,
        "optional graph-edge pair absent together (#186)": lambda d: ak.without_field(
            ak.without_field(d, "cell_to_cell_edge_start"), "cell_to_cell_edge_end"),
    }
    for name, change in controls.items():
        valid = copy.copy(data)
        valid.a = change(a)
        valid.keys = list(valid.a.fields)
        result = validate.run_checks(valid)
        new = set(result.failures) - set(baseline.failures)
        assert not new, f"validator rejects a valid {name}: {sorted(new)}"
        print(f"PASS validator accepts {name}", flush=True)
    # The run configuration decides whether a graph is expected (#196).
    def with_config(change_config, change_arrays=None):
        broken = copy.copy(data)
        config = validate.run_configuration(data.run_info)
        change_config(config)
        broken.run_info = dict(data.run_info, config_json=np.array([json.dumps(config)], dtype=object))
        if change_arrays:
            broken.a = change_arrays(a)
            broken.keys = list(broken.a.fields)
        return set(validate.run_checks(broken).failures) - set(baseline.failures)
    disabled = lambda cfg: cfg.update(Save_truth_particle_graph=False)
    new = with_config(disabled)
    assert new, "validator missed: graph present although Save_truth_particle_graph is false (#196)"
    print(f"PASS validator detects graph present with recording disabled (#196): {sorted(new)[0]}", flush=True)
    def all_lost(d):
        for event in range(len(d)):
            d = graph_lost(d, event)
        return d
    new = with_config(disabled, all_lost)
    assert not new, f"validator rejects a valid run without graph: {sorted(new)}"
    print("PASS validator accepts no graph with recording disabled (#196)", flush=True)

    for name, corrupt in corruptions.items():
        broken = copy.copy(data)
        broken.a = corrupt(a)
        broken.keys = list(broken.a.fields)
        result = validate.run_checks(broken)
        new = set(result.failures) - set(baseline.failures)
        assert new, f"validator missed: {name}"
        print(f"PASS validator detects {name}: {sorted(new)[0]}", flush=True)
    # The #15 exemption applies only to high-granularity files: the same corruption
    # is a failure in Out_Tree (checked above) and a known defect in Low_Tree.
    broken = copy.copy(data)
    broken.a = corruptions["cell_topo_idx out of range"](a)
    broken.tree = "Low_Tree"
    result = validate.run_checks(broken)
    assert not set(result.failures) - set(baseline.failures) and any("#15" in k for k in result.known), \
        "cell_topo_idx exemption (#15) not limited to high-granularity files"
    print("PASS validator: #15 exemption applies only to high-granularity files", flush=True)
    broken = copy.copy(data)
    broken.volumes = dict(data.volumes, material_idx=np.where(np.arange(len(data.volumes["material_idx"])) == 0, 99999,
                                                             data.volumes["material_idx"]))
    assert set(validate.run_checks(broken).failures) - set(baseline.failures), "validator missed: Volumes.material_idx out of range"
    print("PASS validator detects Volumes.material_idx out of range", flush=True)

    # Issue #160: fingerprint format and missing columns.
    for field in ("geometry_fingerprint", "geometry_fingerprint_v1"):
        broken = copy.copy(data)
        broken.run_info = dict(data.run_info, **{field: np.array(["Z" * 32], dtype=object)})
        assert set(validate.run_checks(broken).failures) - set(baseline.failures), f"validator accepts {field} 'Z' * 32"
        print(f"PASS validator rejects {field} of 32 'Z' (#160)", flush=True)

    # --- Missing columns, configuration text, truth graph, High_Tree ------------
    def new_failures(arrays, **run_info):
        changed = dataclasses.replace(data, a=arrays, keys=list(arrays.fields), run_info={**data.run_info, **run_info})
        with contextlib.redirect_stdout(io.StringIO()):
            return set(validate.run_checks(changed).failures) - set(baseline.failures)
    check_json(validate)
    check_columns(validate, data, new_failures)
    check_limits(validate, data, new_failures)
    check_graph(validate, data, new_failures)
    check_tracks(validate, data, new_failures)
    check_accepted_tracks(validate, data)
    check_modes(validate, output)
    check_rows(validate, data, new_failures)
    check_fingerprint(validate, compare, data, sample)
    check_damaged_columns(validate, data, new_failures)
    check_comparator(validate, compare, sample)
    check_supercluster_table(validate, data)
    check_high_granularity(validate, high_sample)

    # --- Comparator ------------------------------------------------------------
    reference = compare.load(str(sample), "Out_Tree")
    assert compare.compare(reference, compare.load(str(sample), "Out_Tree"), set()) == [], "file differs from itself"
    print("PASS comparator: identical to itself", flush=True)

    def candidate(change_arrays=None, change_run_level=None):
        new = compare.load(str(sample), "Out_Tree")
        if change_arrays:
            new.arrays = change_arrays(new.arrays)
        if change_run_level:
            change_run_level(new.run_level)
        return new

    edge_event = first("node_edge_start")
    cases = {
        "missing branch": (lambda d: d[[f for f in d.fields if f != "cell_conv_el_idx"]], None, True),
        "all particle_* missing": (lambda d: d[[f for f in d.fields if not f.startswith("particle_")]], None, True),
        "changed Volumes.material_idx": (None, lambda r: r["Volumes"].__setitem__("material_idx", r["Volumes"]["material_idx"][::-1].copy()), True),
        "changed RunInfo.run_seed": (None, lambda r: r["RunInfo"].__setitem__("run_seed", r["RunInfo"]["run_seed"] + 1), True),
        "duplicated truth-graph edge": (lambda d: ak.with_field(ak.with_field(
            d, ak.Array([v + v[:1] if i == edge_event else v for i, v in enumerate(ak.to_list(d["node_edge_start"]))]), "node_edge_start"),
            ak.Array([v + v[:1] if i == edge_event else v for i, v in enumerate(ak.to_list(d["node_edge_end"]))]), "node_edge_end"), None, True),
        "truth-graph edge -1": (lambda d: set_value(d, "node_edge_end", -1, edge_event), None, True),
        "unequal truth-graph edge lengths": (lambda d: ak.with_field(
            d, ak.Array([v + v[:1] if i == edge_event else v for i, v in enumerate(ak.to_list(d["node_edge_start"]))]), "node_edge_start"),
            None, True),
        "extra Materials column": (None, lambda r: r["Materials"].__setitem__("extra", r["Materials"]["x0_mm"].copy()), True),
        "Volumes column type": (None, lambda r: r["Volumes"].__setitem__("material_idx", r["Volumes"]["material_idx"].astype(np.float64)), True),
        "RunInfo field type": (None, lambda r: r["RunInfo"].__setitem__("run_seed", r["RunInfo"]["run_seed"].astype(np.float64)), True),
        "branch type changed": (lambda d: ak.with_field(d, ak.values_astype(d["cell_layer"], np.float64), "cell_layer"), None, True),
        "new branch only": (lambda d: ak.with_field(d, d["cell_e"], "cell_e_copy"), None, False),
        "provenance only (host)": (None, lambda r: r["RunInfo"].__setitem__("host", np.array(["elsewhere"], dtype=object)), False),
    }
    for name, (arrays_change, run_level_change, expect_difference) in cases.items():
        failures = compare.compare(reference, candidate(arrays_change, run_level_change), set())
        assert bool(failures) == expect_difference, f"comparator {'missed' if expect_difference else 'falsely reported'}: {name} ({failures})"
        print(f"PASS comparator {'detects' if expect_difference else 'accepts'} {name}", flush=True)

    # Issue #159: endpoints, edge types and attributes, RunInfo rows.
    def shifted(branch):
        # Same type as stored, so that only the values differ.
        return lambda d: ak.with_field(d, ak.values_astype(d[branch] + 999, compare.leaf_dtype(d[branch])), branch)

    def reordered(d, fields=("node_edge_start", "node_edge_end")):
        for f in fields:
            d = ak.with_field(d, d[f][:, ::-1], f)
        return d

    def weighted(d, offset=0.0):
        return ak.with_field(d, ak.values_astype(d["node_edge_start"], np.float32) * 0.5 + offset, "node_edge_weight")

    def two_rows(r, second_config=None):
        for k, v in list(r["RunInfo"].items()):
            r["RunInfo"][k] = np.repeat(v, 2)
        if second_config is not None:
            r["RunInfo"]["config_json"][1] = second_config

    weighted_reference = compare.load(str(sample), "Out_Tree")
    weighted_reference.arrays = weighted(weighted_reference.arrays)
    two_row_reference = compare.load(str(sample), "Out_Tree")
    two_rows(two_row_reference.run_level)
    edge_cases = {
        "end changed, start ignored": (reference, shifted("node_edge_end"), None, {"node_edge_start"}, True),
        "start changed, end ignored": (reference, shifted("node_edge_start"), None, {"node_edge_end"}, True),
        "end changed, both endpoints ignored": (reference, shifted("node_edge_end"), None,
                                                {"node_edge_start", "node_edge_end"}, False),
        "node_edge_start as float32": (reference, lambda d: ak.with_field(
            d, ak.values_astype(d["node_edge_start"], np.float32), "node_edge_start"), None, set(), True),
        "edges reordered": (reference, reordered, None, set(), False),
        "edges with attribute reordered": (weighted_reference, lambda d: reordered(
            weighted(d), ("node_edge_start", "node_edge_end", "node_edge_weight")), None, set(), False),
        "edge attribute changed": (weighted_reference, lambda d: weighted(d, 1.0), None, set(), True),
        "two equal RunInfo rows": (two_row_reference, None, two_rows, set(), False),
        "second RunInfo config_json differs": (two_row_reference, None, lambda r: two_rows(r, "{}"), set(), True),
        "RunInfo rows 2 vs 1": (two_row_reference, None, None, set(), True),
    }
    for name, (ref, arrays_change, run_level_change, ignore, expect_difference) in edge_cases.items():
        failures = compare.compare(ref, candidate(arrays_change, run_level_change), ignore)
        assert bool(failures) == expect_difference, \
            f"comparator {'missed' if expect_difference else 'falsely reported'}: {name} ({failures})"
        print(f"PASS comparator {'detects' if expect_difference else 'accepts'} {name} (#159)", flush=True)

    # --- Schema-1 mapping with invalid links (#184) -------------------------------
    # One event: primary photon 0 converted; its two legs are conv_el rows 0 and
    # 1 in both schemas. Cell 1 belongs to leg 0, cell 0 to no leg.
    old_ref = {"primary_photon_" + k: [[1]] for k in compare.LEGACY_PHOTON_MAP}
    old_ref.update(primary_photon_particle_idx=[[0]], primary_photon_converted=[[1]],
                   primary_photon_termination_process_type=[[2]], primary_photon_termination_process_subtype=[[14]],
                   conv_el_primary_photon_idx=[[0, 0]], cell_conv_el_idx=[[-1, 0]],
                   **{"conv_el_prod_" + x: [[1, 1]] for x in "xyz"}, **{"conv_el_" + x: [[1, -1]] for x in ("q", "px", "py", "pz")})
    new_ref = {v: [[1]] for v in compare.LEGACY_PHOTON_MAP.values()}
    new_ref.update(particle_end_process_type=[[2]], particle_end_process_subtype=[[14]], conv_vtx_in_particle_idx=[[0]],
                   conv_el_vtx_idx=[[0, 0]], cell_conv_el_idx=[[-1, 0]],
                   **{"conv_vtx_" + x: [[1]] for x in "xyz"}, **{"conv_el_" + x: [[1, -1]] for x in ("q", "px", "py", "pz")})
    # Valid: a secondary-photon conversion (no primary) adds leg row 2, which
    # takes over the unattributed cell 0.
    secondary = dict(conv_vtx_in_particle_idx=[[0, -1]], conv_el_vtx_idx=[[0, 0, 1]], cell_conv_el_idx=[[2, 0]],
                     **{"conv_vtx_" + x: [[1, 1]] for x in "xyz"}, **{"conv_el_" + x: [[1, -1, 1]] for x in ("q", "px", "py", "pz")})
    legacy_cases = {
        "valid schema-1 mapping": ({}, {}, []),
        "valid secondary-photon leg": ({}, secondary, []),
        "negative conv_el_vtx_idx": ({}, {"conv_el_vtx_idx": [[-1, 0]]}, ["invalid link: conv_el_vtx_idx (candidate)"]),
        "conv_el_vtx_idx out of range": ({}, {"conv_el_vtx_idx": [[9, 0]]}, ["invalid link: conv_el_vtx_idx (candidate)"]),
        "conv_vtx_in_particle_idx -2": ({}, {"conv_vtx_in_particle_idx": [[-2]]}, ["invalid link: conv_vtx_in_particle_idx (candidate)"]),
        "cell_conv_el_idx -2 (candidate)": ({}, {"cell_conv_el_idx": [[-2, 0]]}, ["invalid link: cell_conv_el_idx (candidate)"]),
        "cell_conv_el_idx 5 (reference)": ({"cell_conv_el_idx": [[-1, 5]]}, {}, ["invalid link: cell_conv_el_idx (reference)"]),
        "primary_photon_particle_idx -1": ({"primary_photon_particle_idx": [[-1]]}, {}, ["invalid link: primary_photon_particle_idx (reference)"]),
    }
    # Link types, row counts, the identity of the photon and ignored links (#275, #312).
    empty = ak.Array([[0]])[:, :0]
    muon, photon = {"particle_pdgid": [[13]]}, {"particle_pdgid": [[22]]}
    legacy_cases.update({
        "fractional photon link": ({"primary_photon_particle_idx": [[0.5]]}, {}, ["invalid link: primary_photon_particle_idx (reference)"]),
        "conv_el_vtx_idx stored as float": ({}, {"conv_el_vtx_idx": [[0.0, 0.0]]}, ["invalid link: conv_el_vtx_idx (candidate)"]),
        "cell_conv_el_idx stored as float": ({}, {"cell_conv_el_idx": [[-1.0, 0.0]]}, ["invalid link: cell_conv_el_idx (candidate)"]),
        "short particle_e": ({}, {**photon, "particle_e": empty}, ["row count: particle_e (candidate)"]),
        "short conv_vtx_x": ({}, {"conv_vtx_x": empty}, ["row count: conv_vtx_x (candidate)"]),
        "short primary_photon_energy": ({"primary_photon_energy": empty}, {}, ["row count: primary_photon_energy (reference)"]),
        "short conv_el_vtx_idx": ({}, {"conv_el_vtx_idx": [[0]]}, ["row count: conv_el_vtx_idx (candidate)"]),
        "primary photon is a photon": (photon, photon, []),
        "primary photon is a muon": (muon, muon, ["primary_photon_particle_idx: not a photon"]),
        "short conv_vtx_x and a muon": (muon, {**muon, "conv_vtx_x": empty},
                                        ["primary_photon_particle_idx: not a photon", "row count: conv_vtx_x (candidate)"]),
        "invalid cell_conv_el_idx, ignored": ({}, {"cell_conv_el_idx": [[8, 0]]}, [], ["cell_conv_el_idx"]),
        "invalid cell_conv_el_idx, not ignored": ({}, {"cell_conv_el_idx": [[8, 0]]}, ["invalid link: cell_conv_el_idx (candidate)"]),
        "muon, link ignored": (muon, muon, [], ["primary_photon_particle_idx"]),
        "invalid photon link, ignored": ({"primary_photon_particle_idx": [[7]]}, {}, [], ["primary_photon_particle_idx"]),
        # The legs still need conv_el_vtx_idx if only the cells are ignored.
        "invalid leg link, cells ignored": ({}, {"conv_el_vtx_idx": [[9, 0]]}, ["invalid link: conv_el_vtx_idx (candidate)"], ["cell_conv_el_idx"]),
        "invalid leg link, ignored": ({}, {"conv_el_vtx_idx": [[9, 0]]}, [], ["conv_el_vtx_idx"]),
        "graph and final-state links": (dict(photon, node_pdg_id=[[22, 22]], node_idx=[[0, 1]], node_final_state_idx=[[-1, 0]], node_edge_start=[[3]], node_edge_end=[[4]]),
                                        dict(photon, node_pdg_id=[[22, 22]], node_idx=[[0, 1]], node_final_state_idx=[[-1, 9]], node_edge_start=[[0]], node_edge_end=[[1]]),
                                        ["node_edge_*", "invalid link: node_final_state_idx (candidate)"]),
        "short node_idx": (dict(photon, node_pdg_id=[[22, 22]], node_isfinal=[[0, 1]], node_idx=[[0, 1]], node_edge_start=[[0]], node_edge_end=[[1]]),
                           dict(photon, node_pdg_id=[[22, 22]], node_isfinal=[[0, 1]], node_idx=[[0]], node_edge_start=[[0]], node_edge_end=[[1]]),
                           ["node_idx", "row count: node_idx (candidate)"]),
    })
    # Schema 1 numbers the endpoints by node_idx: without it the edges are not compared, whatever it holds.
    graph = dict(photon, node_pdg_id=[[22, 22]], node_isfinal=[[0, 1]], node_idx=[[0, 1]], node_edge_start=[[0]], node_edge_end=[[1]])
    absent = {k: v for k, v in graph.items() if k != "node_idx"}
    for name, changed in (("same", graph), ("reordered", {**graph, "node_idx": [[1, 0]]}), ("shortened", {**graph, "node_idx": [[0]]}),
                          ("absent", absent), ("scalar", {**graph, "node_idx": [2]})):
        legacy_cases[f"{name} node_idx, ignored"] = (graph, changed, [], ["node_idx"])
    legacy_cases.update({
        "same node_idx": (graph, graph, []),
        "reordered node_idx": (graph, {**graph, "node_idx": [[1, 0]]}, ["node_idx", "node_edge_*"]),
        "absent node_idx": (graph, absent, ["missing: node_idx"]),
        "invalid endpoint, node_idx ignored": (graph, {**graph, "node_edge_end": [[5]]}, ["node_edge_*"], ["node_idx"]),
        "scalar conv_el_vtx_idx": ({}, {"conv_el_vtx_idx": [0]}, ["shape: conv_el_vtx_idx (candidate)"]),
        "scalar photon link": ({"primary_photon_particle_idx": [0]}, {}, ["shape: primary_photon_particle_idx (reference)"]),
        "nested particle_e": ({}, {"particle_e": [[[1]]]}, ["shape: particle_e (candidate)"]),
        "empty float cell_conv_el_idx": ({"cell_conv_el_idx": ak.Array([[0]])[:, :0]}, {"cell_conv_el_idx": ak.values_astype(ak.Array([[0]])[:, :0], np.float32)},
                                         ["invalid link: cell_conv_el_idx (candidate)"]),
        "empty cell_conv_el_idx": ({"cell_conv_el_idx": ak.Array([[0]])[:, :0]}, {"cell_conv_el_idx": ak.Array([[0]])[:, :0]}, []),
    })
    for name, (ref_change, new_change, expected, *ignored) in legacy_cases.items():
        try:
            failures = compare.compare(compare.Output("ref", ak.Array({**old_ref, **ref_change}), {}),
                                       compare.Output("new", ak.Array({**new_ref, **new_change}), {}), set(*ignored))
        except Exception as error:
            raise AssertionError(f"comparator raised on {name}: {type(error).__name__}: {error}") from error
        assert failures == expected, f"comparator on {name}: {failures}, expected {expected}"
        print(f"PASS comparator schema-1 mapping, {name}: {failures or 'no difference'}", flush=True)


if __name__ == "__main__":
    main()

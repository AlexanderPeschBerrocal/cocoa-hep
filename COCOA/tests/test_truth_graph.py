"""Full-executable regressions for the generator truth graph (node_*, issue #57).

Run in the COCOA runtime: python COCOA/tests/test_truth_graph.py EXECUTABLE
Requires uproot, awkward and numpy. Retains artifacts in a temporary directory.

Hand-written HepMC events: p p -> pi+ pi0 K0S at a collision point, with
pi0 -> gamma gamma (displaced by 1e-4 mm) and K0S -> pi+ pi- (at r = 50 mm),
followed by an event with a single photon that has no parents.

The collision is written twice: once with the beams as incoming particles
without a production vertex (as without beam spot), once with the beams
leaving a separate vertex at the smeared collision point (as Pythia writes
them with Beams:allowVertexSpread). Checks:
- both give the same graph: 9 nodes (beams as roots) and 10 edges, and every
  particle_* row has a node;
- so does the second form with generator history upstream of the beams (two
  status-2 protons entering the beams' vertex): the history is not part of
  the graph and no edge ends at a beam (issue #197: 11 nodes, and 4 edges
  into the beams);
- if a zero-flight particle also leads from the status-2 protons around the
  beams to the collision, the protons are roots with edges to its products
  (issue #301: two nodes without edges); also if a kaon that flies lies between
  such a proton and the beams, so that comparing its daughters meets the beams;
- beams with status 2 instead of 4 give the same graph, and the validator
  rejects an edge into them, and into a parentless particle with a production
  vertex, for which it needs node_is_root (issue #301);
- the photon without parents is a node of its own, without edges;
- beam nodes have node_eta = NaN (not +-inf);
- with Save_truth_particle_graph = false the node_* branches are empty,
  particle_truth_node_idx is -1 and the particle_* rows are unchanged;
- util/validate_output.py passes.
"""

import contextlib
import copy
import dataclasses
import io
import json
import math
from pathlib import Path
import resource
import subprocess
import sys
import tempfile

import awkward as ak
import numpy as np
import uproot

# uproot's default file source can stall in LCG_109 (#259); read local files directly.
LOCAL = uproot.source.file.MultithreadedFileSource

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "util"))
import validate_output

MASS = {2212: 938.272088, 211: 139.57039, -211: 139.57039, 111: 134.9768, 310: 497.611, 22: 0.0}
VERTEX = (0.012, -0.020, 31.0)  # smeared collision point (mm)


def particle(barcode, pdg, momentum, status, end_vertex=0):
    px, py, pz = momentum
    mass = MASS[pdg]
    energy = math.sqrt(px * px + py * py + pz * pz + mass * mass)
    return f"P {barcode} {pdg} {px:.10e} {py:.10e} {pz:.10e} {energy:.10e} {mass} {status} 0 0 {end_vertex} 0\n"


def write_hepmc(path, beams_with_vertex, upstream=False, bypass=False, beam_status=4):
    x, y, z = VERTEX
    kaon = (300.0, 400.0, 200.0)
    r_decay = 50.0 / math.hypot(kaon[0], kaon[1])  # K0S decays at r = 50 mm
    kx, ky, kz = (x + kaon[0] * r_decay, y + kaon[1] * r_decay, z + kaon[2] * r_decay)
    beams = [particle(1, 2212, (0.0, 0.0, 7.0e6), beam_status, -1), particle(2, 2212, (0.0, 0.0, -7.0e6), beam_status, -1)]
    collision_out = [particle(3, 211, (800.0, -300.0, 500.0), 1),
                     particle(4, 111, (-600.0, 900.0, -400.0), 2, -2),
                     particle(5, 310, kaon, 2, -3)]
    with open(path, "w") as f:
        f.write("HepMC::Version 2.06.11\nHepMC::IO_GenEvent-START_EVENT_LISTING\n")
        n_vertices = 4 if beams_with_vertex else 3
        f.write(f"E 0 -1 -1.0 -1.0 -1.0 0 0 {n_vertices} 1 2 0 0\nU MEV MM\n")
        if beams_with_vertex and upstream:
            history = [particle(101, 2212, (0.0, 0.0, 7.0e6), 2, -4), particle(102, 2212, (0.0, 0.0, -7.0e6), 2, -4)]
            around = [particle(103, 22, (10.0, 0.0, 0.0), 2, -1)] if bypass else []
            f.write(f"V -4 0 {x} {y} {z} 0 2 {2 + len(around)} 0\n" + "".join(history + beams + around))
            f.write(f"V -1 0 {x} {y} {z} 0 0 3 0\n" + "".join(collision_out))
        elif beams_with_vertex:
            f.write(f"V -4 0 {x} {y} {z} 0 0 2 0\n" + "".join(beams))
            f.write(f"V -1 0 {x} {y} {z} 0 0 3 0\n" + "".join(collision_out))
        else:
            f.write(f"V -1 0 {x} {y} {z} 0 2 3 0\n" + "".join(beams) + "".join(collision_out))
        f.write(f"V -2 0 {x} {y} {z + 1e-4} 1e-4 0 2 0\n"
                + particle(6, 22, (-200.0, 500.0, -100.0), 1) + particle(7, 22, (-400.0, 400.0, -300.0), 1))
        f.write(f"V -3 0 {kx} {ky} {kz} 60 0 2 0\n"
                + particle(8, 211, (100.0, 300.0, 100.0), 1) + particle(9, -211, (200.0, 100.0, 100.0), 1))
        f.write("E 1 -1 -1.0 -1.0 -1.0 0 0 1 0 0 0 0\nU MEV MM\nV -1 0 0 0 0 0 0 1 0\n"
                + particle(10001, 22, (3000.0, 4000.0, 1000.0), 1))
        f.write("HepMC::IO_GenEvent-END_EVENT_LISTING\n")


def write_kaon_before_beams(path):
    """p -> K0S (flies 1 mm) + photon (zero flight); K0S -> two beams + pi-; beams + photon -> pi+ pi- (#301)."""
    with open(path, "w") as f:
        f.write("HepMC::Version 2.06.11\nHepMC::IO_GenEvent-START_EVENT_LISTING\nE 0 -1 -1.0 -1.0 -1.0 0 0 3 0 0 0 0\nU MEV MM\n"
                + "V -1 0 0 0 0 0 1 2 0\n" + particle(101, 2212, (0.0, 0.0, 7.0e6), 2, -1)
                + particle(102, 310, (300.0, 0.0, 0.0), 2, -2) + particle(103, 22, (10.0, 0.0, 0.0), 2, -3)
                + "V -2 0 1 0 0 1 0 3 0\n" + particle(1, 2212, (0.0, 0.0, 7.0e6), 4, -3)
                + particle(2, 2212, (0.0, 0.0, -7.0e6), 4, -3) + particle(3, -211, (0.0, 900.0, 0.0), 1)
                + "V -3 0 0 0 0 0 0 2 0\n" + particle(4, 211, (800.0, 0.0, 0.0), 1) + particle(5, -211, (-700.0, 0.0, 0.0), 1)
                + "E 1 -1 -1.0 -1.0 -1.0 0 0 1 0 0 0 0\nU MEV MM\nV -1 0 0 0 0 0 0 1 0\n"
                + particle(10001, 22, (3000.0, 4000.0, 1000.0), 1) + "HepMC::IO_GenEvent-END_EVENT_LISTING\n")


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-truth-graph-"))
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))

    base = json.loads((cocoa / "config/config_minbias.json").read_text())
    for system in ("ECAL", "HCAL"):
        base["Geometry_definition"]["Detector_granularity"]["Number_of_pixels_" + system] = [8, 8, 8]
    base["Fiducial_cuts"]["pt_min_gev"] = 0.0
    base["Fiducial_cuts"]["eta_max"] = 4.0

    def run(name, beams_with_vertex=None, save_graph=True, write=write_hepmc, **event):
        folder = output / name
        folder.mkdir()
        for asset in ("tracking_configuration", "pflow_configuration", "macro"):
            (folder / asset).symlink_to(cocoa / asset, target_is_directory=True)
        hepmc = folder / "events.hmc"
        write(hepmc, **event) if beams_with_vertex is None else write(hepmc, beams_with_vertex, **event)
        config = copy.deepcopy(base)
        config["Output_file_path"] = str(folder / "unused.root")
        config["Save_truth_particle_graph"] = save_graph
        (folder / "config.json").write_text(json.dumps(config))
        macro = folder / "input.mac"
        macro.write_text(f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {hepmc}\n/run/beamOn 2\n")
        command = [str(executable), "-c", str(folder / "config.json"), "-m", str(macro),
                   "-s", "5", "-o", str(folder / "events.root")]
        with (folder / "run.log").open("w") as log:
            result = subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT, timeout=600)
        assert result.returncode == 0, f"{name}: exit {result.returncode}; see {folder}"
        with (folder / "validation.log").open("w") as log:
            subprocess.run([sys.executable, str(cocoa / "util/validate_output.py"), str(folder / "events.root")],
                           stdout=log, stderr=subprocess.STDOUT, check=True, timeout=300)
        print(f"PASS {name}: output validated", flush=True)
        with uproot.open(folder / "events.root", handler=LOCAL) as f:
            return f["Out_Tree"].arrays(library="ak")

    def graph(a, event):
        pdg = ak.to_list(a["node_pdg_id"][event])
        edges = sorted((pdg[s], pdg[e]) for s, e in zip(ak.to_list(a["node_edge_start"][event]),
                                                        ak.to_list(a["node_edge_end"][event])))
        return sorted(pdg), edges

    incoming = run("beams_incoming", beams_with_vertex=False)
    smeared = run("beams_with_vertex", beams_with_vertex=True)
    history = run("beams_with_upstream_history", beams_with_vertex=True, upstream=True)
    expected_edges = sorted([(2212, 211), (2212, 111), (2212, 310)] * 2 + [(111, 22)] * 2 + [(310, 211), (310, -211)])
    for name, a in (("beams_incoming", incoming), ("beams_with_vertex", smeared), ("beams_with_upstream_history", history)):
        nodes, edges = graph(a, 0)
        is_beam = ak.to_list(a["node_isfinal"][0] == 4)
        into_beams = [e for e in ak.to_list(a["node_edge_end"][0]) if is_beam[e]]
        assert not into_beams, (name, "edges into beams", into_beams)
        assert nodes == sorted([2212, 2212, 211, 111, 310, 22, 22, 211, -211]), (name, nodes)
        assert edges == expected_edges, (name, edges)
        assert ak.all(a["particle_truth_node_idx"] >= 0), (name, a["particle_truth_node_idx"])
        assert sorted(ak.to_list(a["particle_pdgid"][0])) == [-211, 22, 22, 211, 211], (name, a["particle_pdgid"][0])
        beam = a["node_isfinal"][0] == 4
        assert ak.sum(beam) == 2 and ak.all(np.isnan(a["node_eta"][0][beam])), (name, a["node_eta"][0])
        # The photon without parents: one node, no edge, linked to its particle.
        assert ak.to_list(a["node_pdg_id"][1]) == [22] and len(a["node_edge_start"][1]) == 0, name
        assert ak.to_list(a["particle_truth_node_idx"][1]) == [0], name
    beam_prod = smeared["node_prodz"][0][smeared["node_isfinal"][0] == 4]
    assert np.allclose(ak.to_numpy(beam_prod), VERTEX[2]), beam_prod
    assert ak.all(np.isnan(incoming["node_prodz"][0][incoming["node_isfinal"][0] == 4]))
    print("PASS graph: beams are roots with and without a production vertex and with upstream history; "
          "9 nodes, 10 edges, no edge into a beam; isolated photon is a node; beam eta NaN", flush=True)

    # A path around the beams (#301).
    bypass = run("beams_bypassed", beams_with_vertex=True, upstream=True, bypass=True)
    pdg, status, is_root, start, end = (ak.to_list(bypass[f"node_{k}"][0]) for k in ("pdg_id", "isfinal", "is_root", "edge_start", "edge_end"))
    protons = {s: [i for i in range(len(pdg)) if pdg[i] == 2212 and status[i] == s] for s in (2, 4)}
    assert len(pdg) == 11 and len(protons[2]) == len(protons[4]) == 2, (pdg, status)
    assert [i for i, r in enumerate(is_root) if r] == sorted(protons[2] + protons[4]), is_root
    for i in protons[2] + protons[4]:
        assert sorted(pdg[e] for s, e in zip(start, end) if s == i) == [111, 211, 310], (i, start, end)
    assert sorted(set(end)) == [i for i in range(11) if not is_root[i]], (end, is_root)
    assert graph(bypass, 0)[1] == sorted(expected_edges + [(2212, 211), (2212, 111), (2212, 310)] * 2), graph(bypass, 0)
    assert graph(bypass, 1) == ([22], []), graph(bypass, 1)
    print("PASS path around the beams: upstream protons are roots with edges to the collision products (#301)", flush=True)

    kaon = run("kaon_before_beams", write=write_kaon_before_beams)
    label = [f"{p}/{round(t)}" if abs(p) == 211 else f"{p}/status {s}"
             for p, t, s in zip(*(ak.to_list(kaon[f"node_{k}"][0]) for k in ("pdg_id", "pt", "isfinal")))]
    edges = sorted((label[s], label[e]) for s, e in zip(ak.to_list(kaon["node_edge_start"][0]), ak.to_list(kaon["node_edge_end"][0])))
    products = ("211/800", "-211/700")
    assert edges == sorted([("2212/status 2", "310/status 2"), ("310/status 2", "-211/900")]
                           + [("2212/status 2", p) for p in products] + [("2212/status 4", p) for p in products] * 2), edges
    print("PASS kaon before the beams: ancestry is not followed through a beam (#301)", flush=True)

    status_2 = run("beams_status_2", beams_with_vertex=False, beam_status=2)
    assert graph(status_2, 0) == graph(incoming, 0), graph(status_2, 0)

    def failures(name, edge=None, drop=()):
        data = validate_output.load(str(output / name / "events.root"))
        arrays = data.a[[k for k in data.a.fields if k not in drop]]
        for column, node in zip(("node_edge_start", "node_edge_end"), edge or ()):
            rows = ak.to_list(arrays[column])
            rows[0].append(node)
            arrays = ak.with_field(arrays, ak.Array(rows), column)
        with contextlib.redirect_stdout(io.StringIO()):
            return validate_output.run_checks(dataclasses.replace(data, a=arrays, keys=list(arrays.fields))).failures

    into_root = "no truth-graph edge ends at a beam or another particle without parents (first at event 0, row "
    old = ("node_is_root",)
    for name, a in (("beams_incoming", incoming), ("beams_status_2", status_2)):
        first, second = (i for i, p in enumerate(ak.to_list(a["node_pdg_id"][0])) if p == 2212)
        for drop in ((), old):
            assert failures(name, drop=drop) == [], name
            found = failures(name, (first, second), drop)
            assert found == [f"{into_root}{len(a['node_edge_end'][0])})"], (name, drop, found)
    # Beams with a production vertex but without parents or status 4.
    vertex_only = run("beams_status_2_with_vertex", beams_with_vertex=True, beam_status=2)
    first, second = (i for i, p in enumerate(ak.to_list(vertex_only["node_pdg_id"][0])) if p == 2212)
    found = failures("beams_status_2_with_vertex", (first, second))
    assert found == [f"{into_root}{len(vertex_only['node_edge_end'][0])})"], found
    assert failures("beams_status_2_with_vertex", (first, second), old) == []   # not visible in older files
    print("PASS validator: rejects an edge into a parentless particle of any status (#301)", flush=True)

    disabled = run("graph_disabled", beams_with_vertex=True, save_graph=False)
    assert ak.sum(ak.num(disabled["node_pdg_id"])) == 0 and ak.sum(ak.num(disabled["node_edge_start"])) == 0
    assert ak.all(disabled["particle_truth_node_idx"] == -1)
    for column in ("particle_pdgid", "particle_e", "particle_prod_z"):
        assert ak.to_list(disabled[column]) == ak.to_list(smeared[column]), column
    print("PASS Save_truth_particle_graph=false: empty graph, particle_* unchanged", flush=True)
    print("PASS: truth graph", flush=True)


if __name__ == "__main__":
    main()

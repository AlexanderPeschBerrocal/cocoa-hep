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
- the photon without parents is a node of its own, without edges;
- beam nodes have node_eta = NaN (not +-inf);
- with Save_truth_particle_graph = false the node_* branches are empty,
  particle_truth_node_idx is -1 and the particle_* rows are unchanged;
- util/validate_output.py passes.
"""

import copy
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

MASS = {2212: 938.272088, 211: 139.57039, -211: 139.57039, 111: 134.9768, 310: 497.611, 22: 0.0}
VERTEX = (0.012, -0.020, 31.0)  # smeared collision point (mm)


def particle(barcode, pdg, momentum, status, end_vertex=0):
    px, py, pz = momentum
    mass = MASS[pdg]
    energy = math.sqrt(px * px + py * py + pz * pz + mass * mass)
    return f"P {barcode} {pdg} {px:.10e} {py:.10e} {pz:.10e} {energy:.10e} {mass} {status} 0 0 {end_vertex} 0\n"


def write_hepmc(path, beams_with_vertex, upstream=False):
    x, y, z = VERTEX
    kaon = (300.0, 400.0, 200.0)
    r_decay = 50.0 / math.hypot(kaon[0], kaon[1])  # K0S decays at r = 50 mm
    kx, ky, kz = (x + kaon[0] * r_decay, y + kaon[1] * r_decay, z + kaon[2] * r_decay)
    beams = [particle(1, 2212, (0.0, 0.0, 7.0e6), 4, -1), particle(2, 2212, (0.0, 0.0, -7.0e6), 4, -1)]
    collision_out = [particle(3, 211, (800.0, -300.0, 500.0), 1),
                     particle(4, 111, (-600.0, 900.0, -400.0), 2, -2),
                     particle(5, 310, kaon, 2, -3)]
    with open(path, "w") as f:
        f.write("HepMC::Version 2.06.11\nHepMC::IO_GenEvent-START_EVENT_LISTING\n")
        n_vertices = 4 if beams_with_vertex else 3
        f.write(f"E 0 -1 -1.0 -1.0 -1.0 0 0 {n_vertices} 1 2 0 0\nU MEV MM\n")
        if beams_with_vertex and upstream:
            history = [particle(101, 2212, (0.0, 0.0, 7.0e6), 2, -4), particle(102, 2212, (0.0, 0.0, -7.0e6), 2, -4)]
            f.write(f"V -4 0 {x} {y} {z} 0 2 2 0\n" + "".join(history) + "".join(beams))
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

    def run(name, beams_with_vertex, save_graph=True, upstream=False):
        folder = output / name
        folder.mkdir()
        for asset in ("tracking_configuration", "pflow_configuration", "macro"):
            (folder / asset).symlink_to(cocoa / asset, target_is_directory=True)
        hepmc = folder / "events.hmc"
        write_hepmc(hepmc, beams_with_vertex, upstream)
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

    disabled = run("graph_disabled", beams_with_vertex=True, save_graph=False)
    assert ak.sum(ak.num(disabled["node_pdg_id"])) == 0 and ak.sum(ak.num(disabled["node_edge_start"])) == 0
    assert ak.all(disabled["particle_truth_node_idx"] == -1)
    for column in ("particle_pdgid", "particle_e", "particle_prod_z"):
        assert ak.to_list(disabled[column]) == ak.to_list(smeared[column]), column
    print("PASS Save_truth_particle_graph=false: empty graph, particle_* unchanged", flush=True)
    print("PASS: truth graph", flush=True)


if __name__ == "__main__":
    main()

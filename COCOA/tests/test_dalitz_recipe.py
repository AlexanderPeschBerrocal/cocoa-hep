"""Full-executable regression for the documented Dalitz selection (issue #217).

Run in the COCOA runtime: python COCOA/tests/test_dalitz_recipe.py EXECUTABLE
Requires uproot, awkward and numpy. Retains artifacts in a temporary directory.

The test takes the dalitz_candidates code block from docs/output_schema.md
("Common selections") and runs it on hand-written HepMC events, so the
documented recipe itself is tested. Each event has two beam protons and one or
two pi0 that fly 1e-4 mm before they decay:

- single Dalitz decay pi0 -> gamma e+ e-: one candidate;
- the same with the photon outside the acceptance (|eta| > eta_max): one
  candidate, the photon has no node;
- two pi0 with a Dalitz decay each: two candidates, each with its own legs;
- double Dalitz decay pi0 -> e+ e- e+ e- with the children in the orders
  e+ e- e+ e- and e- e- e+ e+: no candidate, the pi0 is in skipped;
- pi0 -> gamma gamma: neither a candidate nor skipped.

Every lepton has a distinct momentum, so the test checks that a candidate's
particle_* rows are the e+ and e- of that decay and not legs of another one.
"""

import collections
import copy
import json
import math
from pathlib import Path
import re
import resource
import subprocess
import sys
import tempfile
import textwrap

import awkward as ak
import numpy as np
import uproot

# uproot's default file source can stall in LCG_109 (#259); read local files directly.
LOCAL = uproot.source.file.MultithreadedFileSource

MASS = {2212: 938.272088, 111: 134.9768, 22: 0.0, 11: 0.51099895, -11: 0.51099895}
VERTEX = (0.0, 0.0, 0.0)
DISPLACEMENT = 1e-4  # pi0 flight (mm), above the graph's 1 nm threshold

# Each event: list of pi0 decays, each a list of (pdg, (px, py, pz)) children in MeV.
# Lepton momenta are distinct so that the legs can be matched by pT.
EVENTS = {
    "single": [[(22, (300.0, 100.0, 50.0)), (-11, (210.0, 0.0, 40.0)), (11, (0.0, 220.0, -30.0))]],
    "photon_outside": [[(22, (5.0, 0.0, 5000.0)), (-11, (230.0, 10.0, 0.0)), (11, (-240.0, 0.0, 20.0))]],
    "two_pi0": [[(22, (100.0, 300.0, 0.0)), (-11, (250.0, 0.0, 0.0)), (11, (0.0, -260.0, 0.0))],
                [(11, (270.0, 0.0, 10.0)), (22, (-50.0, 200.0, 0.0)), (-11, (0.0, 280.0, -10.0))]],
    "double_ordered": [[(-11, (290.0, 0.0, 0.0)), (11, (0.0, 300.0, 0.0)),
                        (-11, (-310.0, 0.0, 0.0)), (11, (0.0, -320.0, 0.0))]],
    "double_grouped": [[(11, (330.0, 0.0, 0.0)), (11, (0.0, 340.0, 0.0)),
                        (-11, (-350.0, 0.0, 0.0)), (-11, (0.0, -360.0, 0.0))]],
    "gamma_gamma": [[(22, (400.0, 0.0, 0.0)), (22, (0.0, 410.0, 0.0))]],
}


def particle(barcode, pdg, momentum, status, end_vertex=0):
    px, py, pz = momentum
    mass = MASS[pdg]
    energy = math.sqrt(px * px + py * py + pz * pz + mass * mass)
    return f"P {barcode} {pdg} {px:.10e} {py:.10e} {pz:.10e} {energy:.10e} {mass} {status} 0 0 {end_vertex} 0\n"


def write_hepmc(path):
    x, y, z = VERTEX
    with open(path, "w") as f:
        f.write("HepMC::Version 2.06.11\nHepMC::IO_GenEvent-START_EVENT_LISTING\n")
        for number, decays in enumerate(EVENTS.values()):
            f.write(f"E {number} -1 -1.0 -1.0 -1.0 0 0 {1 + len(decays)} 1 2 0 0\nU MEV MM\n")
            beams = particle(1, 2212, (0.0, 0.0, 7.0e6), 4, -1) + particle(2, 2212, (0.0, 0.0, -7.0e6), 4, -1)
            pions, vertices, barcode = "", "", 10
            for k, children in enumerate(decays):
                momentum = [sum(c[1][i] for c in children) for i in range(3)]
                pions += particle(3 + k, 111, momentum, 2, -(k + 2))
                vertices += f"V {-(k + 2)} 0 {x} {y} {z + DISPLACEMENT} {DISPLACEMENT} 0 {len(children)} 0\n"
                for pdg, p in children:
                    vertices += particle(barcode, pdg, p, 1)
                    barcode += 1
            f.write(f"V -1 0 {x} {y} {z} 0 2 {len(decays)} 0\n" + beams + pions + vertices)
        f.write("HepMC::IO_GenEvent-END_EVENT_LISTING\n")


def documented_recipe(cocoa):
    """The dalitz_candidates function from the python block in docs/output_schema.md."""
    text = (cocoa / "docs/output_schema.md").read_text()
    blocks = [textwrap.dedent(b) for b in re.findall(r"```python\n(.*?)```", text, re.S)]
    block = [b for b in blocks if "def dalitz_candidates" in b]
    assert len(block) == 1, f"expected one dalitz_candidates block, found {len(block)}"
    namespace = {}
    exec(compile(block[0], "output_schema.md:dalitz_candidates", "exec"), namespace)
    return namespace["dalitz_candidates"]


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-dalitz-"))
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    dalitz_candidates = documented_recipe(cocoa)

    config = json.loads((cocoa / "config/config_minbias.json").read_text())
    for system in ("ECAL", "HCAL"):
        config["Geometry_definition"]["Detector_granularity"]["Number_of_pixels_" + system] = [8, 8, 8]
    config["Geometry_definition"]["Kill_particles_entering_calorimeter"] = True
    config["Fiducial_cuts"]["pt_min_gev"] = 0.0
    config["Fiducial_cuts"]["eta_max"] = 4.0
    config["Save_truth_particle_graph"] = True
    config["Output_file_path"] = str(output / "unused.root")
    for asset in ("tracking_configuration", "pflow_configuration", "macro"):
        (output / asset).symlink_to(cocoa / asset, target_is_directory=True)
    hepmc = output / "events.hmc"
    write_hepmc(hepmc)
    (output / "config.json").write_text(json.dumps(config))
    macro = output / "input.mac"
    macro.write_text(f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {hepmc}\n"
                     f"/run/beamOn {len(EVENTS)}\n")
    command = [str(executable), "-c", str(output / "config.json"), "-m", str(macro),
               "-s", "7", "-o", str(output / "events.root")]
    with (output / "run.log").open("w") as log:
        result = subprocess.run(command, cwd=output, stdout=log, stderr=subprocess.STDOUT, timeout=600)
    assert result.returncode == 0, f"exit {result.returncode}; see {output}"
    with (output / "validation.log").open("w") as log:
        subprocess.run([sys.executable, str(cocoa / "util/validate_output.py"), str(output / "events.root")],
                       stdout=log, stderr=subprocess.STDOUT, check=True, timeout=300)
    print("PASS run: output validated", flush=True)
    with uproot.open(output / "events.root", handler=LOCAL) as f:
        a = f["Out_Tree"].arrays(library="ak")

    def lepton_pt(decay, pdg):
        return sorted(math.hypot(p[0], p[1]) for q, p in decay if q == pdg)

    for ev, (name, decays) in enumerate(EVENTS.items()):
        candidates, skipped = dalitz_candidates(a, ev)
        node_pdg = ak.to_numpy(a["node_pdg_id"][ev])
        pdgid = ak.to_numpy(a["particle_pdgid"][ev])
        pt = ak.to_numpy(a["particle_pt"][ev])
        expected_pairs = sorted((lepton_pt(d, -11)[0], lepton_pt(d, 11)[0])
                                for d in decays if len(lepton_pt(d, -11)) == len(lepton_pt(d, 11)) == 1)
        n_skipped = sum(1 for d in decays if len(lepton_pt(d, -11)) + len(lepton_pt(d, 11)) > 2)
        found_pairs = []
        for parent, vertex, rows in candidates:
            assert node_pdg[parent] == 111, (name, node_pdg[parent])
            assert np.isclose(vertex[2], VERTEX[2] + DISPLACEMENT, atol=1e-6), (name, vertex)
            assert all(r >= 0 for r in rows), (name, rows)
            assert pdgid[rows[0]] == -11 and pdgid[rows[1]] == 11, (name, pdgid[rows])
            found_pairs.append((float(pt[rows[0]]), float(pt[rows[1]])))
        assert len(found_pairs) == len(expected_pairs), (name, found_pairs, expected_pairs)
        assert np.allclose(sorted(found_pairs), expected_pairs, rtol=1e-4), (name, found_pairs, expected_pairs)
        assert len(skipped) == n_skipped and all(node_pdg[m] == 111 for m in skipped), (name, skipped)
        if name == "photon_outside":
            assert 22 not in collections.Counter(node_pdg.tolist()), (name, node_pdg)
        print(f"PASS {name}: {len(candidates)} candidate(s), {len(skipped)} skipped", flush=True)
    print("PASS: documented Dalitz recipe", flush=True)


if __name__ == "__main__":
    main()

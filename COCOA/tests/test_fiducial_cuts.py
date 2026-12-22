"""Full-executable regressions for the generator-level fiducial cuts (issue #47).

Run in the COCOA runtime: python COCOA/tests/test_fiducial_cuts.py EXECUTABLE
Requires uproot, awkward and numpy. Retains artifacts in a temporary directory.

Checks:
- cut policy: the cuts act on stable generator particles. A K0L (pT = 990 MeV)
  decaying at r = 1501 mm, beyond the calorimeter inner radius, into a photon
  pair whose forward photon has pT > 1 GeV is passed to Geant4 with
  pt_min_gev = 1 although its own pT is below the cut; the other photon is
  counted in gen_n_dropped / gen_e_dropped;
- minimum bias with config_minbias.json (pt_min_gev = 0.5): gen_n_final > 0 and
  a large dropped fraction; with all cuts opened nothing is dropped;
- util/validate_output.py passes (0 <= gen_*_dropped <= gen_*_final).
"""

import copy
import json
import math
from pathlib import Path
import re
import resource
import subprocess
import sys
import tempfile

import awkward as ak
import numpy as np
import uproot

# uproot's default file source can stall in LCG_109 (#259); read local files directly.
LOCAL = uproot.source.file.MultithreadedFileSource

K0L_MASS = 497.611  # MeV


def write_k0l(path):
    """K0L -> gamma gamma along x: parent pT 990 MeV from the origin, decay at (1501, 0, 0) mm."""
    p = 990.0
    energy = math.hypot(p, K0L_MASS)
    forward, backward = (energy + p) / 2, (energy - p) / 2
    ct = 1501.0 * energy / p  # flight time from the boost
    with open(path, "w") as f:
        f.write("HepMC::Version 2.06.11\nHepMC::IO_GenEvent-START_EVENT_LISTING\n")
        f.write("E 0 -1 -1.0 -1.0 -1.0 0 0 2 0 0 0 0\nU MEV MM\n")
        f.write("V -1 0 0 0 0 0 0 1 0\n")
        f.write(f"P 1 130 {p:.10e} 0 0 {energy:.10e} {K0L_MASS} 2 0 0 -2 0\n")
        f.write(f"V -2 0 1501 0 0 {ct:.10e} 0 2 0\n")
        f.write(f"P 2 22 {forward:.10e} 0 0 {forward:.10e} 0 1 0 0 0 0\n")
        f.write(f"P 3 22 {-backward:.10e} 0 0 {backward:.10e} 0 1 0 0 0 0\n")
        f.write("HepMC::IO_GenEvent-END_EVENT_LISTING\n")
    return energy, forward, backward


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-fiducial-cuts-"))
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))

    base = json.loads(re.sub(r"^\s*//.*$", "", (cocoa / "config/config_minbias.json").read_text(), flags=re.M))
    for system in ("ECAL", "HCAL"):
        base["Geometry_definition"]["Detector_granularity"]["Number_of_pixels_" + system] = [8, 8, 8]

    def run(name, macro_text, cuts=None, n_events=None):
        folder = output / name
        folder.mkdir()
        for asset in ("tracking_configuration", "pflow_configuration", "macro"):
            (folder / asset).symlink_to(cocoa / asset, target_is_directory=True)
        config = copy.deepcopy(base)
        config["Output_file_path"] = str(folder / "unused.root")
        if cuts:
            config["Fiducial_cuts"].update(cuts)
        (folder / "config.json").write_text(json.dumps(config))
        macro = folder / "input.mac"
        macro.write_text(macro_text)
        command = [str(executable), "-c", str(folder / "config.json"), "-m", str(macro),
                   "-s", "8", "-o", str(folder / "events.root")]
        if n_events:
            command += ["-n", str(n_events)]
        with (folder / "run.log").open("w") as log:
            result = subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT, timeout=1200)
        assert result.returncode == 0, f"{name}: exit {result.returncode}; see {folder}"
        with (folder / "validation.log").open("w") as log:
            subprocess.run([sys.executable, str(cocoa / "util/validate_output.py"), str(folder / "events.root")],
                           stdout=log, stderr=subprocess.STDOUT, check=True, timeout=300)
        print(f"PASS {name}: output validated", flush=True)
        with uproot.open(folder / "events.root", handler=LOCAL) as f:
            return f["Out_Tree"].arrays(["particle_pdgid", "particle_pt", "gen_n_final", "gen_e_final",
                                         "gen_n_dropped", "gen_e_dropped"], library="ak")

    # --- Cut policy: the promoted ancestor is not cut ---------------------------
    hepmc = output / "k0l.hmc"
    _, forward, backward = write_k0l(hepmc)
    a = run("k0l_promoted", f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {hepmc}\n/run/beamOn 1\n",
            cuts={"pt_min_gev": 1.0})
    assert ak.to_list(a["particle_pdgid"][0]) == [130], a["particle_pdgid"][0]
    assert abs(float(a["particle_pt"][0][0]) - 990.0) < 1e-3, a["particle_pt"][0]
    assert int(a["gen_n_final"][0]) == 2 and int(a["gen_n_dropped"][0]) == 1, (a["gen_n_final"][0], a["gen_n_dropped"][0])
    assert abs(float(a["gen_e_final"][0]) - (forward + backward)) < 1e-2
    assert abs(float(a["gen_e_dropped"][0]) - backward) < 1e-3, (float(a["gen_e_dropped"][0]), backward)
    print(f"PASS cut policy: K0L with pT 990 MeV promoted with pt_min_gev = 1 (forward photon {forward:.0f} MeV); "
          f"backward photon ({backward:.1f} MeV) counted as dropped", flush=True)

    # --- Minimum bias -----------------------------------------------------------
    minbias = (cocoa / "macro/Pythia8/minimum_bias.in").read_text()
    a = run("minbias_cut", minbias, n_events=3)
    n_final, n_dropped = ak.to_numpy(a["gen_n_final"]), ak.to_numpy(a["gen_n_dropped"])
    fraction = n_dropped.sum() / n_final.sum()
    assert np.all(n_final > 0) and 0.4 < fraction < 0.98, (n_final, n_dropped)
    e_fraction = float(ak.sum(a["gen_e_dropped"]) / ak.sum(a["gen_e_final"]))
    print(f"PASS minbias with pt_min_gev = 0.5: {fraction:.2f} of the final-state particles and "
          f"{e_fraction:.2f} of their energy dropped", flush=True)
    a = run("minbias_no_cut", minbias, cuts={"pt_min_gev": 0.0, "e_min_gev": 0.0, "eta_max": 1000.0}, n_events=1)
    assert int(ak.sum(a["gen_n_dropped"])) == 0 and float(ak.sum(a["gen_e_dropped"])) == 0, a["gen_n_dropped"]
    print("PASS minbias without cuts: nothing dropped", flush=True)
    print("PASS: fiducial cuts", flush=True)


if __name__ == "__main__":
    main()

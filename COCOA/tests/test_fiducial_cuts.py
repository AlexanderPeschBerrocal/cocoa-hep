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
- energy sums (issue #218): gen_e_final and gen_e_dropped do not depend on the
  order of a hard photon and 2000 soft ones, nor on any of the 24 orders of
  four photons whose total lies between two floats; a particle with inconsistent
  energy, momentum and mass stops the run with its barcode although the pT
  cut would drop it, as does a sum beyond the float range;
- masses: photons with a rounding-level negative mass are simulated (issue
  #349), a negative mass that E and p do not support and a 200 GeV pion with the mass of a muon stop
  the run also if a cut would drop them (issue #224), and node_m is the signed
  invariant mass while Geant4 gets the generated one (issue #225);
- angular cut (issue #223): photons just inside, on and outside dR_cut in phi
  and eta, across phi = pi, and with dR_cut = 1e-10;
- util/validate_output.py passes (0 <= gen_*_dropped <= gen_*_final).
"""

import copy
import itertools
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

    def run(name, macro_text, cuts=None, n_events=None, error=None):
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
        if error:
            text = (folder / "run.log").read_text(errors="replace")
            assert result.returncode == 1 and error in text, f"{name}: exit {result.returncode}, expected 1 and {error!r}; see {folder}"
            print(f"PASS {name}: rejected ({error})", flush=True)
            return None
        assert result.returncode == 0, f"{name}: exit {result.returncode}; see {folder}"
        with (folder / "validation.log").open("w") as log:
            subprocess.run([sys.executable, str(cocoa / "util/validate_output.py"), str(folder / "events.root")],
                           stdout=log, stderr=subprocess.STDOUT, check=True, timeout=300)
        print(f"PASS {name}: output validated", flush=True)
        with uproot.open(folder / "events.root", handler=LOCAL) as f:
            return f["Out_Tree"].arrays(["particle_pdgid", "particle_pt", "gen_n_final", "gen_e_final",
                                         "gen_n_dropped", "gen_e_dropped",
                                         "particle_e", "node_pdg_id", "node_m"], library="ak")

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

    # --- Energy sums (issue #218) ------------------------------------------------
    muon = (13, 1000.0, math.hypot(1000.0, 105.6583755), 105.6583755)
    photon = lambda p, e: (22, p, e, 0.0)
    def generated(name, *events, pt_min=0.5, dr_cut=-1, error=None):
        """Particles (pdg, px or (px, py, pz), E, mass[, status]) from the origin, one list per event; barcodes from 1."""
        path = output / f"{name}.hmc"
        with path.open("w") as f:
            f.write("HepMC::Version 2.06.11\nHepMC::IO_GenEvent-START_EVENT_LISTING\n")
            for i, particles in enumerate(events):
                f.write(f"E {i} -1 -1.0 -1.0 -1.0 0 0 1 0 0 0 0\nU MEV MM\nV -1 0 0 0 0 0 0 {len(particles)} 0\n")
                for barcode, (pdg, p, energy, mass, *status) in enumerate(particles, 1):
                    px, py, pz = p if isinstance(p, tuple) else (p, 0.0, 0.0)
                    f.write(f"P {barcode} {pdg} {px:.16e} {py:.16e} {pz:.16e} {energy:.16e} {mass:.16e} "
                            f"{status[0] if status else 1} 0 0 0 0\n")
            f.write("HepMC::IO_GenEvent-END_EVENT_LISTING\n")
        return run(name, f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {path}\n/run/beamOn {len(events)}\n",
                   cuts={"pt_min_gev": pt_min, "e_min_gev": 0.0, "eta_max": 4.0, "dR_cut": dr_cut}, error=error)

    inconsistent = "Inconsistent HepMC energy/momentum/generated mass for particle "
    for name, photons, error in (
            ("negative_energy", [photon(200, 200), photon(100, -100)], inconsistent + "3"),
            ("excess_energy", [photon(100, 99999)], inconsistent + "2"),
            ("huge_energy", [photon(100, 1e40)], inconsistent + "2")):
        generated(name, [muon, *photons], error=error)
    generated("sum_out_of_range", [muon, photon(3e38, 3e38), photon(3e38, 3e38)], pt_min=1e39,
              error="HepMC energy sum (gen_e_final) out of range")
    a = generated("control", [muon, photon(200, 200), photon(100, 100)])
    assert abs(float(a["gen_e_dropped"][0]) - 300) < 1e-4 and abs(float(a["gen_e_final"][0]) - 300 - muon[2]) < 1e-3, a
    hard, soft = [photon(1e6, 1e6)], [photon(0.02, 0.02)] * 2000
    a = generated("order", hard + soft, soft + hard, pt_min=2000.0)
    for column in ("gen_e_final", "gen_e_dropped"):
        assert ak.to_list(a[column]) == [1000040.0, 1000040.0], (column, a[column])
        assert a[column].type.content.primitive == "float32", a[column].type
    assert ak.to_list(a["gen_n_dropped"]) == [2001, 2001], a["gen_n_dropped"]
    print("PASS energy sums: 1000040 MeV in both orders of a hard photon and 2000 soft ones", flush=True)
    # The total is close to the middle between two floats, so that the last bit
    # of the double sum decides the stored value.
    orders = [[photon(e, e) for e in order] for order in itertools.permutations([1e6, 0.001, 0.001, 3.02925])]
    a = generated("permutations", *orders, pt_min=2000.0)
    for column in ("gen_e_final", "gen_e_dropped"):
        values = set(ak.to_list(a[column]))
        assert len(values) == 1 and abs(values.pop() - 1000003.03125) <= 0.03125, (column, a[column])
    print(f"PASS energy sums: identical in all {len(orders)} orders of four photons", flush=True)

    # --- Masses (issues #349, #224, #225) --------------------------------------------
    momentum = (6118.7374982759, 5153.7414979015, 2000.0)   # of issue #349
    a = generated("negative_mass", [(22, momentum, 8246.2112512353, -1.220703125e-4)], pt_min=0.0)
    assert ak.to_list(a["particle_pdgid"]) == [[22]] and abs(a["particle_e"][0][0] - 8246.2112512353) < 1e-3, a
    generated("clearly_negative_mass", [muon, (22, 100.0, 100.0, -1.0)], error=inconsistent + "2: negative mass")
    # E = p gives no evidence for a mass of 100 MeV of either sign.
    for name, particle, reason in (("negative_mass_photon", (22, 1e5, 1e5, -100.0), "2: negative mass"),
                                   ("positive_mass_photon", (22, 1e5, 1e5, 100.0), "2: generated mass 100.000000 MeV"),
                                   ("negative_mass_pion", (211, 2e5, 2e5, -139.57), "2: negative mass")):
        generated(name, [muon, particle], pt_min=1e6, error=inconsistent + reason)
    pion = math.hypot(2e5, 139.57039)
    generated("boosted_pion", [muon, (211, 2e5, pion, 105.658)], pt_min=1e6,
              error=inconsistent + "2: generated mass 105.658000 MeV, but the energy fits the mass of pi+")
    a = generated("boosted_pion_control", [muon, (211, 2e5, pion, 139.57039)], pt_min=1e6)
    assert ak.to_list(a["gen_n_dropped"]) == [2], a["gen_n_dropped"]
    a = generated("signed_node_mass", *[[photon(1e5, 1e5 + d)] for d in (-0.05, 0.05, 0.0)], pt_min=0.0)
    node_m = [event.node_m[list(event.node_pdg_id).index(22)] for event in a]
    assert np.allclose(node_m, [-100, 100, 0], atol=0.01), node_m
    assert np.allclose(ak.to_numpy(a["particle_e"][:, 0]), 1e5, rtol=1e-7), a["particle_e"]
    print("PASS masses: rounding-level negative mass accepted, wrong masses rejected, node_m signed", flush=True)

    # --- Angular cut (issue #223) -------------------------------------------------
    def direction(eta, phi):
        return (1000 * math.cos(phi), 1000 * math.sin(phi), 1000 * math.sinh(eta))
    def pair(d_eta, d_phi, phi_reference=0.0):
        """A status-23 reference and a photon at the given separation."""
        p = direction(d_eta, phi_reference + d_phi)
        reference = direction(0.0, phi_reference)
        return [(22, reference, math.hypot(*reference), 0.0, 23), (22, p, math.hypot(*p), 0.0)]
    x, y, _ = direction(0.0, 0.1)
    assert math.atan2(y, x) == 0.1   # exactly on the cut
    cases = [(pair(0, 0.09), 0), (pair(0, 0.099999999), 0), (pair(0, 0.1), 0), (pair(0, 0.10000001), 1),
             (pair(0, -0.099999999), 0), (pair(0, -0.10000001), 1),
             (pair(0.099999999, 0), 0), (pair(-0.10000001, 0), 1),
             (pair(0.06, 0.0799999), 0), (pair(0.06, 0.0800001), 1),
             (pair(0, 0.099999999, 3.1), 0), (pair(0, 0.10000001, 3.1), 1),     # across phi = pi
             (pair(0, -0.099999999, -3.1), 0), (pair(0, -0.10000001, -3.1), 1)]
    a = generated("angular_cut", *[event for event, _ in cases], pt_min=0.0, dr_cut=0.1)
    assert ak.to_list(a["gen_n_final"]) == [1] * len(cases), a["gen_n_final"]
    assert ak.to_list(a["gen_n_dropped"]) == [dropped for _, dropped in cases], a["gen_n_dropped"]
    assert ak.to_list(ak.num(a["particle_pt"])) == [1 - dropped for _, dropped in cases], a["particle_pt"]
    small = [(pair(0, 5e-11), 0), (pair(0, 2e-10), 1), (pair(0, 1e-9), 1), (pair(0, 1e-8), 1), (pair(1e-9, 0), 1)]
    a = generated("angular_cut_small", *[event for event, _ in small], pt_min=0.0, dr_cut=1e-10)
    assert ak.to_list(a["gen_n_dropped"]) == [dropped for _, dropped in small], a["gen_n_dropped"]
    print("PASS angular cut: photons inside and on dR_cut kept, outside dropped", flush=True)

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

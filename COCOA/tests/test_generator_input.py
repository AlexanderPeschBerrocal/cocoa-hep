"""Generator particles that Geant4 does not know (#61) and generator weights (#112).

Run in the COCOA runtime: python COCOA/tests/test_generator_input.py EXECUTABLE
Requires uproot, awkward and numpy. Retains artifacts in a temporary directory.

Checks, on hand-written HepMC events run through the executable:
- a neutralino (1000022) that decays to two photons at r = 2000 mm: both
  photons are primaries, starting there, and the log names the species (the
  photons were missing without a message); the same with a K0S from the decay;
- a final-state particle of an unknown species (9900015) that passes the cuts
  stops the run with exit status 1, naming the particle, its species and event;
- a photon from an orphan Z at r = 1600 mm is skipped and counted in gen_n_lost,
  gen_e_lost and RunInfo (it stopped the run);
- signed, named weights, event numbers and the cross section of the events are
  written, also in a mode without truth tables; changing only the weights
  changes only the weight columns; weight names that change within the file
  stop the run; without weights and for the particle gun the columns are empty;
- two weighted files merge with util/merge_outputs.py;
- Pythia with biased phase space writes weights different from 1;
- util/validate_output.py passes on each output, and reports each corruption
  of the new columns.
"""

from concurrent.futures import ThreadPoolExecutor
import contextlib
import dataclasses
import importlib.util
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
MASS = {22: 0.0, 1000022: 100000.0, 9900015: 1000.0, 23: 91187.6, 310: 497.611, 211: 139.57039, -211: 139.57039}


def hepmc(*events, names=None):
    """Events (number, weights, cross section or None, chains); a chain is a list of (x, [(pdg, px, py)]) decays, the
    first particle of a step decays at the next one. names: names of the weights, None without an N record."""
    lines = ["HepMC::Version 2.06.11", "HepMC::IO_GenEvent-START_EVENT_LISTING"]
    for number, weights, cross_section, chains in events:
        lines.append(f"E {number} -1 -1 -1 -1 0 0 {sum(map(len, chains))} 0 0 0 {len(weights)} " + " ".join(map(repr, weights)))
        event_names = names(number) if callable(names) else names
        if event_names is not None:
            lines.append(f"N {len(event_names)} " + " ".join(f'"{n}"' for n in event_names))
        lines.append("U MEV MM")
        if cross_section:
            lines.append("C {} {}".format(*cross_section))
        vertex, barcode = 0, 10000
        for chain in chains:
            for step, (x, particles) in enumerate(chain):
                vertex -= 1
                lines.append(f"V {vertex} 0 {x} 0 0 {x} 0 {len(particles)} 0")
                for i, (pdg, px, py) in enumerate(particles):
                    barcode += 1
                    decays = i == 0 and step + 1 < len(chain)
                    energy = math.sqrt(px * px + py * py + MASS[pdg] ** 2)
                    lines.append(f"P {barcode} {pdg} {px!r} {py!r} 0 {energy!r} {MASS[pdg]!r} {2 if decays else 1} 0 0 "
                                 f"{vertex - 1 if decays else 0} 0")
    return "\n".join(lines + ["HepMC::IO_GenEvent-END_EVENT_LISTING", ""])


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-generator-input-"))
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    for asset in ("tracking_configuration", "pflow_configuration"):
        (output / asset).symlink_to(cocoa / asset, target_is_directory=True)

    base = json.loads((cocoa / "config/config_default.json").read_text())
    for system in ("ECAL", "HCAL"):
        base["Geometry_definition"]["Detector_granularity"]["Number_of_pixels_" + system] = [8, 8, 8]
    base["Fiducial_cuts"].update(pt_min_gev=1.0, eta_max=3.0)

    def run(name, text, mode="Standard"):
        """text: a HepMC file, or a macro starting with '/'."""
        if not text.startswith("/"):
            (output / f"{name}.hmc").write_text(text)
            text = (f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {output / name}.hmc\n"
                    f"/run/beamOn {sum(line.startswith('E ') for line in text.splitlines())}\n")
        (output / f"{name}.mac").write_text(text)
        (output / f"{name}.json").write_text(json.dumps(dict(base, Type_of_running=mode)))
        result = subprocess.run([str(executable), "-c", f"{name}.json", "-m", f"{name}.mac", "-s", "7", "-o", f"{name}.root"],
                                cwd=output, capture_output=True, text=True, timeout=900)
        log = result.stdout + result.stderr
        (output / f"{name}.log").write_text(log)
        return result.returncode, log

    photon = [[(0, [(22, 5000.0, 0.0)])]]
    late = lambda *products: [[(0, [(1000022, 20000.0, 0.0)]), (2000, list(products))]]
    kaon = [[(0, [(1000022, 20000.0, 0.0)]), (1000, [(9900015, 19000.0, 0.0)]), (1600, [(310, 12000.0, 0.0)]),
             (1700, [(211, 7000.0, 0.0), (-211, 5000.0, 0.0)])]]
    orphan = [[(1600, [(23, 9000.0, 0.0)]), (1600, [(22, 7000.0, 0.0)])]]
    numbers = (701, 902, 1703)
    weights = [[1.0, 2.0], [3.0, 6.0], [-0.5, -1.0]]
    names = ["nominal", "scale up"]
    weighted = lambda values, first=0: hepmc(*((n + first, w, (100.0, 2.0) if n != 902 else None, photon)
                                               for n, w in zip(numbers, values)), names=names)
    gun = "/generator/select particleGun\n/run/beamOn 2\n"
    pythia = "/generator/pythia8/read "
    biased = "\n".join(["/generator/select pythia8", "/generator/pythia8/QuarkGluon 22122212", pythia + "HardQCD:all = on",
                        pythia + "PhaseSpace:pTHatMin = 20", pythia + "PhaseSpace:pTHatMax = 80",
                        pythia + "PhaseSpace:bias2Selection = on", "/generator/pythia8/init 2212 2212 14000.",
                        "/run/beamOn 2", ""])
    good = {
        "late_photons": hepmc((0, [], None, late((22, 12000.0, 0.0), (22, 0.0, 8000.0)) + photon)),
        "late_kaon": hepmc((0, [], None, kaon)),
        "orphan": hepmc((0, [], None, orphan + photon), (1, [], None, photon), (2, [], None, orphan)),
        "weighted": weighted(weights),
        "unit": weighted([[1.0, 1.0]] * 3),
        "unnamed": hepmc((0, [0.25], None, photon)),
        "biased": biased,
        "gun": gun,
    }
    bad = {
        "unknown": (hepmc((41, [], None, photon), (42, [], None, photon + [[(0, [(9900015, 5000.0, 0.0)])]])),
                    "HepMC event 42: final-state particle 10002 passes the fiducial cuts, but Geant4 cannot transport "
                    "its species (PDG ID 9900015)"),
        "renamed": (hepmc((0, [1.0, 2.0], None, photon), (1, [1.0, 2.0], None, photon),
                          names=lambda n: names if n == 0 else names[::-1]),
                    "HepMC event 1 has 2 weights ('scale up', 'nominal'), but the first event of the run has 2 weights "
                    "('nominal', 'scale up')"),
    }
    with ThreadPoolExecutor(6) as pool:
        jobs = {name: pool.submit(run, name, text) for name, text in good.items()}
        jobs["response"] = pool.submit(run, "response", weighted(weights), "PFlow_debug")
        jobs.update({name: pool.submit(run, name, text) for name, (text, _) in bad.items()})
        # Another file of the sample: other events, so another run_key.
        jobs["second"] = pool.submit(run, "second", weighted(weights[::-1], 10))
        results = {name: job.result() for name, job in jobs.items()}

    for name, (_, message) in bad.items():
        status, log = results[name]
        assert status == 1 and "COCOA: fatal error" in log and message in log, f"{name}: exit {status}\n{log[-1500:]}"
        print(f"PASS {name}: rejected", flush=True)

    spec = importlib.util.spec_from_file_location("validate_output", cocoa / "util/validate_output.py")
    validate = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = validate
    spec.loader.exec_module(validate)

    def failures(data):
        with contextlib.redirect_stdout(io.StringIO()):
            return validate.run_checks(data).failures

    data = {}
    for name in [*good, "second"]:
        status, log = results[name]
        assert status == 0, f"{name}: exit {status}\n{log[-1500:]}"
        data[name] = validate.load(str(output / f"{name}.root"))
        assert not failures(data[name]), f"{name}: {failures(data[name])}"
    print(f"PASS util/validate_output.py on {len(data)} outputs", flush=True)

    # --- #61 --------------------------------------------------------------------
    a = data["late_photons"].a
    rows = sorted(zip(a["particle_pdgid"][0], a["particle_prod_x"][0], a["particle_e"][0]))
    assert [(p, round(x), round(e)) for p, x, e in rows] == [(22, 0, 5000), (22, 2000, 8000), (22, 2000, 12000)], rows
    assert int(a["gen_n_lost"][0]) == 0 and "PDG ID 1000022; their decay products" in results["late_photons"][1]
    assert 1000022 in ak.to_list(a["node_pdg_id"][0]), "neutralino missing in the truth graph"
    a = data["late_kaon"].a
    assert ak.to_list(a["particle_pdgid"][0]) == [310] and abs(a["particle_prod_x"][0][0] - 1600) < 1e-3, a["particle_pdgid"]
    print("PASS decay products of unknown particles are started where they are produced", flush=True)
    a, info = data["orphan"].a, data["orphan"].run_info
    assert ak.to_list(a["gen_n_lost"]) == [1, 0, 1] and ak.to_list(a["gen_e_lost"]) == [7000.0, 0.0, 7000.0], a["gen_e_lost"]
    assert ak.to_list(ak.num(a["particle_pdgid"])) == [1, 1, 0]
    assert info["n_generator_particles_lost"][0] == 2 and info["generator_particles_lost_e_mev"][0] == 14000.0
    assert "2 generator particles (14000 MeV) passed the cuts but were not simulated" in results["orphan"][1]
    print("PASS orphan particles are skipped and counted", flush=True)

    # --- #112 -------------------------------------------------------------------
    d = data["weighted"]
    assert ak.to_list(d.a["gen_weights"]) == weights and ak.to_list(d.a["gen_event_number"]) == list(numbers), d.a["gen_weights"]
    assert json.loads(d.run_info["gen_weight_names"][0]) == names, d.run_info["gen_weight_names"]
    for column, value in (("gen_cross_section_pb", 100.0), ("gen_cross_section_error_pb", 2.0)):
        assert np.array_equal(ak.to_numpy(d.a[column]), [value, np.nan, value], equal_nan=True), d.a[column]
    for name, expected_names, expected in (("unnamed", ["0"], [[0.25]]), ("late_kaon", [], [[]]), ("gun", [], [[], []])):
        assert ak.to_list(data[name].a["gen_weights"]) == expected, (name, data[name].a["gen_weights"])
        assert json.loads(data[name].run_info["gen_weight_names"][0]) == expected_names, name
    assert ak.to_list(data["gun"].a["gen_event_number"]) == [-1, -1] and data["gun"].run_info["n_generator_particles_lost"][0] == 0
    status, log = results["response"]
    assert status == 0, log[-1500:]
    with uproot.open(output / "response.root", handler=LOCAL) as f:
        assert ak.to_list(f["Out_Tree"]["gen_weights"].array()) == weights, "weights missing in PFlow_debug"
    compare = subprocess.run([sys.executable, str(cocoa / "util/compare_outputs.py"), str(output / "weighted.root"),
                              str(output / "unit.root")], capture_output=True, text=True)
    differing = [line.split(":")[1].strip() for line in compare.stdout.splitlines() if line.startswith("  differs:")]
    assert compare.returncode == 1 and differing == ["gen_weights", "run_key"], compare.stdout[-1500:]
    print("PASS weights, names, event numbers and cross sections written; only gen_weights differs with other weights", flush=True)
    values = ak.to_numpy(ak.flatten(data["biased"].a["gen_weights"]))
    assert len(values) >= 2 and np.all(values > 0) and np.all(values != 1), values
    assert np.all(ak.to_numpy(data["biased"].a["gen_cross_section_pb"]) > 0), data["biased"].a["gen_cross_section_pb"]
    print(f"PASS Pythia with biased phase space: weights {values}", flush=True)

    merged = output / "merged.root"
    result = subprocess.run([sys.executable, str(cocoa / "util/merge_outputs.py"), str(merged), str(output / "weighted.root"),
                             str(output / "second.root")], capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    m = validate.load(str(merged))
    assert not failures(m) and ak.to_list(m.a["gen_weights"]) == weights + weights[::-1], failures(m)
    print("PASS merged weighted files", flush=True)

    # --- Validator ----------------------------------------------------------------
    def corrupted(d, arrays=None, **run_info):
        a = d.a
        for name, values in (arrays or {}).items():
            a = ak.without_field(a, name) if values is None else ak.with_field(a, values, name)
        info = {k: v for k, v in {**d.run_info, **run_info}.items() if v is not None}
        return dataclasses.replace(d, a=a, keys=list(a.fields), run_info=info)

    text = lambda value: np.array([value], dtype=object)
    d, o = data["weighted"], data["orphan"]
    cases = {
        "weight missing": corrupted(d, {"gen_weights": ak.Array([[1.0, 2.0], [3.0], [-0.5, -1.0]])}),
        "weight NaN": corrupted(d, {"gen_weights": ak.Array([[1.0, 2.0], [3.0, np.nan], [-0.5, -1.0]])}),
        "names of other length": corrupted(d, gen_weight_names=text('["nominal"]')),
        "names not a list": corrupted(d, gen_weight_names=text('"nominal"')),
        "names unreadable": corrupted(d, gen_weight_names=text("nominal")),
        "names missing": corrupted(d, gen_weight_names=None),
        "weights missing": corrupted(d, {"gen_weights": None}),
        "event number missing": corrupted(d, {"gen_event_number": None}),
        "cross section inf": corrupted(d, {"gen_cross_section_pb": np.array([np.inf, 1.0, 1.0])}),
        "cross section without error": corrupted(d, {"gen_cross_section_error_pb": np.array([2.0, 2.0, np.nan])}),
        "lost count": corrupted(o, {"gen_n_lost": np.array([1, 1, 1])}),
        "lost negative": corrupted(o, {"gen_n_lost": np.array([-1, 2, 1])}),
        "lost more than final": corrupted(o, {"gen_n_lost": np.array([3, 0, 1])}, n_generator_particles_lost=np.array([4])),
        "lost energy": corrupted(o, {"gen_e_lost": np.array([7000.0, 0.0, 6000.0])}),
        "lost energy without particle": corrupted(o, {"gen_e_lost": np.array([7000.0, 100.0, 6900.0])}),
        "lost energy NaN": corrupted(o, {"gen_e_lost": np.array([np.nan, 0.0, 7000.0])}),
        "run total": corrupted(o, n_generator_particles_lost=np.array([3])),
        "run energy": corrupted(o, generator_particles_lost_e_mev=np.array([14001.0])),
        "run energy NaN": corrupted(o, generator_particles_lost_e_mev=np.array([np.nan])),
        "run total missing": corrupted(o, n_generator_particles_lost=None),
        "lost column missing": corrupted(o, {"gen_n_lost": None}),
    }
    for name, broken in cases.items():
        assert any("gen" in f for f in failures(broken)), f"validator misses: {name}: {failures(broken)}"
    # Files from before these columns.
    new_info = {k: None for k in ("gen_weight_names", "n_generator_particles_lost", "generator_particles_lost_e_mev")}
    old = corrupted(d, {k: None for k in ("gen_event_number", "gen_weights", "gen_cross_section_pb",
                                          "gen_cross_section_error_pb", "gen_n_lost", "gen_e_lost")}, **new_info)
    assert not failures(old), failures(old)
    print(f"PASS validator: {len(cases)} corruptions reported, a file without the columns accepted", flush=True)
    print("PASS: generator input", flush=True)


if __name__ == "__main__":
    main()

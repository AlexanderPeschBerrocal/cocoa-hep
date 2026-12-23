"""Full-executable regressions for the electron gun and the momentum at the calorimeter face (issues #345, #113).

Run in the COCOA runtime: python COCOA/tests/test_electron_gun.py EXECUTABLE
Requires uproot, awkward and numpy. Retains artifacts in a temporary directory.

Checks, in the geometry of config_minbias.json:
- energy loss: 50 GeV electrons from macro/Pythia8/Electron_isotropic.in. In
  every |eta| bin the mean of particle_calo_e / particle_e agrees with the mean
  of exp(-X/X0) along the rays of a geantino scan, to 2 % plus the statistical
  uncertainty (bremsstrahlung to leading order);
- momentum: particle_calo_p{x,y,z} is on the mass shell for particle_calo_e;
  unscattered photons keep their direction, which also points from the origin
  to the entry point; for 10 GeV muons in the barrel the direction and
  the entry point are those of a circle in the 3.8 T field volume followed by a
  straight line;
- gun: positrons requested at positive eta all start there (the sign used to be
  drawn at random; other species and modes: tests/test_hepmc_pythia.cc);
- util/validate_output.py passes, also for photons, electrons and muons parallel
  to the beam axis (pt = 0, eta = inf) and for massless leptons, and rejects a
  wrong momentum or energy at the calorimeter face of one of these and of the
  electron with the largest energy loss.
"""

from concurrent.futures import ThreadPoolExecutor
import contextlib
import dataclasses
import importlib.util
import io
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

N_SHARDS, N_ELECTRONS, N_SCANS, N_GEANTINOS = 8, 500, 4, 1000   # jobs and events per job
ELECTRON_MASS, MUON_MASS = 0.51099895, 105.6583755
FIELD, FIELD_RADIUS, CALO_RADIUS = 3.8, 1.167113, 1.5   # T, m; the field ends inside the calorimeter radius


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-electron-gun-"))
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))

    def run(name, config_file, macro_text, seed, validated=True, eta_max=3.0):
        folder = output / name
        folder.mkdir()
        for asset in ("tracking_configuration", "pflow_configuration", "macro"):
            (folder / asset).symlink_to(cocoa / asset, target_is_directory=True)
        config = json.loads((cocoa / "config" / config_file).read_text())
        # Tracker-only running: nothing below depends on the showers.
        config["Geometry_definition"].update(Calorimeter_cell_volumes=False, Kill_particles_entering_calorimeter=True)
        config["Fiducial_cuts"].update(pt_min_gev=0.0, eta_max=eta_max)
        config["Save_geometry_json"] = config["Save_geometry_gdml"] = False
        config["Output_file_path"] = str(folder / "unused.root")
        (folder / "config.json").write_text(json.dumps(config))
        macro = folder / "input.mac"
        macro.write_text(macro_text)
        command = [str(executable), "-c", str(folder / "config.json"), "-m", str(macro),
                   "-s", str(seed), "-o", str(folder / "events.root")]
        with (folder / "run.log").open("w") as log:
            result = subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT, timeout=1200)
        assert result.returncode == 0, f"{name}: exit {result.returncode}; see {folder}"
        if validated:
            with (folder / "validation.log").open("w") as log:
                subprocess.run([sys.executable, str(cocoa / "util/validate_output.py"), str(folder / "events.root")],
                               stdout=log, stderr=subprocess.STDOUT, check=True, timeout=300)
        return folder / "events.root"

    shipped = (cocoa / "macro/Pythia8/Electron_isotropic.in").read_text()

    def gun(events, **settings):
        """The shipped macro with other settings."""
        text = shipped
        for command, value in {"/run/beamOn": events, **{f"/generator/pythia8/{k}": v for k, v in settings.items()}}.items():
            text, n = re.subn(rf"(?m)^{command} .*$", f"{command} {value}", text)
            assert n == 1, command
        return text

    scan = f"/generator/select particleGun\n/generator/geantino/eta -2.5 2.5\n/run/beamOn {N_GEANTINOS}\n"
    jobs = {f"electrons_{i}": ("config_minbias.json", gun(N_ELECTRONS), 101 + i) for i in range(N_SHARDS)}
    jobs.update({f"geantinos_{i}": ("config_geantino_scan_minbias_geometry.json", scan, 201 + i, False) for i in range(N_SCANS)})
    jobs["photons"] = ("config_minbias.json", gun(200, QuarkGluon=22), 11)
    jobs["muons"] = ("config_minbias.json", gun(200, QuarkGluon=13, minEnergy=10, maxEnergy=10, minEta=-0.8, maxEta=0.8), 12)
    jobs["positrons"] = ("config_minbias.json", gun(40, QuarkGluon=-11, minEta=0.5, maxEta=1.5), 13)
    # From (900, 0, 3100) mm along the beam axis into the endcap; masses 0 for some leptons.
    parallel = output / "parallel.hmc"
    particles = [(22, 1000.0, 0.0), (11, 1000.0, ELECTRON_MASS), (11, 3.0, 0.0), (-13, 50.0, MUON_MASS), (13, 50.0, 0.0)]
    with parallel.open("w") as f:
        f.write("HepMC::Version 2.06.11\nHepMC::IO_GenEvent-START_EVENT_LISTING\n")
        for i, (pdg, pz, mass) in enumerate(particles):
            f.write(f"E {i} -1 -1.0 -1.0 -1.0 0 0 1 0 0 0 0\nU MEV MM\nV -1 0 900 0 3100 0 0 1 0\n"
                    f"P 10001 {pdg} 0 0 {pz} {math.hypot(pz, mass):.16e} {mass} 1 0 0 0 0\n")
        f.write("HepMC::IO_GenEvent-END_EVENT_LISTING\n")
    jobs["parallel"] = ("config_minbias.json", f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {parallel}\n"
                        f"/run/beamOn {len(particles)}\n", 14, True, 1e100)
    with ThreadPoolExecutor(len(jobs)) as pool:
        futures = {name: pool.submit(run, name, *job) for name, job in jobs.items()}
        files = {name: future.result() for name, future in futures.items()}
    print(f"PASS {len(files)} runs, outputs validated", flush=True)

    def load(*names):
        """The generated particle of every event."""
        a = ak.concatenate([uproot.open(files[n], handler=LOCAL)["Out_Tree"].arrays(filter_name="particle_*") for n in names])
        assert ak.all(ak.num(a["particle_e"]) == 1)
        return {k[len("particle_"):]: ak.to_numpy(a[k][:, 0]).astype(float) for k in a.fields}

    def unit(*components):
        v = np.stack(components, axis=1)
        return v / np.linalg.norm(v, axis=1, keepdims=True)

    # --- Momentum at the calorimeter face -----------------------------------------
    electrons = load(*(f"electrons_{i}" for i in range(N_SHARDS)))
    photons, muons = load("photons"), load("muons")
    for name, p, mass in (("electrons", electrons, ELECTRON_MASS), ("photons", photons, 0.0), ("muons", muons, MUON_MASS)):
        reached = p["calo_reached"] == 1
        momentum = np.stack([p[f"calo_p{x}"] for x in "xyz"], axis=1)
        assert np.all(np.isnan(momentum[~reached])) and np.all(np.isfinite(momentum[reached])), name
        energy = np.hypot(np.linalg.norm(momentum[reached], axis=1), mass)
        assert np.allclose(energy, p["calo_e"][reached], rtol=1e-6), name
        assert reached.mean() > (0.2 if name == "photons" else 0.97), (name, reached.mean())
    straight = (photons["calo_reached"] == 1) & (photons["n_scatters_tracker"] == 0)
    p = {k: v[straight] for k, v in photons.items()}
    direction = unit(p["calo_px"], p["calo_py"], p["calo_pz"])
    assert np.allclose(direction, unit(np.cos(p["phi"]), np.sin(p["phi"]), np.sinh(p["eta"])), atol=1e-5)
    assert np.allclose(direction, unit(p["calo_x"], p["calo_y"], p["calo_z"]), atol=1e-5)
    # Circle through the origin up to FIELD_RADIUS (chord), where the direction has
    # turned by twice the azimuth, then a straight line to CALO_RADIUS.
    p = {k: v[muons["calo_reached"] == 1] for k, v in muons.items()}
    turn = lambda a, b: np.remainder(a - b + math.pi, 2 * math.pi) - math.pi
    momentum_turn = turn(np.arctan2(p["calo_py"], p["calo_px"]), p["phi"])
    position_turn = turn(np.arctan2(p["calo_y"], p["calo_x"]), p["phi"])
    half = np.arcsin(0.299792458 * FIELD * FIELD_RADIUS / (2 * p["pt"] / 1000))
    expected = 2 * half
    expected_position = expected - np.arcsin(FIELD_RADIUS * np.sin(half) / CALO_RADIUS)
    ratios = np.median(np.abs(momentum_turn) / expected), np.median(np.abs(position_turn) / expected_position)
    assert abs(ratios[0] - 1) < 0.01 and abs(ratios[1] - 1) < 0.01, ratios
    assert np.all(np.sign(momentum_turn) == np.sign(momentum_turn[0])), "all mu- turn the same way"
    print(f"PASS momentum at the calorimeter face: {straight.sum()} unscattered photons keep their direction, "
          f"{len(momentum_turn)} muons turn by {ratios[0]:.4f} (direction) and {ratios[1]:.4f} (position) of the expected angles", flush=True)

    # --- Validator: wrong momentum or energy of single particles ---------------------
    spec = importlib.util.spec_from_file_location("validate_output", cocoa / "util/validate_output.py")
    validate = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = validate
    spec.loader.exec_module(validate)

    def failures(data, event, **factors):
        """Failures after scaling particle_calo_* of the particle of one event."""
        a = data.a
        for column, factor in factors.items():
            values = ak.to_numpy(a[f"particle_calo_{column}"][:, 0]).copy()
            values[event] *= factor
            a = ak.with_field(a, ak.from_regular(values[:, None]), f"particle_calo_{column}")
        with contextlib.redirect_stdout(io.StringIO()):
            return validate.run_checks(dataclasses.replace(data, a=a, keys=list(a.fields))).failures

    momentum = lambda factor: {f"p{x}": factor for x in "xyz"}
    parallel_particles = load("parallel")
    assert np.all((parallel_particles["calo_reached"] == 1) & np.isinf(parallel_particles["eta"])), parallel_particles
    index = int(np.nanargmin(electrons["calo_e"] / electrons["e"]))
    loss = electrons["calo_e"][index]
    assert loss < 500, "sample has no electron with a large energy loss"
    samples = [(f"electrons_{index // N_ELECTRONS}", index % N_ELECTRONS)] + [("parallel", i) for i in range(len(particles))]
    for name, event in samples:
        data = validate.load(str(files[name]))
        assert not failures(data, event), (name, event)
        # A muon at 50 MeV can have any momentum up to its energy if the generator chose its mass.
        light = name != "parallel" or abs(particles[event][0]) != 13
        for change in (momentum(1.5 if light else 3.0), momentum(0.0), momentum(-1.0), *([momentum(0.5)] if light else []),
                       {"e": -1.0}, {"e": 0.0}, {"e": math.inf}, {"e": math.nan}):
            assert failures(data, event, **change), (name, event, change)
    print(f"PASS validator accepts {len(particles)} particles parallel to the beam axis and rejects wrong momenta and energies "
          f"of these and of an electron with {loss:.1f} MeV left", flush=True)

    # --- Energy loss against the material of the geometry -------------------------
    scans = [f"geantinos_{i}" for i in range(N_SCANS)]
    a = ak.concatenate([uproot.open(files[n], handler=LOCAL)["Out_Tree"].arrays(
        ["geantino_init_eta", "geantino_radiation_length_layers"]) for n in scans])
    fingerprints = {uproot.open(files[n], handler=LOCAL)["RunInfo"]["geometry_fingerprint"].array(library="np")[0]
                    for n in ("electrons_0", *scans)}
    assert len(fingerprints) == 1, "scan of another geometry"
    x0 = ak.to_numpy(a["geantino_radiation_length_layers"][:, 0]).astype(float)
    eta_scan = np.abs(ak.to_numpy(a["geantino_init_eta"]))
    reached = electrons["calo_reached"] == 1
    ratio, eta = (electrons["calo_e"] / electrons["e"])[reached], np.abs(electrons["eta"])[reached]
    assert np.allclose(electrons["e"], 50000.0) and np.all(np.abs(electrons["eta"]) <= 2.5)
    edges = np.linspace(0, 2.5, 6)
    for low, high in zip(edges[:-1], edges[1:]):
        r, t = ratio[(eta >= low) & (eta < high)], np.exp(-x0[(eta_scan >= low) & (eta_scan < high)])
        error = math.hypot(r.std() / math.sqrt(len(r)), t.std() / math.sqrt(len(t)))
        print(f"  {low:.1f} <= |eta| < {high:.1f}: <E_out/E_in> = {r.mean():.4f}, <exp(-X/X0)> = {t.mean():.4f}, "
              f"difference {r.mean() - t.mean():+.4f} +- {error:.4f}", flush=True)
        assert abs(r.mean() - t.mean()) < 0.02 + 3 * error, (low, high)
    print(f"PASS energy loss of {len(ratio)} electrons follows exp(-X/X0) of the geometry", flush=True)

    # --- Gun ------------------------------------------------------------------------
    positrons = load("positrons")
    assert np.all(positrons["pdgid"] == -11), positrons["pdgid"]
    assert np.all((positrons["eta"] >= 0.5) & (positrons["eta"] <= 1.5)), positrons["eta"]
    assert len(positrons["pdgid"]) == 40
    print("PASS gun: 40 positrons in the requested eta range", flush=True)


if __name__ == "__main__":
    main()

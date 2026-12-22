"""Full-executable regression: a primary's own calorimeter deposits are recorded (issue #7).

Run in the COCOA runtime: python COCOA/tests/test_primary_deposits.py EXECUTABLE
Requires uproot, awkward and numpy. Retains artifacts in a temporary directory.

Cell energies are attributed to the family of the depositing track. Before
issue #7 the family was looked up through the track's parent, so a Geant4
primary's own steps (parent ID 0) never reached any cell; only its
descendants' did. A muon deposits almost all of its calorimeter energy
itself (ionisation), so this shows directly: 20 muons of 20 GeV at
|eta| < 1 (config_default.json, sampling fractions 1, seed 11) must each
deposit more than 1 GeV (about 2 GeV for a minimum-ionising particle through
the calorimeter; before the fix the median was 0.4 GeV and most muons stayed
below 1 GeV), and the muon's cells must be mostly charged energy (cell_che).
"""

import json
import math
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

# uproot's default file source can stall in LCG_109 (#259); read local files directly.
LOCAL = uproot.source.file.MultithreadedFileSource

N_MUONS = 20
ENERGY_MEV = 20000.0
MUON_MASS_MEV = 105.6583755


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    folder = Path(tempfile.mkdtemp(prefix="cocoa-primary-deposits-"))
    print(f"Artifacts: {folder}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))

    rng = random.Random(7)
    momentum = math.sqrt(ENERGY_MEV ** 2 - MUON_MASS_MEV ** 2)
    hepmc = folder / "muons.hepmc"
    with hepmc.open("w") as f:
        f.write("HepMC::Version 2.06.11\nHepMC::IO_GenEvent-START_EVENT_LISTING\n")
        for event in range(N_MUONS):
            eta, phi = rng.uniform(-1, 1), rng.uniform(0, 2 * math.pi)
            theta = 2 * math.atan(math.exp(-eta))
            f.write(f"E {event} -1 -1.0 -1.0 -1.0 0 0 1 0 0 0 0\nU MEV MM\nV -1 0 0 0 0 0 0 1 0\n"
                    f"P 10001 13 {momentum * math.sin(theta) * math.cos(phi):.10e} "
                    f"{momentum * math.sin(theta) * math.sin(phi):.10e} {momentum * math.cos(theta):.10e} "
                    f"{ENERGY_MEV:.10e} {MUON_MASS_MEV} 1 0 0 0 0\n")
        f.write("HepMC::IO_GenEvent-END_EVENT_LISTING\n")
    config = json.loads(re.sub(r"^\s*//.*$", "", (cocoa / "config/config_default.json").read_text(), flags=re.M))
    config["Geometry_definition"]["SamplingFraction_ECAL"] = 1.0
    config["Geometry_definition"]["SamplingFraction_HCAL"] = 1.0
    config["Save_truth_particle_graph"] = False
    for asset in ("tracking_configuration", "pflow_configuration", "macro"):
        (folder / asset).symlink_to(cocoa / asset, target_is_directory=True)
    (folder / "config.json").write_text(json.dumps(config))
    (folder / "input.mac").write_text(f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {hepmc}\n"
                                      f"/run/beamOn {N_MUONS}\n")
    command = [str(executable), "-c", str(folder / "config.json"), "-m", str(folder / "input.mac"),
               "-s", "11", "-o", str(folder / "events.root")]
    with (folder / "run.log").open("w") as log:
        result = subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT, timeout=1800)
    assert result.returncode == 0, f"exit {result.returncode}; see {folder}"

    with uproot.open(folder / "events.root", handler=LOCAL) as f:
        t = f["Out_Tree"].arrays(["particle_pdgid", "particle_dep_energy", "cell_che", "cell_nue"], library="ak")
    assert ak.all(t["particle_pdgid"][:, 0] == 13), "first particle is not the muon"
    deposits = ak.to_numpy(t["particle_dep_energy"][:, 0])
    assert len(deposits) == N_MUONS
    assert deposits.min() > 1000.0, f"muon deposits (MeV): {np.sort(deposits)[:5]} ... (primary's own steps lost?)"
    charged, neutral = ak.sum(t["cell_che"]), ak.sum(t["cell_nue"])
    assert charged > 5 * neutral, (charged, neutral)
    print(f"PASS primary deposits: {N_MUONS} muons of 20 GeV deposit {deposits.min():.0f}-{deposits.max():.0f} MeV "
          f"(median {np.median(deposits):.0f}); neutral share of the cell energy {neutral / (charged + neutral):.1e}", flush=True)
    print("PASS: primary deposits", flush=True)


if __name__ == "__main__":
    main()

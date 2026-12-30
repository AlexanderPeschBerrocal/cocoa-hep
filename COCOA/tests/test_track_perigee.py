"""Signed perigee parameters of the emulated tracks against the analytic helix (issue #363).

Run in the COCOA runtime: python COCOA/tests/test_track_perigee.py EXECUTABLE
Requires uproot, awkward and numpy. Retains artifacts in a temporary directory.

Single particles with config_Wlep.json (Standard mode, no smearing, 3.8 T) from
vertices displaced along and across their direction. The transverse helix is a
circle through the vertex; the perigee is its point closest to the beam axis.
The path from there to the vertex is positive if the particle passed the
perigee before it was produced (in extrapolation) and negative if it still
moves towards the beam axis, so track_z0 is on the matching side of the vertex.
track_{d0,z0,phi} must agree within 0.01 mm and 1e-5 rad. (track_d0 is
compared without its sign.)

Cases that fail because of an open issue are in KNOWN: they are reported and do
not fail the test, but one that agrees does, so that the entry is removed with
the fix. util/validate_output.py must pass on the file and report the carbon
nucleus of #362, and nothing else, as a known defect.
"""

import contextlib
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

FIELD = 3.8   # T
MUON, CARBON = (-13, 1, 105.6583755), (1000060120, 6, 11174.863)   # PDG ID, charge, mass (MeV)
ANTI = (13, -1, 105.6583755)
# name: (species, vertex in mm, momentum in MeV)
CASES = {
    "origin": (MUON, (0, 0, 0), (50000, 0, 0)),
    "origin, forward": (MUON, (0, 0, 20), (6000, 8000, 10000)),
    "outwards": (MUON, (50, 0, 0), (10000, 0, 10000)),
    "outwards, backward": (MUON, (50, 0, 0), (10000, 0, -10000)),
    "outwards, negative": (ANTI, (50, 0, 0), (10000, 0, 10000)),
    "towards the beam": (MUON, (-50, 0, 0), (10000, 0, 10000)),
    "towards the beam, backward": (MUON, (-50, 0, 0), (10000, 0, -10000)),
    "towards the beam, negative": (ANTI, (-50, 0, 0), (10000, 0, 10000)),
    "across, centre behind": (MUON, (0, 50, 0), (10000, 0, 10000)),
    "across, centre in front": (MUON, (0, -50, 0), (10000, 0, 10000)),
    "carbon at the origin": (CARBON, (0, 0, 0), (50000, 0, 0)),
}
# (case, quantity): open issue
KNOWN = {
    **{(case, "z0"): "#361" for case in CASES if case.startswith("towards the beam")},
    # The path is the difference of two nearly equal squares in single precision.
    **{(case, "z0"): "#10" for case in CASES if case.startswith("across")},
    ("carbon at the origin", "d0"): "#362",
    ("carbon at the origin", "phi"): "#362",
}
TOLERANCE = {"d0": 0.01, "z0": 0.01, "phi": 1e-5}


def perigee(charge, vertex, momentum):
    """|d0|, z0 and phi of the analytic helix."""
    (x, y, z), (px, py, pz) = vertex, momentum
    pt = math.hypot(px, py)
    rho = pt / (abs(charge) * FIELD * 0.299792458)
    turn = math.copysign(1, charge)   # a positive particle turns clockwise in a field along +z
    cx, cy = x + turn * rho * py / pt, y - turn * rho * px / pt
    centre = math.hypot(cx, cy)
    # Direction at the point of the circle nearest to the axis; there, the
    # momentum is perpendicular to the line from the axis to the centre.
    phi = math.atan2(turn * cx, -turn * cy)
    # Turning angle from the perigee to the vertex, in (-pi, pi], along the motion.
    angle = turn * (phi - math.atan2(py, px))
    angle = math.atan2(math.sin(angle), math.cos(angle))
    return {"d0": abs(centre - rho), "z0": z - angle * rho * pz / pt, "phi": phi}


def write_hepmc(path):
    lines = ["HepMC::Version 2.06.11", "HepMC::IO_GenEvent-START_EVENT_LISTING"]
    for i, ((pdg, _, mass), vertex, momentum) in enumerate(CASES.values()):
        energy = math.sqrt(sum(p * p for p in momentum) + mass * mass)
        lines += [f"E {i} -1 -1 -1 -1 0 0 1 0 0 0 0", "U MEV MM", "V -1 0 {} {} {} 0 0 1 0".format(*vertex),
                  "P 10001 {} {} {} {} {!r} {!r} 1 0 0 0 0".format(pdg, *momentum, energy, mass)]
    lines.append("HepMC::IO_GenEvent-END_EVENT_LISTING")
    path.write_text("\n".join(lines) + "\n")


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-track-perigee-"))
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    spec = importlib.util.spec_from_file_location("validate_output", cocoa / "util/validate_output.py")
    validate = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = validate   # dataclasses look up their module while it executes
    spec.loader.exec_module(validate)

    # The analytic values of issue #361.
    for x, expected in ((50, -49.99946), (-50, 49.99946)):
        z0 = perigee(1, (x, 0, 0), (10000, 0, 10000))["z0"]
        assert abs(z0 - expected) < 1e-5, (x, z0)

    config = json.loads(re.sub(r"^\s*//.*$", "", (cocoa / "config/config_Wlep.json").read_text(), flags=re.M))
    assert config["Geometry_definition"]["Magnetic_field"] == FIELD
    config["Geometry_definition"]["Kill_particles_entering_calorimeter"] = True   # only the tracks matter
    (output / "config.json").write_text(json.dumps(config))
    for asset in ("tracking_configuration", "pflow_configuration"):
        (output / asset).symlink_to(cocoa / asset, target_is_directory=True)
    write_hepmc(output / "events.hmc")
    (output / "input.mac").write_text(f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {output / 'events.hmc'}\n"
                                      f"/run/beamOn {len(CASES)}\n")
    with (output / "run.log").open("w") as log:
        result = subprocess.run([str(executable), "-c", "config.json", "-m", "input.mac", "-s", "174", "-o", "events.root"],
                                cwd=output, stdout=log, stderr=subprocess.STDOUT, timeout=600)
    assert result.returncode == 0, f"exit {result.returncode}; see {output}"

    data = validate.load(str(output / "events.root"))
    wrong = []
    for event, (name, ((pdg, charge, _), vertex, momentum)) in enumerate(CASES.items()):
        row = {k: data.a[f"track_{k}"][event].to_list() for k in ("pdgid", "in_acceptance", "reconstructed", "d0", "z0", "phi")}
        assert (row["pdgid"], row["in_acceptance"], row["reconstructed"]) == ([pdg], [1], [1]), (name, row)
        for quantity, expected in perigee(charge, vertex, momentum).items():
            stored = row[quantity][0]
            difference = abs(stored) - expected if quantity == "d0" else stored - expected
            if quantity == "phi":
                difference = math.remainder(difference, 2 * math.pi)
            agrees, issue = abs(difference) < TOLERANCE[quantity], KNOWN.get((name, quantity))
            if issue and not agrees:
                print(f"KNOWN ({issue}) {name}: track_{quantity} {stored:.5f}, expected {expected:.5f}", flush=True)
            elif issue:
                wrong.append(f"{name}: track_{quantity} agrees now, remove its KNOWN entry ({issue})")
            elif not agrees:
                wrong.append(f"{name}: track_{quantity} {stored:.5f}, expected {expected:.5f}")
    assert not wrong, wrong
    print(f"PASS signed perigee of {len(CASES)} tracks ({len(KNOWN)} values with open issues)", flush=True)

    with contextlib.redirect_stdout(io.StringIO()):
        c = validate.run_checks(data)
    carbon = list(CASES).index("carbon at the origin")
    assert not c.failures and len(c.known) == 2 and all(
        f"(first at event {carbon}, row 0) (#362)" in k for k in c.known), (c.failures, c.known)
    print("PASS validator: only the carbon track is impossible (#362)", flush=True)
    print("PASS: track perigee", flush=True)


if __name__ == "__main__":
    main()

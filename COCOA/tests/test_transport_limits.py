"""Full-executable regressions for the transport limits on loopers (issue #90).

Run in the COCOA runtime: python COCOA/tests/test_transport_limits.py EXECUTABLE
Requires uproot and numpy. Retains artifacts in a temporary directory.

A 2 MeV electron produced at the origin with no longitudinal momentum circles
on a 1.75 mm helix in the vacuum of the field volume and never reaches
material. Checks:
- with the default limit (1 km) it is killed after just over 1 km inside the
  field volume and counted in RunInfo, while a 1 GeV pi+ in the same run
  is not affected;
- with the limit disabled (0) the 100000-step limit kills it instead, and
  that is counted separately;
- a negative or non-numeric limit stops the run with status 1, and so does an
  explicit JSON null, before any event (issue #193: null was taken as an
  omitted key and silently enabled the 1 km default);
- with track profiling on, the kill line and the track line of the killed
  looper report the same path in the field volume, also with the limit
  disabled (issue #192: the kill line said 0 there);
- RunInfo records the limit in double precision: two limits that differ
  below float precision stay distinct and a tiny positive limit is not
  recorded as 0, the "disabled" value (issue #194).
"""

import copy
import json
import math
import os
from pathlib import Path
import resource
import subprocess
import sys
import tempfile
import time

import numpy as np
import uproot

# uproot's default file source can stall in LCG_109 (#259); read local files directly.
LOCAL = uproot.source.file.MultithreadedFileSource

ELECTRON_MASS = 0.51099895  # MeV
PION_MASS = 139.57039  # MeV


def write_hepmc(path):
    """Event 0: transverse 2 MeV electron at the origin (pz = 0). Event 1: 1 GeV pi+ at eta 0.3."""
    p = 2.0
    pion_p = 1000.0
    theta = 2.0 * math.atan(math.exp(-0.3))
    particles = [
        (11, (p, 0.0, 0.0), ELECTRON_MASS),
        (211, (pion_p * math.sin(theta) * math.cos(0.7), pion_p * math.sin(theta) * math.sin(0.7),
               pion_p * math.cos(theta)), PION_MASS),
    ]
    with open(path, "w") as f:
        f.write("HepMC::Version 2.06.11\nHepMC::IO_GenEvent-START_EVENT_LISTING\n")
        for event, (pdg, (px, py, pz), mass) in enumerate(particles):
            energy = math.sqrt(px * px + py * py + pz * pz + mass * mass)
            f.write(f"E {event} -1 -1.0 -1.0 -1.0 0 0 1 0 0 0 0\nU MEV MM\nV -1 0 0 0 0 0 0 1 0\n")
            f.write(f"P 10001 {pdg} {px:.10e} {py:.10e} {pz:.10e} {energy:.10e} {mass} 1 0 0 0 0\n")
        f.write("HepMC::IO_GenEvent-END_EVENT_LISTING\n")


class Literal(str):
    """A JSON number to be written to the configuration as it is."""


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-transport-limits-"))
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))

    base = json.loads((cocoa / "config/config_minbias.json").read_text())
    for system in ("ECAL", "HCAL"):
        base["Geometry_definition"]["Detector_granularity"]["Number_of_pixels_" + system] = [8, 8, 8]
    base["Fiducial_cuts"]["pt_min_gev"] = 0.0
    hepmc = output / "looper.hmc"
    write_hepmc(hepmc)

    omit = object()   # leave the key out; None writes an explicit JSON null

    def run(name, limit, expected=0, message="Max_charged_track_length_in_field_mm", profile=False):
        folder = output / name
        folder.mkdir()
        for asset in ("tracking_configuration", "pflow_configuration", "macro"):
            (folder / asset).symlink_to(cocoa / asset, target_is_directory=True)
        config = copy.deepcopy(base)
        config["Output_file_path"] = str(folder / "unused.root")
        if limit is not omit:
            config["Geometry_definition"]["Max_charged_track_length_in_field_mm"] = limit
        text = json.dumps(config)
        if isinstance(limit, Literal):   # as written: Python would read 1e-400 as 0
            text = text.replace(json.dumps(limit), str(limit))
        (folder / "config.json").write_text(text)
        macro = folder / "input.mac"
        macro.write_text(f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {hepmc}\n/run/beamOn 2\n")
        command = [str(executable), "-c", str(folder / "config.json"), "-m", str(macro),
                   "-s", "7", "-o", str(folder / "events.root")]
        start = time.monotonic()
        with (folder / "run.log").open("w") as log:
            env = dict(os.environ, COCOA_PROFILE_TRACKS="0.5") if profile else None
            result = subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT, timeout=600, env=env)
        elapsed = time.monotonic() - start
        log_text = (folder / "run.log").read_text(errors="replace")
        if expected:
            assert result.returncode == 1, f"{name}: exit {result.returncode}; see {folder}"
            assert "COCOA: fatal error" in log_text and message in log_text, name
            assert "Event 0 starts" not in log_text, f"{name}: rejected only after events started"
            print(f"PASS {name}: rejected", flush=True)
            return None
        assert result.returncode == 0, f"{name}: exit {result.returncode}; see {folder}"
        with (folder / "validation.log").open("w") as log:
            subprocess.run([sys.executable, str(cocoa / "util/validate_output.py"), str(folder / "events.root")],
                           stdout=log, stderr=subprocess.STDOUT, check=True, timeout=300)
        with uproot.open(folder / "events.root", handler=LOCAL) as f:
            info = f["RunInfo"].arrays(library="np")
            particles = f["Out_Tree"].arrays(["particle_pdgid", "particle_track_length"], library="np")
        info = {key: value[0] for key, value in info.items()}
        lengths = {int(pdg[0]): float(length[0])
                   for pdg, length in zip(particles["particle_pdgid"], particles["particle_track_length"])}
        return info, lengths, elapsed

    def profiled_lengths(name):
        """Field length of every killed track: (kill line, track line), by (event, track ID) (#192)."""
        records = {}
        for line in (output / name / "run.log").read_text(errors="replace").splitlines():
            if line.startswith(("COCOA_PROFILE kill ", "COCOA_PROFILE track ")):
                fields = dict(item.split("=", 1) for item in line.split()[2:] if "=" in item)
                key = (int(fields["event"]), int(fields["track_id"]))
                records.setdefault(key, {})[line.split()[1]] = float(fields["field_length_mm"])
        killed = {key: r for key, r in records.items() if "kill" in r}
        assert killed and all("track" in r for r in killed.values()), records
        return killed

    def check_profile(name, reason_length):
        killed = profiled_lengths(name)
        for key, r in killed.items():
            assert r["kill"] > 0 and abs(r["kill"] - r["track"]) <= 1e-5 * r["track"], (name, key, r)
        lengths = [r["kill"] for r in killed.values()]
        assert all(reason_length(x) for x in lengths), (name, lengths)
        print(f"PASS {name}: kill and track lines agree on the field path ({', '.join(f'{x / 1e3:.1f} m' for x in lengths)})",
              flush=True)

    # Default limit: the looper dies after just over 1 km, the pion is untouched.
    info, lengths, elapsed = run("default", omit, profile=True)
    assert np.isclose(info["max_charged_track_length_in_field_mm"], 1.0e6), info
    assert info["n_tracks_killed_field_length"] == 1, info
    assert info["n_tracks_killed_step_limit"] == 0, info
    assert 0 < info["killed_field_length_ekin_mev"] <= 1.6, info  # T(2 MeV/c) = 1.55 MeV
    assert 1.0e6 < lengths[11] < 1.01e6, lengths
    assert lengths[211] < 1.0e4, lengths
    print(f"PASS default: looper killed after {lengths[11] / 1e3:.1f} m and counted ({elapsed:.0f} s)", flush=True)
    check_profile("default", lambda x: 1.0e6 < x < 1.01e6)

    # Limit disabled: only the step limit stops the looper.
    info, lengths, elapsed_off = run("disabled", 0, profile=True)
    assert info["max_charged_track_length_in_field_mm"] == 0, info
    assert info["n_tracks_killed_field_length"] == 0, info
    assert info["n_tracks_killed_step_limit"] == 1, info
    assert lengths[11] > 1.0e7, lengths
    print(f"PASS disabled: step limit killed the looper after {lengths[11] / 1e6:.1f} km ({elapsed_off:.0f} s)",
          flush=True)
    check_profile("disabled", lambda x: x > 1.0e7)

    # The limit is recorded as used (#194): distinct below float precision,
    # and a tiny positive limit is active, not 0.
    recorded = {}
    for name, limit in (("limit_a", 1000.0000001), ("limit_b", 1000.0000002), ("limit_tiny", 1e-50)):
        info, _, _ = run(name, limit)
        recorded[name] = info["max_charged_track_length_in_field_mm"]
        assert recorded[name] == limit, (name, recorded[name], limit)
        assert info["n_tracks_killed_field_length"] >= 1, (name, info["n_tracks_killed_field_length"])
    assert recorded["limit_a"] != recorded["limit_b"] and recorded["limit_tiny"] > 0, recorded
    print(f"PASS RunInfo limit in double precision: {float(recorded['limit_a'])!r}, {float(recorded['limit_b'])!r}, "
          f"{float(recorded['limit_tiny'])!r} mm", flush=True)

    run("negative", -1.0, expected=1)
    run("string", "10 m", expected=1)
    # Too small for a double: read as 0, they switched the limit off (#289).
    for name, literal in (("underflow", "1e-400"), ("underflow_negative", "-1e-400")):
        run(name, Literal(literal), expected=1,
            message=f"'Geometry_definition.Max_charged_track_length_in_field_mm' is {literal}, which is too small")
    run("null", None, expected=1,
        message="'Geometry_definition.Max_charged_track_length_in_field_mm' is null; omit the key to use its default")
    print("PASS: transport limits", flush=True)


if __name__ == "__main__":
    main()

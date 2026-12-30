"""Exercise HepMC failure exits through the full COCOA executable.

Run after building COCOA, in its runtime environment:
    python COCOA/tests/test_hepmc_cli.py COCOA/build/COCOA [output_dir]
Only the Python standard library is needed. Artifacts are retained in
output_dir if given (it must not exist yet), otherwise in a new directory
under $TMPDIR.
"""

import concurrent.futures
import copy
import json
from pathlib import Path
import resource
import subprocess
import sys
import tempfile


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    if len(sys.argv) > 2:
        output = Path(sys.argv[2]).resolve()
        output.mkdir(parents=True)
    else:
        output = Path(tempfile.mkdtemp(prefix="cocoa-hepmc-cli-"))
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    config = json.loads((cocoa / "config/config_minbias.json").read_text())
    for system in ("ECAL", "HCAL"):
        config["Geometry_definition"]["Detector_granularity"][
            f"Number_of_pixels_{system}"
        ] = [8, 8, 8]
    config["Save_geometry_json"] = config["Save_geometry_gdml"] = False
    fixture = cocoa / "tests/fixtures/photon.hmc"
    fixture_lines = fixture.read_text().splitlines(keepends=True)
    bad_commands = {
        "pythia_init_bad_argument": "/generator/pythia8/init proton 2212 9000",
        "pythia_init_missing_argument": "/generator/pythia8/init 2212 2212",
        "pythia_unknown_command": "/generator/pythia8/noSuchCommand",
    }

    # Without --seed the seed is the current time (~1.8e9), above Pythia's
    # maximum Random:seed of 900000000; it must be mapped, not rejected.
    seed_args = {
        "valid_default_seed": [],
        "pythia_default_seed": [],
        "pythia_large_seed": ["--seed", "1800000000"],
    }

    # The fixture's event twice; the second time its V record lacks the counts.
    event = fixture_lines[2:-1]
    bad_second = fixture_lines[:-1] + ["V -1 0 0 0 0\n" if line.startswith("V ") else line for line in event] + fixture_lines[-1:]
    bad_line = bad_second.index("V -1 0 0 0 0\n")

    def run(case):
        name, contents, events, diagnostic = case
        folder = output / name
        folder.mkdir()
        for asset in ("tracking_configuration", "pflow_configuration", "macro"):
            (folder / asset).symlink_to(cocoa / asset, target_is_directory=True)
        local = copy.deepcopy(config)
        local["Output_file_path"] = str(folder / "events.root")
        (folder / "config.json").write_text(json.dumps(local))
        source = fixture
        if name not in ("valid", "valid_default_seed", "exhausted") and not name.startswith("pythia_"):
            source = folder / "input.hmc"
            if contents is not None:
                source.write_text(contents)
        macro = folder / "case.mac"
        commands = (
            f"/generator/select hepmcAscii\n"
            f"/generator/hepmcAscii/open {source}\n/run/beamOn {events}\n"
        )
        if name.startswith("pythia_"):
            commands = (cocoa / "macro/Pythia8/minimum_bias.in").read_text()
            commands = commands.replace("/run/beamOn 1000", f"/run/beamOn {events}")
            if name == "pythia_bad_init":
                commands = commands.replace("Beams:eCM = 14000.", "Beams:eCM = 1.0")
                commands = commands.replace("/init 2212 2212 14000.", "/init 2212 2212 1.0")
            elif name == "pythia_bad_setting":
                commands = "/generator/pythia8/read COCOA:unknownSetting = on\n" + commands
            elif name == "pythia_next_failure":
                commands = (
                    "/generator/select pythia8\n"
                    "/generator/pythia8/QuarkGluon 22122212\n/run/beamOn 1\n"
                )
            elif name == "pythia_missing_mode":
                commands = commands.replace("/generator/pythia8/QuarkGluon 22122212", "")
            elif name == "pythia_missing_ranges":
                commands = "/generator/select pythia8\n/generator/pythia8/QuarkGluon 211\n/run/beamOn 1\n"
            elif name in bad_commands:
                # A command Geant4 rejects after a valid initialization must
                # stop the run instead of leaving the previous setup in place.
                commands = commands.replace(
                    f"/run/beamOn {events}", f"{bad_commands[name]}\n/run/beamOn {events}")
        macro.write_text(commands)
        with (folder / "run.log").open("w") as log:
            result = subprocess.run(
                [str(executable), "--config", str(folder / "config.json"),
                 "--macro", str(macro)] + seed_args.get(name, ["--seed", "1"]),
                cwd=folder, stdout=log, stderr=subprocess.STDOUT, timeout=120,
            )
        text = (folder / "run.log").read_text(errors="replace")
        if diagnostic is None:
            assert result.returncode == 0, f"{name}: exit {result.returncode}; {folder}"
            assert (folder / "events.root").stat().st_size > 0, name
        else:
            assert result.returncode != 0, f"{name}: incorrectly reported success"
            assert result.returncode not in (-11, 139), f"{name}: segmentation fault"
            # A diagnosed failure exits cleanly with status 1, not via abort().
            assert result.returncode == 1, f"{name}: exit {result.returncode}, expected 1; {folder}"
            assert "COCOA: fatal error:" in text, f"{name}: missing fatal-error report; {folder}"
            assert diagnostic in text, f"{name}: missing diagnostic; {folder}"
        record = {"case": name, "exit_code": result.returncode, "passed": True}
        (folder / "result.json").write_text(json.dumps(record, indent=2))
        print(f"PASS {name}: exit {result.returncode}", flush=True)
        return record

    cases = [
        ("valid", None, 1, None),
        ("missing", None, 1, "Cannot open HepMC input file"),
        ("empty", "", 1, "Cannot read requested HepMC event"),
        ("malformed", "not a HepMC event\n", 1, "Cannot read requested HepMC event"),
        ("exhausted", None, 2, "Cannot read requested HepMC event"),
        ("cyclic", (cocoa / "tests/fixtures/cyclic.hmc").read_text(), 1,
         "Cyclic HepMC ancestry"),
        # The file ends before the vertex's second particle. HepMC2 itself
        # accepts this event and drops the particle.
        ("truncated_particle", "".join(fixture_lines[:6]), 1, "is incomplete"),
        # The file ends before the event's only vertex. HepMC2 itself hangs.
        ("truncated_vertex", "".join(fixture_lines[:4]), 1, "is incomplete"),
        ("malformed_second_event", "".join(bad_second), 2, f"has a malformed V record at line {bad_line + 1}"),
        ("valid_default_seed", None, 1, None),
        ("pythia_valid", None, 2, None),
        ("pythia_default_seed", None, 1, None),
        ("pythia_large_seed", None, 1, None),
        ("pythia_bad_setting", None, 1, "Invalid Pythia setting"),
        ("pythia_bad_init", None, 1, "Pythia initialization failed"),
        ("pythia_next_failure", None, 1, "Pythia pp event generation failed"),
        ("pythia_missing_mode", None, 1, "Pythia generation mode is not configured"),
        ("pythia_missing_ranges", None, 1, "Invalid or incomplete Pythia single-particle ranges"),
        ("pythia_init_bad_argument", None, 1, "macro command failed (parameter unreadable or missing)"),
        ("pythia_init_missing_argument", None, 1, "macro command failed (parameter unreadable or missing)"),
        ("pythia_unknown_command", None, 1, "macro command failed (command not found)"),
    ]
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        results = list(pool.map(run, cases))
    (output / "results.json").write_text(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()

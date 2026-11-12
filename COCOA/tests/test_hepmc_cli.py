"""Exercise HepMC failure exits through the full COCOA executable.

Run after building COCOA, in its runtime environment:
    python COCOA/tests/test_hepmc_cli.py COCOA/build/COCOA
Only the Python standard library is needed. Artifacts are retained in /tmp.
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
        if name != "valid" and name != "exhausted":
            source = folder / "input.hmc"
            if contents is not None:
                source.write_text(contents)
        macro = folder / "case.mac"
        macro.write_text(
            f"/generator/select hepmcAscii\n"
            f"/generator/hepmcAscii/open {source}\n/run/beamOn {events}\n"
        )
        with (folder / "run.log").open("w") as log:
            result = subprocess.run(
                [str(executable), "--config", str(folder / "config.json"),
                 "--macro", str(macro), "--seed", "1"],
                cwd=folder, stdout=log, stderr=subprocess.STDOUT, timeout=120,
            )
        text = (folder / "run.log").read_text(errors="replace")
        if diagnostic is None:
            assert result.returncode == 0, f"{name}: exit {result.returncode}; {folder}"
            assert (folder / "events.root").stat().st_size > 0, name
        else:
            assert result.returncode != 0, f"{name}: incorrectly reported success"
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
    ]
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        results = list(pool.map(run, cases))
    (output / "results.json").write_text(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()

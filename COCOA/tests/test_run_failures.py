"""Failed runs must exit non-zero.

Run in the COCOA runtime: python COCOA/tests/test_run_failures.py EXECUTABLE
Requires uproot. Retains artifacts in a temporary directory.

Checks, each with exit status 1 and a "COCOA: fatal error" message:
- an output path in a missing, read-only or non-searchable directory, a directory as output
  path, or a read-only existing output file, all before any event;
- missing tracking or particle-flow tables in the working directory;
- a ROOT write failure during the run (file-size limit standing in for a
  full disk);
and that a valid run still exits with 0 and writes Out_Tree.
"""

import copy
import json
import os
from pathlib import Path
import resource
import signal
import subprocess
import sys
import tempfile
import time

import uproot


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-run-failures-"))
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))

    config = json.loads((cocoa / "config/config_default.json").read_text())
    for system in ("ECAL", "HCAL"):
        config["Geometry_definition"]["Detector_granularity"]["Number_of_pixels_" + system] = [8, 8, 8]
    config_path = output / "config.json"
    config_path.write_text(json.dumps(config))
    macro = output / "photon.mac"
    macro.write_text(f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {cocoa / 'tests/fixtures/photon.hmc'}\n"
                     "/run/beamOn 1\n")

    def workdir(name, assets=("tracking_configuration", "pflow_configuration")):
        folder = output / name
        folder.mkdir()
        for asset in assets:
            (folder / asset).symlink_to(cocoa / asset, target_is_directory=True)
        return folder

    def run(folder, out_path, preexec_fn=None, timeout=600):
        start = time.monotonic()
        result = subprocess.run([str(executable), "-c", str(config_path), "-m", str(macro), "-o", str(out_path)],
                                cwd=folder, capture_output=True, text=True, timeout=timeout, preexec_fn=preexec_fn)
        return result, time.monotonic() - start

    def expect_failure(name, result, fragment, before_events=True):
        text = result.stdout + result.stderr
        assert result.returncode == 1, f"{name}: exit {result.returncode}:\n{text[-1500:]}"
        assert "COCOA: fatal error" in text and fragment in text, f"{name}: message lacks {fragment!r}:\n{text[-1500:]}"
        if before_events:
            assert "Event 0 starts" not in text, f"{name}: events were simulated before the failure"

    # --- Output path problems, detected before the geometry is built ------------
    folder = workdir("missing_dir")
    result, seconds = run(folder, output / "does/not/exist/out.root")
    expect_failure("missing directory", result, "does not exist")
    assert seconds < 60, f"missing directory detected only after {seconds:.0f} s"
    print(f"PASS missing output directory: rejected after {seconds:.1f} s", flush=True)

    folder = workdir("is_dir")
    (folder / "out.root").mkdir()
    result, _ = run(folder, folder / "out.root")
    expect_failure("directory as output", result, "is a directory")
    print("PASS output path is a directory: rejected", flush=True)

    if os.geteuid() != 0:   # permissions do not apply to root
        folder = workdir("read_only_dir")
        locked = folder / "locked"
        locked.mkdir()
        locked.chmod(0o500)
        result, _ = run(folder, locked / "out.root")
        locked.chmod(0o700)
        expect_failure("read-only directory", result, "is not writable")
        print("PASS read-only output directory: rejected", flush=True)

        # Writable but not searchable: a file cannot be created in it either.
        folder = workdir("write_only_dir")
        locked = folder / "locked"
        locked.mkdir()
        locked.chmod(0o200)
        result, seconds = run(folder, locked / "out.root")
        locked.chmod(0o700)
        expect_failure("write-only directory", result, "is not writable")
        assert seconds < 60, f"write-only directory detected only after {seconds:.0f} s"
        print(f"PASS write-only (non-searchable) output directory: rejected after {seconds:.1f} s", flush=True)

        folder = workdir("read_only_file")
        existing = folder / "out.root"
        existing.write_text("")
        existing.chmod(0o400)
        result, _ = run(folder, existing)
        expect_failure("read-only file", result, "exists and is not writable")
        print("PASS read-only existing output file: rejected", flush=True)

    # --- Missing tables in the working directory -------------------------------
    for missing in ("tracking_configuration", "pflow_configuration"):
        present = [a for a in ("tracking_configuration", "pflow_configuration") if a != missing]
        folder = workdir("no_" + missing, present)
        result, _ = run(folder, folder / "out.root")
        expect_failure("no " + missing, result, f"cannot open ./{missing}/")
        assert not (folder / "out.root").exists(), f"no {missing}: output file created"
        print(f"PASS missing {missing}: rejected, no output file", flush=True)

    # --- Write failure during the run --------------------------------------------
    def limit_file_size():
        signal.signal(signal.SIGXFSZ, signal.SIG_IGN)   # writes then fail with EFBIG
        resource.setrlimit(resource.RLIMIT_FSIZE, (2000, 2000))

    folder = workdir("write_failure")
    result, _ = run(folder, folder / "out.root", preexec_fn=limit_file_size)
    expect_failure("write failure", result, "the file is incomplete", before_events=False)
    print("PASS ROOT write failure during the run: exit 1", flush=True)

    # --- A valid run still succeeds -------------------------------------------------
    folder = workdir("valid")
    result, _ = run(folder, folder / "out.root")
    assert result.returncode == 0, result.stdout[-1500:] + result.stderr[-1500:]
    assert uproot.open(folder / "out.root")["Out_Tree"].num_entries == 1
    print("PASS valid run: exit 0, Out_Tree written", flush=True)


if __name__ == "__main__":
    main()

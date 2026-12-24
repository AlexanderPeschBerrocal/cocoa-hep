"""Failed runs must exit non-zero.

Run in the COCOA runtime: python COCOA/tests/test_run_failures.py EXECUTABLE
Requires uproot. Retains artifacts in a temporary directory.

Checks, each with exit status 1 and a "COCOA: fatal error" message:
- an output path in a missing, read-only or non-searchable directory, a directory as output
  path, or a read-only existing output file, all before any event;
- an output name that ROOT reads as a URL ('?options', '#anchor', 'file:'), so
  that another file would be written than the one checked (issue #181): a
  read-only file stays untouched and no file is created;
- a geometry JSON or GDML file in a missing, read-only or non-searchable
  directory, a directory or a read-only file at its path, or no path at all
  (issue #346: the GDML export aborted without naming the file);
- missing tracking or particle-flow tables in the working directory, and
  empty, header-only or malformed tracking tables (issue #182), with no output
  file;
- a ROOT write failure during the run (file-size limit standing in for a
  full disk);
and that a valid run still exits with 0 and writes Out_Tree.
"""

import copy
import json
import os
import shutil
from pathlib import Path
import resource
import signal
import subprocess
import sys
import tempfile
import time

import uproot

# uproot's default file source can stall in LCG_109 (#259); read local files directly.
LOCAL = uproot.source.file.MultithreadedFileSource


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

    # --- Geometry export paths (issue #346) ------------------------------------------
    # An unwritable GDML path aborted (exit 134) without naming the file.
    def run_geometry(name, kind, path, prepare=None, only_check=False, out_path=None):
        folder = workdir(f"geometry_{kind}_{name}")
        changed = copy.deepcopy(config)
        changed[f"Save_geometry_{kind}"] = True
        if path is not None:
            changed[f"Geometry_{kind}_path"] = str(folder / path)
        if only_check:
            changed["Output_file_path"] = ""
            changed["Geometry_definition"]["Check_Geometry_overlap_only"] = True
        (folder / "config.json").write_text(json.dumps(changed))
        if prepare:
            prepare(folder)
        command = [str(executable), "-c", str(folder / "config.json"), "-m", str(macro)]
        if not only_check:
            command += ["-o", str(out_path or folder / "out.root")]
        result = subprocess.run(command, cwd=folder, capture_output=True, text=True, timeout=600)
        return folder, result

    def read_only(folder, name="locked", mode=0o500):
        (folder / name).mkdir()
        (folder / name).chmod(mode)

    def protected_file(folder):
        (folder / "geometry.out").write_text("sentinel\n")
        (folder / "geometry.out").chmod(0o400)

    # name: (path, preparation, message, only the overlap check)
    failures = {
        "missing_dir": ("missing/geometry.out", None, "does not exist", False),
        "missing_dir_check_only": ("missing/geometry.out", None, "does not exist", True),
        "parent_is_file": ("config.json/geometry.out", None, "does not exist", False),
        "is_dir": ("geometry.out", lambda folder: (folder / "geometry.out").mkdir(), "is a directory", False),
        # Not visible before the export: the failure of the writer itself.
        "dangling_link": ("geometry.out", lambda folder: (folder / "geometry.out").symlink_to(folder / "missing/target"),
                          "", False),
    }
    if os.geteuid() != 0:
        failures["read_only_dir"] = ("locked/geometry.out", read_only, "is not writable", False)
        failures["write_only_dir"] = ("locked/geometry.out", lambda folder: read_only(folder, mode=0o200),
                                      "is not writable", False)
        failures["read_only_file"] = ("geometry.out", protected_file, "exists and is not writable", False)
    for kind in ("json", "gdml"):
        for name, (path, prepare, fragment, only_check) in failures.items():
            folder, result = run_geometry(name, kind, path, prepare, only_check)
            if (folder / "locked").is_dir():
                (folder / "locked").chmod(0o700)
            expect_failure(f"{kind} {name}", result, fragment)
            text = result.stdout + result.stderr
            message = text[text.index("COCOA: fatal error"):]
            assert str(folder / path) in message, f"{kind} {name}: path not named:\n{message}"
            if name != "dangling_link":
                assert f"geometry {kind.upper()} output" in message, message
                assert "Checking overlaps" not in text and "GeometryMaterialWriter" not in text, f"{name}: geometry built"
            assert not (folder / "out.root").exists(), f"{kind} {name}: ROOT output written"
            if name == "read_only_file":
                assert (folder / path).read_text() == "sentinel\n", f"{kind}: read-only file replaced"
        # No path at all, and valid exports: a new file, an existing one (also
        # write-only), and a name derived from the ROOT output.
        _, result = run_geometry("no_path", kind, None, only_check=True)
        expect_failure(f"{kind} no path", result, f"no path for the geometry {kind} file")

        def existing(folder, mode=0o600):
            (folder / "geometry.out").write_text("old\n")
            (folder / "geometry.out").chmod(mode)
        for name, path, prepare in (("new", "geometry.out", None), ("existing", "geometry.out", existing),
                                    ("write_only", "geometry.out", lambda folder: existing(folder, 0o200)),
                                    ("derived", None, None)):
            folder, result = run_geometry(name, kind, path, prepare)
            assert result.returncode == 0, f"{kind} {name}: {(result.stdout + result.stderr)[-1500:]}"
            written = folder / (path or f"out.geometry.{kind}")
            written.chmod(0o600)
            assert written.stat().st_size > 10000 and (folder / "out.root").exists(), f"{kind} {name}: {written}"
        print(f"PASS geometry {kind.upper()} export: {len(failures) + 1} unwritable paths rejected with the path named, "
              "4 valid paths written", flush=True)

    # The GDML export deletes an existing file, so a pipe or device is refused.
    folder, result = run_geometry("fifo", "gdml", "geometry.out", lambda folder: os.mkfifo(folder / "geometry.out"))
    expect_failure("gdml fifo", result, "is not a regular file")
    assert (folder / "geometry.out").is_fifo(), "pipe replaced"
    print("PASS geometry GDML export to a pipe: rejected", flush=True)

    # --- Output names ROOT reads as URLs (issue #181) ----------------------------
    folder = workdir("url_output")
    sentinels = {}
    if os.geteuid() != 0:
        protected = folder / "protected.root"
        protected.write_text("sentinel\n")
        protected.chmod(0o400)
        sentinels[protected] = protected.stat()
    for name in ("protected.root?reproducible", "new.root?reproducible", "new.root#anchor", "file:new.root"):
        result, seconds = run(folder, name)
        expect_failure(name, result, "is not a plain local file name")
        assert seconds < 60, f"{name}: rejected only after {seconds:.0f} s"
    for path, before in sentinels.items():
        after = path.stat()
        assert path.read_text() == "sentinel\n" and after.st_mode == before.st_mode, f"{path} was modified"
    created = sorted(p.name for p in folder.iterdir() if p.name.startswith("new"))
    assert not created, f"files created: {created}"
    print("PASS output names with ?options, #anchor or file: rejected; read-only file untouched", flush=True)

    # --- Missing tables in the working directory -------------------------------
    for missing in ("tracking_configuration", "pflow_configuration"):
        present = [a for a in ("tracking_configuration", "pflow_configuration") if a != missing]
        folder = workdir("no_" + missing, present)
        result, _ = run(folder, folder / "out.root")
        expect_failure("no " + missing, result, f"cannot open ./{missing}/")
        assert not (folder / "out.root").exists(), f"no {missing}: output file created"
        print(f"PASS missing {missing}: rejected, no output file", flush=True)

    # --- Invalid tracking tables (issues #182, #270) -----------------------------------
    efficiency = "reconstruction_efficiency.csv"
    bad_tables = [
        ("empty", efficiency, "", "the file is empty"),
        ("header_only", efficiency, "pt_min,reco eff\n", "the file has no data rows"),
        ("no_header", efficiency, "0,1.0\n700,0.5\n", "line 1: '0' is a number, but the first line must be a header"),
        ("trailing_comma", efficiency, "pt_min,reco eff\n0,1.0,\n700,0.5\n", "line 2: expected 2 columns, found 3"),
        ("overflow", "d0_resolution.csv", "pt_min,sigma d0\n0,1e40\n", "line 2: value 1e40 is outside the range of a float"),
        ("columns", efficiency, "pt_min,reco eff\n0,1.0\n700,1.0,3\n", "line 3: expected 2 columns, found 3"),
        ("text", efficiency, "pt_min,reco eff\n0,1.0\n700,high\n", "line 3: 'high' is not a finite number"),
        ("nan", efficiency, "pt_min,reco eff\n0,nan\n", "line 2: 'nan' is not a finite number"),
        ("order", efficiency, "pt_min,reco eff\n700,1.0\n0,1.0\n", "bin edges must increase"),
        ("range", efficiency, "pt_min,reco eff\n0,1.5\n", "value 1.5 at edge 0 must be in [0, 1]"),
        ("negative_sigma", "d0_resolution.csv", "pt_min,sigma d0\n100,-0.5\n", "value -0.5 at edge 100 must be >= 0"),
    ]
    for name, table, content, fragment in bad_tables:
        folder = workdir("table_" + name, ("pflow_configuration",))
        shutil.copytree(cocoa / "tracking_configuration", folder / "tracking_configuration")
        (folder / "tracking_configuration" / table).write_text(content)
        result, _ = run(folder, folder / "out.root")
        expect_failure("table " + name, result, f"invalid calibration table ./tracking_configuration/{table}")
        expect_failure("table " + name, result, fragment)
        assert not (folder / "out.root").exists(), f"table {name}: output file created"
    # PFlow templates (issue #32): a negative width, a repeated and a missing bin.
    mean, std = "pflow_mean_template.csv", "pflow_std_template.csv"
    shipped = (cocoa / "pflow_configuration" / std).read_text().splitlines(keepends=True)
    bad_templates = [
        ("negative_width", std, "0,0,0,-1\n", "line 1: value -1 at edge 0, 0, 0 must be >= 0"),
        ("duplicate", mean, "x,y,z,mean\n0,0,0,0.4\n0,0,0,0.9\n", "line 3: the same bin edges as line 2"),
        ("first_row_missing", std, "".join(shipped[1:]), "no row for the bin edges 0, 0, 0"),
        ("template_comma", mean, "0,0,0,0.4,\n", "line 1: expected 4 columns, found 5"),
    ]
    for name, table, content, fragment in bad_templates:
        folder = workdir("template_" + name, ("tracking_configuration",))
        shutil.copytree(cocoa / "pflow_configuration", folder / "pflow_configuration")
        (folder / "pflow_configuration" / table).write_text(content)
        result, _ = run(folder, folder / "out.root")
        expect_failure("template " + name, result, f"invalid calibration table ./pflow_configuration/{table}")
        expect_failure("template " + name, result, fragment)
        assert not (folder / "out.root").exists(), f"template {name}: output file created"
    print(f"PASS invalid PFlow templates ({len(bad_templates)} cases): rejected before events, no output file", flush=True)
    print(f"PASS invalid tracking tables ({len(bad_tables)} cases): rejected before events, no output file", flush=True)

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
    assert uproot.open(folder / "out.root", handler=LOCAL)["Out_Tree"].num_entries == 1
    print("PASS valid run: exit 0, Out_Tree written", flush=True)

    # A relative output name and a table with CRLF line ends and a blank line.
    folder = workdir("valid_relative", ("pflow_configuration",))
    shutil.copytree(cocoa / "tracking_configuration", folder / "tracking_configuration")
    (folder / "tracking_configuration" / efficiency).write_text("pt_min,reco eff\r\n0,1.0\r\n\r\n700,1.0\r\n")
    result, _ = run(folder, "./out.root")
    assert result.returncode == 0, result.stdout[-1500:] + result.stderr[-1500:]
    with uproot.open(folder / "out.root", handler=LOCAL) as f:
        assert f["Out_Tree"].num_entries == 1 and f["RunInfo"]["output_path"].array(library="np")[0] == "./out.root"
    print("PASS valid run with relative output name and CRLF table: exit 0", flush=True)


if __name__ == "__main__":
    main()

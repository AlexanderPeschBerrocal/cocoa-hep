"""Full-executable regressions for run inputs (issues #149-#152, #100, #114, #157, #267, #268, #309, #317).

Run in the COCOA runtime: python COCOA/tests/test_input_checks.py EXECUTABLE
Requires uproot. Retains artifacts in a temporary directory.

Every case runs the executable with config_default.json (reduced calorimeter
segmentation) and a one-photon HepMC macro, or a variant of them. Each case is
reported as PASS or FAIL; the test fails if any case fails.

#149, an output path that names an input or another output stops the run with
status 1 before any file is written, and the input keeps its checksum:
- -o equal to -c; -o a relative alias of the macro (sub/../input.mac); -o a
  symbolic link to the configuration; -o a hard link to the --input HepMC
  file; -o the HepMC file opened by the macro;
- Geometry_json_path equal to the ROOT output; Geometry_json_path equal to the
  -g variation file;
- an old ROOT output of an earlier job is still replaced (status 0).
#150, only the command itself selects an override or a run:
- "/control/echo next # /run/beamOn 1" is an echo: with --nevents 1 and
  without, the run stops with status 1 (no /run/beamOn) and writes no ROOT
  file; so does a macro holding only "# no events";
- "/run/beamOn 1   # one event" is applied as "/run/beamOn 1"; with
  --nevents 1, "/run/beamOn 5 # five" runs one event;
- an echo whose text contains /generator/hepmcAscii/open is kept with --input;
- "/run/beamOn 0" and --nevents 0 are setup-only runs: status 0, a message,
  no ROOT file.
#151, --nevents and --seed must be whole integers (--nevents >= 0): 1e3, ten,
  -1, 5.2 and 12abc stop the run with status 1 and a message.
#152, the configuration and a variation file are parsed strictly: a repeated
  key, text after the closing brace and a second object stop the run with
  status 1; comments are accepted, and the shipped variations B0-B4 and
  example_no_services are read.
#100, a second /run/beamOn with events stops the run with status 1 (the run
  recreates the ROOT file: before, only the last run's events were kept, with
  status 0); /run/beamOn 0 before or after the run is accepted.
#114, Type_of_running must be a supported mode: "Standrad" (with a
  suggestion) and "PFlow_debug_E_p_templat" stop the run with status 1 before
  any event; without the key the run is Standard (full event tables).
#157, Detector_Geantino needs the geantino gun: a HepMC photon stops the run
  with status 1 (before: an all-zero scan row at eta = phi = 0); two gun
  events give non-zero scan rows.
#317, that check comes before the ROOT output is opened: with HepMC (also
  selected by a nested macro) and with Pythia8, an existing output keeps its
  checksum and a fresh destination stays absent.
#267, the runtime tracking and PFlow tables are inputs: -o naming the
  efficiency table, the d0 resolution table or an alias of a PFlow template,
  and a geometry JSON at a table's path, stop the run with status 1 and every
  table keeps its checksum (the cases use copies of the tables).
#268, ROOT would expand environment variables and '~' in the output path
  after the checks: -o '$VAR.root' with VAR set (the target is a read-only
  file), with VAR unset, and -o '~/out.root' stop the run with status 1; the
  read-only file keeps its contents and permissions, nothing else is written.
#309 (with #297 and #310), nested macros are expanded and checked before the
  run; the HepMC input copy keeps its checksum in every rejected case:
- a HepMC file opened in a nested macro, a name with a blank and a nested
  macro are inputs: -o naming them stops the run with status 1; so does -o
  naming the reader's default file for an open command without a name (only
  the reader sees that name); with distinct paths the nested macro runs, and
  macro_applied lists its commands instead of /control/execute;
- two runs of one outer macro whose nested macro opens different files differ
  in macro_applied and run_key, macro_text stays the outer macro;
- --input replaces the nested open (a missing file stops the run before any
  output, a valid one is read and recorded); --input without any open command
  is rejected;
- --nevents 0 with a nested /run/beamOn 1, also followed by /run/beamOn 0, is
  a setup-only run without a ROOT file; --nevents 2 runs two events instead of
  the nested one; a nested run followed by a second run is still rejected;
- aliases, quoted file names, /control/loop, /control/foreach,
  /control/macroPath, /run/beamOn with a per-event macro, a macro that
  executes itself and a missing nested macro stop the run with status 1 and
  no ROOT file;
- review of #309: the reader's default xxx.dat (open without a name, or a
  HepMC run without open) keeps its checksum against -o and a geometry JSON;
  /control/ifBatch, /control/doifBatch, "//" in a command path and
  /control/cd are rejected with --nevents 0 and no ROOT file; --input with
  the open only after the run, or without a HepMC run, and --input names with
  repeated blanks, braces or quotes are rejected; a directory as nested macro
  is rejected, an empty nested macro runs.
"""

from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import re
import resource
import shutil
import stat
import subprocess
import sys
import tempfile

import uproot


# uproot's default file source can stall in LCG_109 (see #332).
LOCAL = uproot.source.file.MultithreadedFileSource


def md5(path):
    return hashlib.md5(Path(path).read_bytes()).hexdigest()


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-input-checks-"))
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    config = json.loads(re.sub(r"^\s*//.*$", "", (cocoa / "config/config_default.json").read_text(), flags=re.M))
    for system in ("ECAL", "HCAL"):
        config["Geometry_definition"]["Detector_granularity"]["Number_of_pixels_" + system] = [8, 8, 8]
    config["Save_truth_particle_graph"] = False
    # Comments before and after the object are accepted (#152).
    config_text = "// input-check configuration\n" + json.dumps(config, indent=1) + "\n// end\n"
    photon = cocoa / "tests/fixtures/photon.hmc"

    def macro(last="/run/beamOn 1", hepmc=None):
        return f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {hepmc or photon}\n{last}\n"

    def folder_for(name):
        folder = output / name
        folder.mkdir()
        for asset in ("tracking_configuration", "pflow_configuration", "macro"):
            (folder / asset).symlink_to(cocoa / asset, target_is_directory=True)
        return folder

    def run(folder, args, text=None, mac=None, env=None):
        """Run in folder with config.json and input.mac unless given; return (status, log)."""
        (folder / "config.json").exists() or (folder / "config.json").write_text(text or config_text)
        (folder / "input.mac").exists() or (folder / "input.mac").write_text(mac or macro())
        command = [str(executable), "-c", "config.json", "-m", "input.mac", "-s", "41", *args]
        with (folder / "run.log").open("a") as log:
            result = subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT, timeout=600,
                                    env=dict(os.environ, **(env or {})))
        return result.returncode, (folder / "run.log").read_text(errors="replace")

    def events(path):
        with uproot.open(path, handler=LOCAL) as f:
            return f["Out_Tree"].num_entries, str(f["RunInfo"].arrays(["macro_applied"], library="np")
                                                  ["macro_applied"][0])

    cases = {}

    def case(function):
        cases[function.__name__] = function
        return function

    def rejected(status, log, message):
        assert status == 1, f"exit {status}, expected 1"
        assert message in log, f"message {message!r} missing"

    # ---- #149 ------------------------------------------------------------
    @case
    def collide_config(folder):
        (folder / "config.json").write_text(config_text)
        before = md5(folder / "config.json")
        rejected(*run(folder, ["-o", "config.json"]), "are the same file")
        assert md5(folder / "config.json") == before, "configuration changed"

    @case
    def collide_macro_alias(folder):
        (folder / "sub").mkdir()
        (folder / "input.mac").write_text(macro())
        before = md5(folder / "input.mac")
        rejected(*run(folder, ["-o", "sub/../input.mac"]), "are the same file")
        assert md5(folder / "input.mac") == before, "macro changed"

    @case
    def collide_config_symlink(folder):
        (folder / "config.json").write_text(config_text)
        (folder / "link.root").symlink_to(folder / "config.json")
        before = md5(folder / "config.json")
        rejected(*run(folder, ["-o", "link.root"]), "are the same file")
        assert md5(folder / "config.json") == before, "configuration changed"

    @case
    def collide_input_hardlink(folder):
        shutil.copy(photon, folder / "copy.hmc")
        os.link(folder / "copy.hmc", folder / "hard.root")
        before = md5(folder / "copy.hmc")
        rejected(*run(folder, ["-i", "copy.hmc", "-o", "hard.root"]), "are the same file")
        assert md5(folder / "copy.hmc") == before, "HepMC input changed"

    @case
    def collide_macro_hepmc(folder):
        shutil.copy(photon, folder / "copy.hmc")
        before = md5(folder / "copy.hmc")
        rejected(*run(folder, ["-o", "copy.hmc"], mac=macro(hepmc="copy.hmc")), "are the same file")
        assert md5(folder / "copy.hmc") == before, "HepMC input changed"

    @case
    def collide_json_root(folder):
        variant = dict(config, Save_geometry_json=True, Geometry_json_path="out.root")
        rejected(*run(folder, ["-o", "out.root"], text=json.dumps(variant)), "are the same file")
        assert not (folder / "out.root").exists(), "an output was written"

    @case
    def collide_json_variation(folder):
        (folder / "variation.json").write_text(json.dumps({"name": "plain"}))
        before = md5(folder / "variation.json")
        variant = dict(config, Save_geometry_json=True, Geometry_json_path="variation.json")
        rejected(*run(folder, ["-o", "out.root", "-g", "variation.json"], text=json.dumps(variant)),
                 "are the same file")
        assert md5(folder / "variation.json") == before, "variation file changed"

    @case
    def replace_old_output(folder):
        for _ in range(2):
            status, log = run(folder, ["-o", "out.root"])
            assert status == 0, f"exit {status}"
        assert events(folder / "out.root")[0] == 1

    # ---- #267 ------------------------------------------------------------
    def own_tables(folder):
        """Replace the linked calibration directories by copies; return their checksums."""
        for asset in ("tracking_configuration", "pflow_configuration"):
            (folder / asset).unlink()
            shutil.copytree(cocoa / asset, folder / asset)
        return {path: md5(path) for path in sorted(folder.glob("*_configuration/*.csv"))}

    def tables_unchanged(before):
        for path, checksum in before.items():
            assert path.is_file() and md5(path) == checksum, f"{path.name} changed"

    for name, target in (("efficiency", "tracking_configuration/reconstruction_efficiency.csv"),
                         ("d0", "tracking_configuration/d0_resolution.csv"),
                         ("pflow_alias", "tracking_configuration/../pflow_configuration/pflow_std_template.csv")):
        @case
        def collide_table(folder, target=target):
            before = own_tables(folder)
            rejected(*run(folder, ["-o", target]), "are the same file")
            tables_unchanged(before)
        cases["collide_table_" + name] = cases.pop("collide_table")

    @case
    def collide_table_geometry_json(folder):
        before = own_tables(folder)
        variant = dict(config, Save_geometry_json=True,
                       Geometry_json_path="tracking_configuration/theta_resolution.csv")
        rejected(*run(folder, ["-o", "out.root"], text=json.dumps(variant)), "are the same file")
        tables_unchanged(before)
        assert not (folder / "out.root").exists(), "ROOT output written"

    # ---- #268 ------------------------------------------------------------
    @case
    def output_variable(folder):
        sentinel = folder / "protected.root"
        sentinel.write_bytes(b"sentinel")
        sentinel.chmod(0o400)
        rejected(*run(folder, ["-o", "$COCOA_TEST_OUT.root"], env={"COCOA_TEST_OUT": "protected"}),
                 "would expand to 'protected.root'")
        assert sentinel.read_bytes() == b"sentinel", "read-only file replaced"
        assert stat.S_IMODE(sentinel.stat().st_mode) == 0o400, "permissions changed"
        assert sorted(p.name for p in folder.glob("*.root")) == ["protected.root"], "output written"

    @case
    def output_variable_unset(folder):
        env = {k: v for k, v in os.environ.items() if k != "COCOA_TEST_UNSET"}
        (folder / "config.json").write_text(config_text)
        (folder / "input.mac").write_text(macro())
        with (folder / "run.log").open("w") as log:
            status = subprocess.run([str(executable), "-c", "config.json", "-m", "input.mac", "-s", "41",
                                     "-o", "${COCOA_TEST_UNSET}.root"], cwd=folder, env=env, stdout=log,
                                    stderr=subprocess.STDOUT, timeout=600).returncode
        rejected(status, (folder / "run.log").read_text(errors="replace"), "fail to expand")
        assert not list(folder.glob("*.root")), "output written"

    @case
    def output_tilde(folder):
        # HOME is the case folder, so that nothing is written elsewhere.
        rejected(*run(folder, ["-o", "~/tilde.root"], env={"HOME": str(folder)}),
                 f"would expand to '{folder}/tilde.root'")
        assert not list(folder.rglob("*.root")), "output written"

    # ---- #309 ------------------------------------------------------------
    # Nested macros are expanded and checked before the run; constructs that
    # cannot be resolved before the run are rejected.
    def sample(folder, name="sample.hmc", events=1):
        """A disposable copy of the photon fixture with the given number of events."""
        lines = photon.read_text().splitlines(keepends=True)
        body = lines[2:-1]
        text = "".join(lines[:2])
        for i in range(events):
            text += body[0].replace("E 0 ", f"E {i} ", 1) + "".join(body[1:])
        (folder / name).write_text(text + lines[-1])
        return md5(folder / name)

    nested_child = macro(hepmc="sample.hmc")

    @case
    def nested_open_collides(folder):
        before = sample(folder)
        (folder / "child.mac").write_text(nested_child)
        rejected(*run(folder, ["-o", "sample.hmc"], mac="/control/execute child.mac\n"),
                 "HepMC input (child.mac:2) sample.hmc and ROOT output sample.hmc are the same file")
        assert md5(folder / "sample.hmc") == before, "HepMC input changed"

    @case
    def alias_open(folder):
        before = sample(folder)
        rejected(*run(folder, ["-o", "sample.hmc"],
                      mac="/control/alias file sample.hmc\n" + macro(hepmc="{file}")),
                 "/control/alias is not supported in batch runs")
        assert md5(folder / "sample.hmc") == before, "HepMC input changed"

    @case
    def alias_use(folder):
        before = sample(folder)
        rejected(*run(folder, ["-o", "sample.hmc"], mac=macro(hepmc="{file}")), "aliases ({...})")
        assert md5(folder / "sample.hmc") == before, "HepMC input changed"

    @case
    def spaced_name_collides(folder):
        before = sample(folder, "one file.hmc")
        rejected(*run(folder, ["-o", "one file.hmc"], mac=macro(hepmc="one file.hmc")),
                 "HepMC input (input.mac:2) one file.hmc and ROOT output one file.hmc are the same file")
        assert md5(folder / "one file.hmc") == before, "HepMC input changed"

    @case
    def quoted_name(folder):
        before = sample(folder, "one file.hmc")
        rejected(*run(folder, ["-o", "out.root"], mac=macro(hepmc='"one file.hmc"')),
                 "quoted file names are not supported")
        assert md5(folder / "one file.hmc") == before and not (folder / "out.root").exists()

    # Without a name the open command reopens the reader's current file,
    # initially "xxx.dat"; a HepMC run without any open command reads it too.
    # Both were replaced before the reader could refuse them (review of #309).
    default_open = "/generator/select hepmcAscii\n/generator/hepmcAscii/open\n/run/beamOn 1\n"
    for name, mac, extra, variant in (
            ("open_without_name", default_open, ["-o", "xxx.dat"], None),
            ("run_without_open", "/generator/select hepmcAscii\n/run/beamOn 1\n", ["-o", "xxx.dat"], None),
            ("geometry_json", default_open, ["-o", "out.root"],
             dict(config, Save_geometry_json=True, Geometry_json_path="xxx.dat"))):
        @case
        def default_input(folder, mac=mac, extra=extra, variant=variant):
            before = sample(folder, "xxx.dat")
            rejected(*run(folder, extra, mac=mac, text=variant and json.dumps(variant)),
                     "HepMC input (input.mac:2) xxx.dat and ")
            assert md5(folder / "xxx.dat") == before, "default HepMC input replaced"
            assert not (folder / "out.root").exists(), "ROOT output written"
        cases["default_input_" + name] = cases.pop("default_input")

    @case
    def input_open_after_run(folder):
        sample(folder, "xxx.dat")
        sample(folder)
        rejected(*run(folder, ["-i", "sample.hmc", "-o", "out.root"],
                      mac="/generator/select hepmcAscii\n/run/beamOn 1\n/generator/hepmcAscii/open sample.hmc\n"),
                 "input.mac:2: this HepMC run reads xxx.dat, not the --input file sample.hmc")
        assert not (folder / "out.root").exists(), "ROOT output written"

    @case
    def input_no_hepmc_run(folder):
        sample(folder)
        rejected(*run(folder, ["-i", "sample.hmc", "-o", "out.root"],
                      mac="/generator/hepmcAscii/open sample.hmc\n/generator/select particleGun\n/run/beamOn 1\n"),
                 "the macro runs no HepMC events")
        assert not (folder / "out.root").exists(), "ROOT output written"

    for name, value in (("blanks", "one  file.hmc"), ("alias", "{file}.hmc"), ("quoted", '"sample.hmc"')):
        @case
        def input_name(folder, value=value):
            sample(folder)
            sample(folder, "one file.hmc")
            rejected(*run(folder, ["-i", value, "-o", "out.root"],
                          mac="/control/echo x\n" + macro(hepmc="sample.hmc")),
                     "Geant4 would read this name differently")
            assert not (folder / "out.root").exists(), "ROOT output written"
        cases["input_name_" + name] = cases.pop("input_name")

    @case
    def nested_macro_collides(folder):
        (folder / "child.mac").write_text(nested_child)
        sample(folder)
        before = md5(folder / "child.mac")
        rejected(*run(folder, ["-o", "child.mac"], mac="/control/execute child.mac\n"),
                 "nested macro child.mac and ROOT output child.mac are the same file")
        assert md5(folder / "child.mac") == before, "nested macro changed"

    @case
    def nested_distinct_paths(folder):
        sample(folder)
        (folder / "child.mac").write_text(nested_child)
        status, _ = run(folder, ["-o", "out.root"], mac="/control/execute child.mac\n")
        assert status == 0, f"exit {status}"
        n, applied = events(folder / "out.root")
        assert n == 1 and "/generator/hepmcAscii/open sample.hmc\n" in applied, (n, applied)
        assert "/control/execute" not in applied, applied

    @case
    def nested_provenance(folder):
        # #297: the same outer macro and nested macro name, different inputs.
        keys = []
        for name in ("first.hmc", "second.hmc"):
            sample(folder, name, events=2 if name == "second.hmc" else 1)
            (folder / "inner.mac").write_text(macro(hepmc=name))
            output = name.replace(".hmc", ".root")
            status, _ = run(folder, ["-o", output], mac="/control/execute inner.mac\n")
            assert status == 0, f"exit {status} for {name}"
            n, applied = events(folder / output)
            assert n == 1 and f"/generator/hepmcAscii/open {name}\n" in applied, (name, applied)
            with uproot.open(folder / output, handler=LOCAL) as f:
                info = f["RunInfo"].arrays(["macro_text", "run_key"], library="np")
                assert str(info["macro_text"][0]) == "/control/execute inner.mac\n"
                keys.append(int(info["run_key"][0]))
        assert keys[0] != keys[1], keys

    @case
    def nested_input_missing(folder):
        sample(folder)
        (folder / "child.mac").write_text(nested_child)
        rejected(*run(folder, ["-i", "missing.hmc", "-o", "out.root"], mac="/control/execute child.mac\n"),
                 "Cannot open HepMC input file: missing.hmc")
        assert not (folder / "out.root").exists(), "ROOT output written"

    @case
    def nested_input_override(folder):
        sample(folder)
        sample(folder, "other.hmc", events=2)
        (folder / "child.mac").write_text(nested_child)
        status, _ = run(folder, ["-i", "other.hmc", "-n", "2", "-o", "out.root"],
                        mac="/control/execute child.mac\n")
        assert status == 0, f"exit {status}"
        n, applied = events(folder / "out.root")
        assert n == 2 and "/generator/hepmcAscii/open other.hmc\n" in applied, (n, applied)
        assert "sample.hmc" not in applied, applied

    @case
    def input_without_open(folder):
        rejected(*run(folder, ["-i", str(photon), "-o", "out.root"],
                      mac="/generator/select particleGun\n/run/beamOn 1\n"),
                 "has no /generator/hepmcAscii/open command to apply it to")
        assert not (folder / "out.root").exists(), "ROOT output written"

    # #310: --nevents applies to nested /run/beamOn.
    for name, outer in (("only", "/control/execute child.mac\n"),
                        ("then_setup", "/control/execute child.mac\n/run/beamOn 0\n")):
        @case
        def nested_n0(folder, outer=outer):
            sample(folder)
            (folder / "child.mac").write_text(nested_child)
            status, log = run(folder, ["-n", "0", "-o", "out.root"], mac=outer)
            assert status == 0, f"exit {status}"
            assert "no events requested" in log and not (folder / "out.root").exists()
        cases["nested_n0_" + name] = cases.pop("nested_n0")

    @case
    def nested_n_positive(folder):
        sample(folder, events=2)
        (folder / "child.mac").write_text(nested_child)
        status, _ = run(folder, ["-n", "2", "-o", "out.root"], mac="/control/execute child.mac\n")
        assert status == 0, f"exit {status}"
        n, applied = events(folder / "out.root")
        assert n == 2 and applied.endswith("/run/beamOn 2\n"), (n, applied)

    @case
    def nested_empty_macro(folder):
        (folder / "empty.mac").write_bytes(b"")
        status, _ = run(folder, ["-o", "out.root"], mac="/control/execute empty.mac\n" + macro())
        assert status == 0, f"exit {status}"
        assert events(folder / "out.root")[0] == 1

    @case
    def nested_second_run(folder):
        sample(folder, events=2)
        (folder / "child.mac").write_text(nested_child)
        rejected(*run(folder, ["-o", "out.root"], mac="/control/execute child.mac\n/run/beamOn 1\n"),
                 "a second /run/beamOn with events")

    for name, mac, message in (
            ("loop", "/control/loop child.mac i 0 1 1\n", "/control/loop is not supported in batch runs"),
            ("foreach", "/control/foreach child.mac i a b\n", "/control/foreach is not supported"),
            ("macro_path", "/control/macroPath sub\n/control/execute child.mac\n",
             "/control/macroPath is not supported"),
            ("per_event_macro", macro("/run/beamOn 1 child.mac"), "a macro run for every event"),
            ("self", "/control/execute input.mac\n", "macro input.mac executes itself"),
            ("missing_macro", "/control/execute absent.mac\n", "cannot open macro file absent.mac"),
            ("directory_macro", "/control/execute sub\n" + macro(), "macro sub is a directory"),
            # Review of #309: these ran an event despite --nevents 0.
            ("if_batch", "/control/ifBatch child.mac\n/run/beamOn 0\n", "/control/ifBatch is not supported"),
            ("doif_batch", "/control/doifBatch /run/beamOn 1\n/run/beamOn 0\n",
             "/control/doifBatch is not supported"),
            ("double_slash", "/control//execute child.mac\n/run/beamOn 0\n", "a command path with a repeated '/'"),
            ("cd", "/control/cd /run/\nbeamOn 1\n/run/beamOn 0\n", "/control/cd is not supported")):
        @case
        def unsupported_macro(folder, mac=mac, message=message):
            sample(folder)
            (folder / "child.mac").write_text(nested_child)
            (folder / "sub").mkdir()
            rejected(*run(folder, ["-n", "0", "-o", "out.root"] if "beamOn 0" in mac else ["-o", "out.root"],
                          mac=mac), message)
            assert not (folder / "out.root").exists(), "ROOT output written"
        cases["unsupported_" + name] = cases.pop("unsupported_macro")

    # ---- #150 ------------------------------------------------------------
    echo = "/control/echo next # /run/beamOn 1"

    @case
    def echo_comment_with_n(folder):
        rejected(*run(folder, ["-n", "1", "-o", "out.root"], mac=macro(echo)), "has no /run/beamOn command")
        assert not (folder / "out.root").exists(), "a ROOT file was written"

    @case
    def echo_comment_without_n(folder):
        rejected(*run(folder, ["-o", "out.root"], mac=macro(echo)), "ran no /run/beamOn")
        assert not (folder / "out.root").exists(), "a ROOT file was written"

    @case
    def comment_only_macro(folder):
        rejected(*run(folder, ["-n", "1", "-o", "out.root"], mac="# no events\n"), "has no /run/beamOn command")
        assert not (folder / "out.root").exists(), "a ROOT file was written"

    @case
    def inline_comment_beam(folder):
        status, _ = run(folder, ["-o", "out.root"], mac=macro("/run/beamOn 1   # one event"))
        assert status == 0, f"exit {status}"
        n, applied = events(folder / "out.root")
        assert n == 1 and "/run/beamOn 1\n" in applied, (n, applied)

    @case
    def inline_comment_beam_with_n(folder):
        status, _ = run(folder, ["-n", "1", "-o", "out.root"], mac=macro("/run/beamOn 5 # five"))
        assert status == 0, f"exit {status}"
        n, applied = events(folder / "out.root")
        assert n == 1 and "/run/beamOn 1\n" in applied, (n, applied)

    @case
    def echo_mentions_open(folder):
        text = macro().replace("/run/beamOn", "/control/echo see /generator/hepmcAscii/open\n/run/beamOn")
        status, _ = run(folder, ["-i", str(photon), "-o", "out.root"], mac=text)
        assert status == 0, f"exit {status}"
        assert "/control/echo see /generator/hepmcAscii/open\n" in events(folder / "out.root")[1]

    @case
    def setup_only_macro(folder):
        status, log = run(folder, ["-o", "out.root"], mac=macro("/run/beamOn 0"))
        assert status == 0 and "no events requested" in log, f"exit {status}"
        assert not (folder / "out.root").exists()

    @case
    def setup_only_n0(folder):
        status, log = run(folder, ["-n", "0", "-o", "out.root"])
        assert status == 0 and "no events requested" in log, f"exit {status}"
        assert not (folder / "out.root").exists(), "-n 0 simulated events"

    # ---- #151 ------------------------------------------------------------
    for option, value in (("-n", "1e3"), ("-n", "ten"), ("-n", "-1"), ("--seed", "5.2"), ("--seed", "12abc")):
        def bad_integer(folder, option=option, value=value):
            status, log = run(folder, [option, value, "-o", "out.root"])
            assert status == 1, f"exit {status}, expected 1"
            assert f"'{value}' is not" in log, "no message"
            assert not (folder / "out.root").exists()
        cases[f"cli_{option.strip('-')}_{value}"] = bad_integer

    # ---- #152 ------------------------------------------------------------
    @case
    def duplicate_key(folder):
        text = '{"Type_of_running": "Detector_Geantino",' + json.dumps(config)[1:]
        rejected(*run(folder, ["-o", "out.root"], text=text), "Duplicate key")
        assert not (folder / "out.root").exists()

    @case
    def trailing_garbage(folder):
        rejected(*run(folder, ["-o", "out.root"], text=json.dumps(config) + "\ngarbage\n"), "invalid JSON")
        assert not (folder / "out.root").exists()

    @case
    def variation_two_objects(folder):
        (folder / "v.json").write_text('{"name":"nominal"}\n{"name":"scaled","density_scale":{"all":1.1}}\n')
        rejected(*run(folder, ["-g", "v.json", "-o", "out.root"]), "invalid JSON")

    @case
    def variation_trailing_garbage(folder):
        (folder / "v.json").write_text('{"name":"nominal"} garbage\n')
        rejected(*run(folder, ["-g", "v.json", "-o", "out.root"]), "invalid JSON")

    for shipped in sorted((cocoa / "config/geometry_variations").glob("*.json")):
        def shipped_variation(folder, shipped=shipped):
            minbias = json.loads(re.sub(r"^\s*//.*$", "", (cocoa / "config/config_minbias.json").read_text(),
                                        flags=re.M))
            status, log = run(folder, ["-g", str(shipped), "-n", "0", "-o", "out.root"],
                              text=json.dumps(minbias))
            assert status == 0, f"exit {status}"
        cases[f"shipped_{shipped.stem}"] = shipped_variation

    # ---- #100 ------------------------------------------------------------
    gun = "/generator/select particleGun\n"

    @case
    def two_runs(folder):
        rejected(*run(folder, ["-o", "out.root"], mac=gun + "/run/beamOn 1\n/run/beamOn 1\n"),
                 "a second /run/beamOn with events")

    @case
    def two_runs_with_n(folder):
        rejected(*run(folder, ["-n", "1", "-o", "out.root"], mac=gun + "/run/beamOn 3\n/run/beamOn 3\n"),
                 "a second /run/beamOn with events")

    @case
    def setup_runs_around_run(folder):
        status, _ = run(folder, ["-o", "out.root"], mac=gun + "/run/beamOn 0\n/run/beamOn 2\n/run/beamOn 0\n")
        assert status == 0, f"exit {status}"
        assert events(folder / "out.root")[0] == 2

    # ---- #114 ------------------------------------------------------------
    @case
    def mode_typo(folder):
        rejected(*run(folder, ["-o", "out.root"], text=json.dumps(dict(config, Type_of_running="Standrad"))),
                 "did you mean 'Standard'")
        assert not (folder / "out.root").exists()

    @case
    def mode_pflow_typo(folder):
        rejected(*run(folder, ["-o", "out.root"],
                      text=json.dumps(dict(config, Type_of_running="PFlow_debug_E_p_templat"))),
                 "is not a supported mode")

    @case
    def mode_missing(folder):
        variant = {k: v for k, v in config.items() if k != "Type_of_running"}
        status, _ = run(folder, ["-o", "out.root"], text=json.dumps(variant))
        assert status == 0, f"exit {status}"
        with uproot.open(folder / "out.root", handler=LOCAL) as f:
            assert {"particle_pdgid", "cell_e"} <= set(f["Out_Tree"].keys())
            assert str(f["RunInfo"]["type_of_running"].array(library="np")[0]) == "Standard"

    # ---- #157 ------------------------------------------------------------
    geantino_config = json.dumps(dict(config, Type_of_running="Detector_Geantino"))

    @case
    def geantino_mode_hepmc(folder):
        rejected(*run(folder, ["-o", "out.root"], text=geantino_config), "needs /generator/select particleGun")
        assert not (folder / "out.root").exists(), "ROOT output written"  # #317

    # #317: an existing output survives an unsuitable generator.
    for name, mac, child in (
            ("hepmc", None, None),
            ("pythia8", "/generator/select pythia8\n/run/beamOn 1\n", None),
            ("nested_hepmc", "/control/execute child.mac\n", macro())):
        @case
        def geantino_mode_keeps(folder, mac=mac, child=child):
            if child:
                (folder / "child.mac").write_text(child)
            (folder / "out.root").write_bytes(b"earlier output")
            rejected(*run(folder, ["-o", "out.root"], text=geantino_config, mac=mac),
                     "needs /generator/select particleGun")
            assert (folder / "out.root").read_bytes() == b"earlier output", "existing output replaced"
        cases["geantino_mode_keeps_" + name] = cases.pop("geantino_mode_keeps")

    @case
    def geantino_mode_gun(folder):
        status, _ = run(folder, ["-o", "out.root"], text=geantino_config, mac=gun + "/run/beamOn 2\n")
        assert status == 0, f"exit {status}"
        with uproot.open(folder / "out.root", handler=LOCAL) as f:
            x0 = f["Out_Tree"]["geantino_radiation_length_layers"].array(library="np")
        assert len(x0) == 2 and all(sum(row) > 0 for row in x0), x0

    def attempt(item):
        name, function = item
        folder = folder_for(name)
        try:
            function(folder)
            return name, None
        except AssertionError as error:
            return name, f"{error}; see {folder}"

    with ThreadPoolExecutor(8) as pool:
        results = list(pool.map(attempt, cases.items()))
    failed = [(name, error) for name, error in results if error]
    for name, error in results:
        print(f"{'FAIL' if error else 'PASS'} {name}" + (f": {error}" if error else ""), flush=True)
    assert not failed, f"{len(failed)} of {len(results)} cases failed"
    print(f"PASS: input checks ({len(results)} cases)", flush=True)


if __name__ == "__main__":
    main()

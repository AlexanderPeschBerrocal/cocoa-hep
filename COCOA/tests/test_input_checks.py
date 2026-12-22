"""Full-executable regressions for run inputs (issues #149-#152, #100, #114, #157).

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

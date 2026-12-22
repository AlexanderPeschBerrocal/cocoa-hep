"""Configuration validation and run provenance regressions.

Run in the COCOA runtime: python COCOA/tests/test_config_validation.py EXECUTABLE
Requires uproot. Retains artifacts in a temporary directory.

Checks:
- unknown keys (top level, nested, two levels deep), a section that is not an
  object and invalid JSON stop the run with exit status 1 and a message naming
  the key, before any geometry is built;
- a value of the wrong type (an object or a string for a number, a string for
  true/false, a list element of the wrong type, a negative pixel count, a
  fraction for an integer) stops the run the same way, naming the file, the
  key and the expected type (issue #179: JsonCpp aborted with SIGABRT);
- every shipped config/*.json passes the key and type checks;
- RunInfo.macro_applied records the commands as applied, including the
  --seed, --input and --nEvents overrides, while macro_text stays verbatim;
- a macro piped through /dev/stdin is recorded in macro_text byte for byte,
  with comments, blank lines, a CRLF line and lines after /run/beamOn (issue
  #180: it was recorded empty).
"""

import copy
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import uproot

# uproot's default file source can stall in LCG_109 (#259); read local files directly.
LOCAL = uproot.source.file.MultithreadedFileSource

CONFIG_READ_MARKER = "Tracker geometry variation '"


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-config-validation-"))
    print(f"Artifacts: {output}", flush=True)
    # COCOA reads its tracking and particle-flow tables relative to the working directory.
    for asset in ("tracking_configuration", "pflow_configuration", "macro"):
        (output / asset).symlink_to(cocoa / asset, target_is_directory=True)
    base = json.loads((cocoa / "config/config_default.json").read_text())

    def run(config_path, macro, extra=(), timeout=600):
        command = [str(executable), "-c", str(config_path), "-m", str(macro), "-o", str(output / "unused.root"), *extra]
        return subprocess.run(command, cwd=output, capture_output=True, text=True, timeout=timeout)

    # --- Rejected configurations ------------------------------------------------
    def mutated(name, change):
        config = copy.deepcopy(base)
        change(config)
        path = output / f"{name}.json"
        path.write_text(json.dumps(config))
        return path

    def rename(section, old, new):
        def change(config):
            target = config
            for key in section:
                target = target[key]
            target[new] = target.pop(old)
        return change

    cases = {
        "top_level": (rename([], "Save_truth_particle_graph", "Save_truth_particle_grph"),
                      ["unknown key 'Save_truth_particle_grph'", "did you mean 'Save_truth_particle_graph'"]),
        "nested": (rename(["Fiducial_cuts"], "pt_min_gev", "pt_min"),
                   ["unknown key 'Fiducial_cuts.pt_min'", "did you mean 'pt_min_gev'"]),
        "deep": (rename(["Geometry_definition", "Detector_granularity"], "Number_of_pixels_ECAL", "Number_of_pixel_ECAL"),
                 ["unknown key 'Geometry_definition.Detector_granularity.Number_of_pixel_ECAL'"]),
        "not_object": (lambda config: config.__setitem__("Fiducial_cuts", 5), ["'Fiducial_cuts' must be an object"]),
        "type_object_for_number": (lambda config: config["Fiducial_cuts"].__setitem__("pt_min_gev", {"typo": 1}),
                                   ["'Fiducial_cuts.pt_min_gev' must be a number, got an object"]),
        "type_string_for_number": (lambda config: config["TopoClustering"].__setitem__("sigma_threshold_for_seed_cells", "4"),
                                   ["'TopoClustering.sigma_threshold_for_seed_cells' must be a number, got a string"]),
        "type_string_for_bool": (lambda config: config.__setitem__("Save_truth_particle_graph", "yes"),
                                 ["'Save_truth_particle_graph' must be true or false, got a string"]),
        "type_list_element": (lambda config: config["Geometry_definition"].__setitem__("Noise_in_ECAL", [13, "34", 41]),
                              ["'Geometry_definition.Noise_in_ECAL' must be a list of numbers, got a list"]),
        "type_negative_pixels": (lambda config: config["Geometry_definition"]["Detector_granularity"].__setitem__(
                                     "Number_of_pixels_ECAL", [-8, 8, 8]),
                                 ["'Geometry_definition.Detector_granularity.Number_of_pixels_ECAL' must be a list of "
                                  "non-negative integers"]),
        "type_fraction_for_integer": (lambda config: config["Graph_construction"].__setitem__("max_layer_sep", 1.5),
                                      ["'Graph_construction.max_layer_sep' must be an integer, got a number"]),
        "two_keys": (lambda config: (rename([], "Type_of_running", "Typ_of_running")(config),
                                     rename(["Truth_record"], "Record_secondary_conversions", "Record_secondary_conversion")(config)),
                     ["2 invalid key(s)", "'Typ_of_running'", "'Truth_record.Record_secondary_conversion'"]),
    }
    for name, (change, expected) in cases.items():
        config_path = mutated(name, change)
        result = run(config_path, "/dev/null", timeout=60)
        text = result.stdout + result.stderr
        assert result.returncode == 1, f"{name}: exit {result.returncode}"
        assert f"configuration {config_path}" in text, f"{name}: message lacks the file:\n{text[-800:]}"
        for fragment in expected:
            assert fragment in text, f"{name}: message lacks {fragment!r}:\n{text[-800:]}"
        assert CONFIG_READ_MARKER not in text, f"{name}: run continued after the key check"
        print(f"PASS {name}: rejected", flush=True)

    broken = output / "invalid_json.json"
    broken.write_text(json.dumps(base).replace('"Layer_gap": 80,', '"Layer_gap": 80,,'))
    result = run(broken, "/dev/null", timeout=60)
    assert result.returncode == 1 and "invalid JSON" in result.stderr, result.stderr[-800:]
    print("PASS invalid_json: rejected", flush=True)

    # --- Every shipped configuration passes the key check ------------------------
    # Stop each process once the line printed right after configuration reading
    # appears, so that no geometry has to be built.
    for config_path in sorted((cocoa / "config").glob("*.json")):
        process = subprocess.Popen([str(executable), "-c", str(config_path), "-m", "/dev/null",
                                    "-o", str(output / "unused.root")],
                                   cwd=output, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        seen = []
        accepted = False
        for line in process.stdout:
            seen.append(line)
            if CONFIG_READ_MARKER in line:
                accepted = True
                break
        process.kill()
        process.wait()
        # Configs that import a tracker GDML which is not in the repository
        # (docs/gdml_tracker.md) can only be read where the file exists.
        gdml = json.loads(re.sub(r"^\s*//.*$", "", config_path.read_text(), flags=re.M)) \
            .get("Geometry_definition", {}).get("Tracker_gdml")
        if gdml and not accepted and not (config_path.parent / gdml["file"]).exists():
            assert "Tracker_gdml.file: cannot read" in "".join(seen), \
                f"{config_path.name} rejected:\n{''.join(seen)[-800:]}"
            print(f"PASS {config_path.name}: keys accepted; {gdml['file']} not present", flush=True)
            continue
        assert accepted, f"{config_path.name} rejected:\n{''.join(seen)[-800:]}"
        print(f"PASS {config_path.name}: accepted", flush=True)

    # --- Applied macro commands ------------------------------------------------
    config = copy.deepcopy(base)
    for system in ("ECAL", "HCAL"):
        config["Geometry_definition"]["Detector_granularity"]["Number_of_pixels_" + system] = [8, 8, 8]
    small = output / "small.json"
    small.write_text(json.dumps(config))
    hepmc = cocoa / "tests/fixtures/photon.hmc"
    macro = output / "stale_input.mac"
    macro.write_text("/generator/select hepmcAscii\n/generator/hepmcAscii/open /does/not/exist.hmc\n/run/beamOn 50\n")
    result = run(small, macro, ["-i", str(hepmc), "-n", "1", "-s", "7"])
    assert result.returncode == 0, result.stdout[-800:] + result.stderr[-800:]
    run_info = uproot.open(output / "unused.root", handler=LOCAL)["RunInfo"]
    applied = run_info["macro_applied"].array(library="np")[0].splitlines()
    verbatim = run_info["macro_text"].array(library="np")[0]
    assert applied == ["/generator/pythia8/setSeed 7", "/generator/select hepmcAscii",
                       f"/generator/hepmcAscii/open {hepmc}", "/run/beamOn 1"], applied
    assert "/does/not/exist.hmc" in verbatim and "/run/beamOn 50" in verbatim
    print("PASS macro_applied: overrides recorded, macro_text verbatim", flush=True)

    # A piped macro (#180): macro_text is the bytes read, not a re-read of the path.
    piped = (f"# piped macro\n\n/generator/select hepmcAscii\r\n/generator/hepmcAscii/open {hepmc}\n"
             "   \n/run/beamOn 1\n# after the run\n/control/verbose 0\n").encode()
    output_root = output / "piped.root"
    result = subprocess.run([str(executable), "-c", str(small), "-m", "/dev/stdin", "-s", "7", "-o", str(output_root)],
                            cwd=output, input=piped, capture_output=True, timeout=600)
    assert result.returncode == 0, (result.stdout[-800:] + result.stderr[-800:]).decode(errors="replace")
    with uproot.open(output_root, handler=LOCAL) as f:
        recorded = f["RunInfo"]["macro_text"].array(library="np")[0]
        applied = f["RunInfo"]["macro_applied"].array(library="np")[0].splitlines()
        n_events = len(f["Out_Tree"]["event_id"].array(library="np"))
    assert recorded.encode() == piped, f"macro_text differs from the piped bytes: {recorded!r}"
    # RunInfo is written at the end of the run, inside /run/beamOn: macro_applied
    # ends there, macro_text holds the whole macro.
    assert applied[-1] == "/run/beamOn 1" and n_events == 1, (applied, n_events)
    print("PASS piped macro: macro_text equals the piped bytes, including the lines after /run/beamOn", flush=True)


if __name__ == "__main__":
    main()

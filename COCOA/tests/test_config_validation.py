"""Configuration validation and run provenance regressions.

Run in the COCOA runtime: python COCOA/tests/test_config_validation.py EXECUTABLE
Requires uproot. Retains artifacts in a temporary directory.

Checks:
- unknown keys (top level, nested, two levels deep), a section that is not an
  object and invalid JSON stop the run with exit status 1 and a message naming
  the key, before any geometry is built;
- every shipped config/*.json passes the key check;
- RunInfo.macro_applied records the commands as applied, including the
  --seed, --input and --nEvents overrides, while macro_text stays verbatim.
"""

import copy
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import uproot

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
        "two_keys": (lambda config: (rename([], "Type_of_running", "Typ_of_running")(config),
                                     rename(["Truth_record"], "Record_secondary_conversions", "Record_secondary_conversion")(config)),
                     ["2 invalid key(s)", "'Typ_of_running'", "'Truth_record.Record_secondary_conversion'"]),
    }
    for name, (change, expected) in cases.items():
        result = run(mutated(name, change), "/dev/null", timeout=60)
        text = result.stdout + result.stderr
        assert result.returncode == 1, f"{name}: exit {result.returncode}"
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
    run_info = uproot.open(output / "unused.root")["RunInfo"]
    applied = run_info["macro_applied"].array(library="np")[0].splitlines()
    verbatim = run_info["macro_text"].array(library="np")[0]
    assert applied == ["/generator/pythia8/setSeed 7", "/generator/select hepmcAscii",
                       f"/generator/hepmcAscii/open {hepmc}", "/run/beamOn 1"], applied
    assert "/does/not/exist.hmc" in verbatim and "/run/beamOn 50" in verbatim
    print("PASS macro_applied: overrides recorded, macro_text verbatim", flush=True)


if __name__ == "__main__":
    main()

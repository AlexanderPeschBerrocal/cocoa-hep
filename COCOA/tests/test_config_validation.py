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
- a jet algorithm or recombination scheme COCOA cannot build (a misspelling,
  genkt, ee_kt, ee_genkt, external_scheme) is rejected with the allowed names
  (issue #83: a misspelling fell back to kt / E_scheme, the others failed at
  the first event); kt, Cambridge/Aachen, anti-kt and the pt scheme give their
  documented jets for a three-photon event;
- SamplingFraction_ECAL/HCAL outside [1e-9, 1] is rejected, 1 and 1e-9 are
  accepted (issue #126: 2 halved the signal, <= 0 removed it, 1e-50 was stored
  as 0);
- per-layer pixel, width and noise lists of different length, empty or
  mismatched high-granularity lists, mixing proportions that do not match the
  materials or sum to 0, and missing or incomplete custom-material properties
  are rejected with the key and the expected count (issue #162: out-of-range
  reads, a bare vector::_M_range_check message, a silently changed material);
  the shipped mixture keeps 3.451 g/cm3 and X0 = 23.53 mm;
- particle-flow matching thresholds that are not one more than the momentum
  edges, and edges that do not increase, are rejected (issue #32: a segfault, a
  bare vector::_M_range_check message, a threshold that was never used);
- a nonzero number that is too small for a double (1e-400) is rejected with its
  key and literal, in lists, inline variations and variation files too, while
  zeros and tiny representable values are read (issue #289: it became 0, which
  switches a limit off);
- RunInfo.macro_applied records the commands as applied, including the
  --seed, --input and --nEvents overrides, while macro_text stays verbatim;
- a macro piped through /dev/stdin is recorded in macro_text byte for byte,
  with comments, blank lines, a CRLF line and lines after /run/beamOn (issue
  #180: it was recorded empty).
"""

from concurrent.futures import ThreadPoolExecutor
import copy
import json
import math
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

    # --- Values checked before the geometry is built (#83, #126, #162) ----------
    def setting(*keys_and_value):
        *keys, value = keys_and_value
        def change(config):
            target = config
            for key in keys[:-1]:
                target = target.setdefault(key, {})
            target[keys[-1]] = value
        return change

    schemes = "BIpt2_scheme, BIpt_scheme, E_scheme, Et2_scheme, Et_scheme, WTA_modp_scheme, WTA_pt_scheme, " \
              "pt2_scheme, pt_scheme"
    for name, value in (("misspelled", "antikt_algorithmm"), ("genkt", "genkt_algorithm"),
                        ("ee_kt", "ee_kt_algorithm"), ("ee_genkt", "ee_genkt_algorithm")):
        cases[f"jet_algorithm_{name}"] = (setting("Jet_parameters", "algorithm", value), [
            f"Jet_parameters.algorithm '{value}' is not supported; allowed: antikt_algorithm, cambridge_algorithm, "
            "kt_algorithm"])
    for name, value in (("misspelled", "pt_schemme"), ("external", "external_scheme")):
        cases[f"jet_recombination_{name}"] = (setting("Jet_parameters", "recombination_scheme", value), [
            f"Jet_parameters.recombination_scheme '{value}' is not supported; allowed: {schemes}"])
    for system in ("ECAL", "HCAL"):
        for value in (0, -0.25, 1e-50, 1e-10, 1.0001, 2):
            cases[f"sampling_fraction_{system}_{value}"] = (
                setting("Geometry_definition", f"SamplingFraction_{system}", value),
                [f"Geometry_definition.SamplingFraction_{system} must be a number in [1e-9, 1]"])

    granularity = "Geometry_definition.Detector_granularity."
    widths = {"ECAL": "Width_of_ECAL_layers_in_X0", "HCAL": "Width_of_HCAL_layers_in_Lambda_int"}
    for system in ("ECAL", "HCAL"):
        reference = f"(one per layer of {granularity}{widths[system]})"
        for label, entries in (("empty", []), ("short", [8, 8]), ("surplus", [8, 8, 8, 8])):
            cases[f"pixels_{system}_{label}"] = (
                setting("Geometry_definition", "Detector_granularity", f"Number_of_pixels_{system}", entries),
                [f"{granularity}Number_of_pixels_{system} has {len(entries)} entries, expected 3 {reference}"])
            noise = [13.0] * len(entries)
            cases[f"noise_{system}_{label}"] = (
                setting("Geometry_definition", f"Noise_in_{system}", noise),
                [f"Geometry_definition.Noise_in_{system} has {len(noise)} entries, expected 3 {reference}"])
        # The widths define the layers; the other lists are then compared with them.
        cases[f"widths_{system}_short"] = (
            setting("Geometry_definition", "Detector_granularity", widths[system], [4, 16]),
            [f"{granularity}Number_of_pixels_{system} has 3 entries, expected 2 "
             f"(one per layer of {granularity}{widths[system]})"])
        cases[f"widths_{system}_empty"] = (
            setting("Geometry_definition", "Detector_granularity", widths[system], []),
            [f"{granularity}{widths[system]} must list at least one {system} layer"])
    high = "Geometry_definition.High_Granularity_detector."
    cases["high_granularity_missing"] = (
        setting("Use_high_granularity", True),
        [f"{high}Number_of_pixels_ECAL has 0 entries, expected 3 (one per layer of {granularity}"
         "Width_of_ECAL_layers_in_X0)"])
    def high_granularity(widths_hcal):
        def change(config):
            config["Use_high_granularity"] = True
            config["Geometry_definition"]["High_Granularity_detector"] = {
                "Number_of_pixels_ECAL": [[16], [16, 16], [16]], "Width_of_ECAL_layers_in_X0": [[4], [8, 8], [2]],
                "Number_of_pixels_HCAL": [[8], [8], [8]], "Width_of_HCAL_layers_in_Lambda_int": widths_hcal}
        return change
    cases["high_granularity_sublayers"] = (
        high_granularity([[1.5], [4.1, 0.1], [1.8]]),
        [f"{high}Width_of_HCAL_layers_in_Lambda_int[1] has 2 entries, expected 1 "
         f"(one per sublayer of {high}Number_of_pixels_HCAL[1])"])

    mixing = "Geometry_definition.ECAL_material_mixing_in_volume_proportion"
    materials = "(one per material of Geometry_definition.Material_for_ECAL)"
    for label, proportions in (("short", [4.6]), ("long", [4.6, 1.2, 1.0])):
        cases[f"mixing_{label}"] = (setting("Geometry_definition", "ECAL_material_mixing_in_volume_proportion", proportions),
                                    [f"{mixing} has {len(proportions)} entries, expected 2 {materials}"])
    cases["mixing_zero_total"] = (setting("Geometry_definition", "HCAL_material_mixing_in_volume_proportion", [0, 0]),
                                  ["Geometry_definition.HCAL_material_mixing_in_volume_proportion must have a positive sum"])
    cases["mixing_negative"] = (setting("Geometry_definition", "ECAL_material_mixing_in_volume_proportion", [4.6, -1.2]),
                                [f"{mixing} must hold numbers >= 0"])
    cases["materials_empty"] = (setting("Geometry_definition", "Material_for_HCAL", []),
                                ["Geometry_definition.Material_for_HCAL must list at least one material"])
    custom = "Geometry_definition.Characteristic_of_custom_material_for_ECAL"
    cases["custom_missing"] = (setting("Geometry_definition", "Characteristic_of_custom_material_for_ECAL", []),
                               [f"{custom} has 0 entries, expected 1 (one [Z, A, density] per material of "
                                "Geometry_definition.Material_for_ECAL that is not a Geant4 NIST material or already "
                                "defined for the ECAL)"])
    # A repeated name used to consume one property row fewer than was checked,
    # so the following material got the wrong properties.
    for label, names, rows in (("custom", ["My_A", "My_A", "My_B"], [[6, 12, 2], [6, 12, 2], [13, 27, 3]]),
                               ("nist", ["G4_Pb", "G4_Fe", "G4_Pb"], [])):
        def repeated(config, names=names, rows=rows):
            config["Geometry_definition"].update(
                Material_for_ECAL=names, ECAL_material_mixing_in_volume_proportion=[1, 1, 1],
                Characteristic_of_custom_material_for_ECAL=rows)
        cases[f"materials_repeated_{label}"] = (
            repeated, [f"Geometry_definition.Material_for_ECAL lists '{names[0]}' more than once"])
    # Z = 150 aborted in Geant4, Z = 93 has no bremsstrahlung data; a density
    # below 1e-25 g/cm3 was raised to it, 1e300 overflows in Geant4 units.
    for label, row in (("z_150", [150, 300, 1.39]), ("z_93", [93, 237, 1.39]), ("z_below_1", [0.5, 1, 1.39]),
                       ("a_zero", [18, 0, 1.39]), ("density_1e-30", [18, 39.95, 1e-30]),
                       ("density_1e300", [18, 39.95, 1e300])):
        cases[f"custom_{label}"] = (setting("Geometry_definition", "Characteristic_of_custom_material_for_ECAL", [row]),
                                    [f"{custom}[0] ('Liquid_Argon') must be [Z in [1, 92], A > 0 (g/mole), density >= 1e-25 (g/cm3)]"])
    cases["custom_incomplete"] = (setting("Geometry_definition", "Characteristic_of_custom_material_for_ECAL", [[18, 39.95]]),
                                  [f"{custom}[0] ('Liquid_Argon') must be [Z in [1, 92], A > 0 (g/mole), density >= 1e-25 (g/cm3)]"])
    cases["custom_zero_density"] = (setting("Geometry_definition", "Characteristic_of_custom_material_for_ECAL",
                                            [[18, 39.95, 0]]),
                                    [f"{custom}[0] ('Liquid_Argon') must be [Z in [1, 92], A > 0 (g/mole), density >= 1e-25 (g/cm3)]"])

    thresholds, edges = "Particle_flow.delta_Rprime_threshold", "Particle_flow.momentum_delta_Rprime_threshold"
    for label, values in (("empty", []), ("short", [2.4, 1.25]), ("long", [2.4, 1.25, 0.8, 0.5])):
        cases[f"pflow_thresholds_{label}"] = (
            setting("Particle_flow", {"delta_Rprime_threshold": values, "momentum_delta_Rprime_threshold": [2000, 5000]}),
            [f"{thresholds} has {len(values)} entries, expected 3 (one more than {edges})"])
    cases["pflow_thresholds_missing"] = (setting("Particle_flow", {}),
                                         [f"{thresholds} has 0 entries, expected 1 (one more than {edges})"])
    for label, values in (("decreasing", [5000, 2000]), ("repeated", [2000, 2000])):
        cases[f"pflow_edges_{label}"] = (
            setting("Particle_flow", {"delta_Rprime_threshold": [2.4, 1.25, 0.8], "momentum_delta_Rprime_threshold": values}),
            [f"{edges} must be strictly increasing"])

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

    # --- Numbers too small for a double (#289): 1e-400 was read as 0, which
    # switches a limit off. The literals are written as text, because Python
    # would turn them into 0 as well.
    literals_dir = output / "literals"
    literals_dir.mkdir()

    def literal_config(name, change, literal, prefix=""):
        config = copy.deepcopy(base)
        change(config)
        path = literals_dir / f"{name}.json"
        text = json.dumps(config)
        assert text.count('"@"') == 1, name
        path.write_text(prefix + text.replace('"@"', literal), encoding="utf-8")
        return path

    def read_only(config_path, extra=()):
        """Output up to the line after the configuration was read, and the exit status if it was not."""
        process = subprocess.Popen([str(executable), "-c", str(config_path), "-m", "/dev/null",
                                    "-o", str(output / f"{config_path.stem}_unused.root"), *extra],
                                   cwd=output, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        seen = []
        for line in process.stdout:
            seen.append(line)
            if CONFIG_READ_MARKER in line:
                process.kill()
                process.wait()
                return "".join(seen), None
        return "".join(seen), process.wait()

    geometry_key = lambda key: (f"Geometry_definition.{key}", setting("Geometry_definition", key, "@"))
    length = geometry_key("Max_charged_track_length_in_field_mm")
    variation = {"name": "tiny", "density_scale": {"silicon_layers": "@"}}
    # name: ((key path, change), literal, text before the document)
    underflows = {f"length_{i}": (length, literal, "") for i, literal in enumerate(
        ("1e-400", "-1e-400", "1E-400", "0.001e-399", "0." + 400 * "0" + "1", "-0." + 400 * "0" + "1"))}
    underflows.update({
        "after_comment": (length, "1e-400", "// not a key: {\u00b5}\n/* 0 */\n"),
        "after_byte_order_mark": (length, "1e-400", "\ufeff"),
        "neutron_cut": (geometry_key("Calorimeter_neutron_ekin_cut_mev"), "1e-400", ""),
        "time_cut": (geometry_key("Calorimeter_time_cut_ns"), "1e-400", ""),
        "in_list": (("Geometry_definition.Noise_in_ECAL[1]", setting("Geometry_definition", "Noise_in_ECAL", [13, "@", 41])),
                    "1e-400", ""),
        "inline_variation": (("Geometry_definition.Tracker_geometry_variation.density_scale.silicon_layers",
                              setting("Geometry_definition", "Tracker_geometry_variation", variation)), "1e-400", ""),
    })
    for name, ((key, change), literal, prefix) in underflows.items():
        text, status = read_only(literal_config(name, change, literal, prefix))
        assert status == 1 and "COCOA: fatal error" in text and f"'{key}' is {literal}, which is too small" in text, \
            f"{name}: exit {status}\n{text[-800:]}"
    # Representable literals and zeros in any form are read; the byte-order mark is no error.
    readable = {f"zero_{i}": (length, literal, "") for i, literal in enumerate(
        ("0", "0.0", "-0", "-0.0", "0e5", "0.000e-400", "0E+3"))}
    readable.update({f"tiny_{i}": (length, literal, "") for i, literal in enumerate(("5e-324", "1e-50", "4.9e-324"))})
    readable["zero_after_byte_order_mark"] = (length, "0", "\ufeff")
    for name, ((_, change), literal, prefix) in readable.items():
        text, status = read_only(literal_config(name, change, literal, prefix))
        assert status is None, f"{name} rejected:\n{text[-800:]}"
    # The same for a variation file (-g).
    for literal, valid in (("1e-400", False), ("-1e-400", False), ("0.5", True)):
        path = literals_dir / "variation.json"
        path.write_text(json.dumps(variation).replace('"@"', literal))
        text, status = read_only(mutated("variation_file", lambda config: None), ["-g", str(path)])
        assert status == (None if valid else 1), f"variation {literal}: exit {status}\n{text[-800:]}"
        assert valid or (f"'density_scale.silicon_layers' is {literal}, which is too small" in text and str(path) in text), text[-800:]
    print(f"PASS numbers too small for a double: {len(underflows)} configurations and 2 variation files rejected with "
          f"key and literal, {len(readable)} zeros and tiny values accepted", flush=True)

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

    # #162 valid control: two materials, two proportions give the documented ECAL mixture.
    materials = uproot.open(output / "unused.root", handler=LOCAL)["Materials"].arrays(library="np")
    order = [n for n in materials["name"] if n in ("Liquid_Argon", "G4_Pb", "Material_ECAL")]
    assert order == ["Liquid_Argon", "G4_Pb", "Material_ECAL"], f"material indices changed: {order}"
    row = list(materials["name"]).index("Material_ECAL")
    density, x0 = materials["density_g_cm3"][row], materials["x0_mm"][row]
    assert abs(density - 3.451) < 5e-4 and abs(x0 - 23.53) < 5e-3, (density, x0)
    print(f"PASS mixing [4.6, 1.2]: Material_ECAL {density:.3f} g/cm3, X0 {x0:.2f} mm", flush=True)

    # --- Valid controls at the limits (#83, #126, #162) --------------------------
    def accepted(name, change):
        config_path = mutated(name, change)
        process = subprocess.Popen([str(executable), "-c", str(config_path), "-m", "/dev/null",
                                    "-o", str(output / "unused_accept.root")],
                                   cwd=output, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        seen = []
        for line in process.stdout:
            seen.append(line)
            if CONFIG_READ_MARKER in line:
                break
        process.kill()
        process.wait()
        assert CONFIG_READ_MARKER in "".join(seen), f"{name} rejected:\n{''.join(seen)[-800:]}"
        print(f"PASS {name}: accepted", flush=True)

    for value in (1, 1e-9):
        accepted(f"sampling_fraction_{value}", lambda config, value=value: config["Geometry_definition"].update(
            SamplingFraction_ECAL=value, SamplingFraction_HCAL=value))
    accepted("high_granularity_valid", high_granularity([[1.5], [4.1], [1.8]]))
    accepted("custom_material_also_in_hcal", lambda config: config["Geometry_definition"].update(
        Material_for_HCAL=["Liquid_Argon", "G4_Fe"]))

    for label, row in (("z_92", [92, 238, 1.39]), ("density_minimum", [18, 39.95, 1e-25])):
        accepted(f"custom_{label}", lambda config, row=row: config["Geometry_definition"].update(
            Characteristic_of_custom_material_for_ECAL=[row]))

    # Material properties as built (#162): only the ratio of the proportions
    # matters ([1e300, 1e300] gave an infinite density), and each custom name
    # gets its own row.
    def built_materials(item):
        name, changes = item
        config = json.loads(small.read_text())
        config["Geometry_definition"].update(changes)
        config_path, root = output / f"mixture_{name}.json", output / f"mixture_{name}.root"
        config_path.write_text(json.dumps(config))
        result = subprocess.run([str(executable), "-c", str(config_path), "-m", str(macro), "-i", str(hepmc),
                                 "-n", "1", "-s", "7", "-o", str(root)],
                                cwd=output, capture_output=True, text=True, timeout=600)
        assert result.returncode == 0, name + result.stdout[-800:] + result.stderr[-800:]
        with uproot.open(root, handler=LOCAL) as f:
            table = f["Materials"].arrays(["name", "density_g_cm3", "x0_mm", "lambda_mm"], library="np")
        return {n: tuple(map(float, row)) for n, *row in zip(*(table[k] for k in table))}

    proportions = "ECAL_material_mixing_in_volume_proportion"
    variants = {f"scale_{scale}": {proportions: [scale, scale]} for scale in (1.0, 1e-300, 1e300, 1e308)}
    variants["custom_rows"] = {"Material_for_ECAL": ["My_A", "My_A2", "My_B"], proportions: [1, 1, 1],
                               "Characteristic_of_custom_material_for_ECAL": [[6, 12, 2], [6, 12, 2], [13, 27, 3]]}
    with ThreadPoolExecutor(max_workers=5) as pool:
        built = dict(zip(variants, pool.map(built_materials, variants.items())))
    reference = built["scale_1.0"]["Material_ECAL"]
    assert abs(reference[0] - 6.37) < 5e-3 and abs(reference[1] - 10.7943) < 5e-4, reference
    for name in variants:
        if name.startswith("scale_"):
            values = built[name]["Material_ECAL"]
            assert all(abs(v / r - 1) < 1e-6 for v, r in zip(values, reference)), (name, values, reference)
    assert abs(built["custom_rows"]["My_B"][0] - 3) < 1e-6, built["custom_rows"]["My_B"]
    assert abs(built["custom_rows"]["Material_ECAL"][0] - 7 / 3) < 1e-6, built["custom_rows"]["Material_ECAL"]
    print(f"PASS mixtures: [s, s] gives {reference[0]:.2f} g/cm3, X0 {reference[1]:.4f} mm for s = 1e-300 to 1e308; "
          "custom materials keep their own properties", flush=True)

    # Valid jet definitions keep their meaning (#83): three photons at eta 0.2
    # with pT 100, 1.5 and 1.5 GeV at phi 0, 0.35 and 0.55. With R = 0.4,
    # anti-kt merges the hard photon with the one at 0.35, kt and
    # Cambridge/Aachen the two soft ones; the pt scheme adds the pT (an unknown
    # name used to give kt / E).
    three_photons = output / "three_photons.hmc"
    lines = ["HepMC::Version 2.06.11", "HepMC::IO_GenEvent-START_EVENT_LISTING",
             "E 0 -1 -1 -1 -1 0 0 1 0 0 0 0", "U MEV MM", "V -1 0 0 0 0 0 0 3 0"]
    for k, (pt, phi) in enumerate(((100000, 0), (1500, 0.35), (1500, 0.55))):
        pz = pt * math.sinh(0.2)
        lines.append(f"P {10001 + k} 22 {pt * math.cos(phi):.16g} {pt * math.sin(phi):.16g} {pz:.16g} "
                     f"{math.hypot(pt, pz):.16g} 0 1 0 0 0 0")
    three_photons.write_text("\n".join(lines + ["HepMC::IO_GenEvent-END_EVENT_LISTING", ""]))
    jet_macro = output / "three_photons.mac"
    jet_macro.write_text(f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {three_photons}\n/run/beamOn 1\n")
    expected_jets = {("antikt_algorithm", "E_scheme"): (101410.367, 4264.761),
                     ("kt_algorithm", "E_scheme"): (100000.0, 0.0),
                     ("cambridge_algorithm", "E_scheme"): (100000.0, 0.0),
                     ("antikt_algorithm", "pt_scheme"): (101500.0, 0.0)}
    for (algorithm, scheme), (pt, mass) in expected_jets.items():
        config = json.loads(small.read_text())
        config["Jet_parameters"].update(algorithm=algorithm, recombination_scheme=scheme, radius=0.4, ptmin=0)
        config_path = output / f"jets_{algorithm}_{scheme}.json"
        config_path.write_text(json.dumps(config))
        root = output / f"jets_{algorithm}_{scheme}.root"
        result = subprocess.run([str(executable), "-c", str(config_path), "-m", str(jet_macro), "-s", "7",
                                 "-o", str(root)], cwd=output, capture_output=True, text=True, timeout=600)
        assert result.returncode == 0, result.stdout[-800:] + result.stderr[-800:]
        with uproot.open(root, handler=LOCAL) as f:
            jets = f["Out_Tree"].arrays(["true_jet_pt", "true_jet_m"], library="np")
        leading = int(jets["true_jet_pt"][0].argmax())
        got = (float(jets["true_jet_pt"][0][leading]), float(jets["true_jet_m"][0][leading]))
        assert abs(got[0] - pt) < 0.05 and abs(got[1] - mass) < 0.05, ((algorithm, scheme), got)
        print(f"PASS jets {algorithm} + {scheme}: leading true jet pT {got[0]:.3f} MeV, mass {got[1]:.3f} MeV",
              flush=True)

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

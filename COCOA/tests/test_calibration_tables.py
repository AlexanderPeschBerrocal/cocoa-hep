"""Calibration tables in the output (issue #102).

Run in the COCOA runtime: python COCOA/tests/test_calibration_tables.py EXECUTABLE
Requires uproot, awkward and numpy. Retains artifacts in a temporary directory.

16 muons (pT = 20 GeV) in PFlow_debug_E_p_template mode, which smears the
tracks, with the same command line, seed and configuration in three working
directories: "a" and "a_copy" with the shipped tables, "b" with the q/p widths
set to zero. The q/p of the tracks differ between "a" and "b"; before #102
RunInfo did not show why, and both had the same run_key. Checks:
- calibration_md5, calibration_tables and run_key are the same for "a" and
  "a_copy" and differ for "b"; the recorded text and MD5 are those of the files,
  the paths those of the working directory (also through links);
- util/compare_outputs.py finds "a" and "a_copy" identical, and names
  calibration_md5 for "b";
- util/merge_outputs.py merges "a" and "b" with a note, and refuses "a_copy" as
  the same run;
- util/validate_output.py accepts the fields, reports each corruption and
  accepts files without them.
"""

from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import resource
import shutil
import subprocess
import sys
import tempfile

import awkward as ak
import numpy as np
import uproot

LOCAL = uproot.source.file.MultithreadedFileSource
TABLES = [f"./tracking_configuration/{name}.csv" for name in
          ("d0_resolution", "z0_resolution", "qp_resolution", "theta_resolution", "phi_resolution", "reconstruction_efficiency")]
TABLES += [f"./pflow_configuration/pflow_{name}_template.csv" for name in ("mean", "std")]
FIELDS = ("calibration_md5", "calibration_tables", "calibration_paths")


def main():
    executable = Path(sys.argv[1]).resolve()
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-calibration-")).resolve()
    print(f"Artifacts: {output}", flush=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))

    lines = ["HepMC::Version 2.06.11", "HepMC::IO_GenEvent-START_EVENT_LISTING"]
    for i in range(16):
        lines += [f"E {i} -1 -1 -1 -1 0 0 1 0 0 0 0", "U MEV MM", "V -1 0 0 0 0 0 0 1 0",
                  "P 10001 13 18421.2199 7788.3668 6090.4059 20907.0541 105.6583755 1 0 0 0 0"]
    (output / "muons.hmc").write_text("\n".join(lines + ["HepMC::IO_GenEvent-END_EVENT_LISTING", ""]))
    config = json.loads((cocoa / "config/config_default.json").read_text())
    config.update(Type_of_running="PFlow_debug_E_p_template", Skip_unuseable_tracks=False)
    for system in ("ECAL", "HCAL"):
        config["Geometry_definition"]["Detector_granularity"]["Number_of_pixels_" + system] = [8, 8, 8]
    (output / "config.json").write_text(json.dumps(config))
    (output / "input.mac").write_text(
        f"/generator/select hepmcAscii\n/generator/hepmcAscii/open {output}/muons.hmc\n/run/beamOn 16\n")

    def run(name):
        folder = output / name
        folder.mkdir()
        for asset in ("tracking_configuration", "pflow_configuration"):
            if name == "a_copy":   # through a link: the resolved path is the file itself
                (folder / asset).symlink_to(cocoa / asset, target_is_directory=True)
            else:
                shutil.copytree(cocoa / asset, folder / asset)
        if name == "b":
            path = folder / TABLES[2]
            header, *rows = path.read_text().splitlines()
            path.write_text("\n".join([header, *(row.split(",")[0] + ",0" for row in rows if row.strip())]) + "\n")
        result = subprocess.run([str(executable), "-c", str(output / "config.json"), "-m", str(output / "input.mac"),
                                 "-s", "19313", "-o", "out.root"], cwd=folder, capture_output=True, text=True, timeout=600)
        assert result.returncode == 0, f"{name}: exit {result.returncode}\n{(result.stdout + result.stderr)[-1500:]}"
        with uproot.open(folder / "out.root", handler=LOCAL) as f:
            return f["RunInfo"].arrays(library="np"), ak.to_numpy(ak.flatten(f["Out_Tree"]["track_qoverp"].array()))

    with ThreadPoolExecutor(3) as pool:
        results = dict(zip(("a", "a_copy", "b"), pool.map(run, ("a", "a_copy", "b"))))
    info = {name: result[0] for name, result in results.items()}
    qoverp = {name: result[1] for name, result in results.items()}
    assert len(qoverp["a"]) == 16 and np.std(qoverp["a"]) > 1e-7 and np.std(qoverp["b"]) == 0, qoverp
    assert np.array_equal(qoverp["a"], qoverp["a_copy"])

    value = lambda name, field: str(info[name][field][0])
    for field in ("calibration_md5", "calibration_tables", "run_key"):
        assert value("a", field) == value("a_copy", field) != value("b", field), field
    tables = {name: json.loads(value(name, "calibration_tables")) for name in info}
    for name, entries in tables.items():
        assert [t["path"] for t in entries] == TABLES, entries
        paths = [(output / name / t["path"]).resolve() for t in entries]
        assert json.loads(value(name, "calibration_paths")) == list(map(str, paths)), name
        for entry, path in zip(entries, paths):
            assert entry["md5"] == hashlib.md5(path.read_bytes()).hexdigest() and entry["text"].encode() == path.read_bytes(), path
    changed = [x["path"] for x, y in zip(tables["a"], tables["b"]) if x != y]
    assert changed == [TABLES[2]], changed
    print("PASS the output identifies the changed table; the same tables give the same calibration_md5 and run_key", flush=True)

    tool = lambda script, *arguments: subprocess.run([sys.executable, str(cocoa / "util" / script), *map(str, arguments)],
                                                     capture_output=True, text=True, timeout=300)
    files = {name: output / name / "out.root" for name in info}
    result = tool("compare_outputs.py", files["a"], files["a_copy"])
    assert result.returncode == 0, result.stdout[-2000:] + result.stderr
    result = tool("compare_outputs.py", files["a"], files["b"])
    assert result.returncode == 1 and "calibration_md5" in result.stdout and "calibration_paths" not in result.stdout, result.stdout[-2000:]
    result = tool("merge_outputs.py", output / "merged.root", files["a"], files["b"])
    assert result.returncode == 0 and "RunInfo.calibration_md5 differs" in result.stdout and "calibration_paths" not in result.stdout, \
        result.stdout + result.stderr
    result = tool("merge_outputs.py", output / "twice.root", files["a"], files["a_copy"])
    assert result.returncode == 1 and "the same run twice" in result.stderr, result.stdout + result.stderr
    print("PASS comparison and merge name the difference", flush=True)

    sys.path.insert(0, str(cocoa / "util"))
    import validate_output as validate
    with uproot.open(output / "merged.root", handler=LOCAL) as f:
        merged = f["RunInfo"].arrays(library="np")
    assert not validate.calibration_problems(merged), validate.calibration_problems(merged)

    def altered(row=1, **fields):
        new = {k: v.copy() for k, v in merged.items()}
        for field, change in fields.items():
            if change is None:
                del new[field]
            else:
                new[field][row] = change
        return validate.calibration_problems(new)

    entries = json.loads(str(merged["calibration_tables"][1]))
    text = lambda **change: json.dumps([{**entries[0], **change}, *entries[1:]])
    cases = {
        **{f"{field} missing": altered(**{field: None}) for field in FIELDS},
        "other text": altered(calibration_tables=text(text="pt_min,sigma d0\n0,1\n")),
        "other digest": altered(calibration_tables=text(md5="0" * 32)),
        "other path": altered(calibration_tables=text(path="./other.csv")),
        "other total": altered(calibration_md5=str(merged["calibration_md5"][0])),
        "table missing": altered(calibration_tables=json.dumps(entries[1:])),
        "no text": altered(calibration_tables=json.dumps([{"path": "a", "md5": "b"}] * 8)),
        "text not a string": altered(calibration_tables=text(text=1)),
        "not JSON": altered(calibration_tables="tables"),
        "not a list": altered(calibration_tables="{}"),
        "a number": altered(calibration_tables="1"),
        "path missing": altered(calibration_paths="[]"),
        "path empty": altered(calibration_paths=json.dumps([""] * 8)),
        "paths a string": altered(calibration_paths='"12345678"'),
        "first row": altered(0, calibration_tables=text()),
    }
    for name, problems in cases.items():
        assert problems, f"validator misses: {name}"
    assert altered(calibration_tables=text(text="\ufffd")) == [], "bytes that are not UTF-8"
    print(f"PASS validator: {len(cases)} corruptions reported", flush=True)
    print("PASS: calibration tables", flush=True)


if __name__ == "__main__":
    main()

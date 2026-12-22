"""Regressions for util/cmssw/dump_cms_tracker.sh (issues #231, #235, #236, #249).

Run: python COCOA/tests/test_cms_dump_script.py [SCRIPT]
Needs bash and the Python standard library, not CMSSW: a stand-in for the CMS
setup script (CMSSET_DEFAULT) provides scram and a cmsRun that writes a small
CMS-like GDML file.

Checks:
- #249: the --tracker-xml directory survives, also when it is the directory
  earlier versions staged to, lies below it or is a symbolic link to it; a
  failed cmsRun, a cmsRun without output, a failed extraction, an interrupted
  run and a failed publication leave the last dump, tracker, logs and records
  byte for byte, and keep the log of the failed attempt; if they cannot be put
  back, the staging directory with them is kept and named;
- #231: --reuse-dump changes neither the dump nor its generation log and
  record, whatever release is set; a dump or tkLayout XML that does not match
  the record is refused, as is a damaged record; without a record the origin
  is "unknown"; a failed checksum stops the run before anything is published; tags
  A with --with-timing and A_with_timing keep separate logs and records;
- #235: any failed step of the CMSSW setup, or an environment of another
  release or architecture, stops the run with a message and without calling a
  cmsRun that is in PATH;
- #236: only the documented scenarios are accepted; --with-timing needs a
  Phase-2 scenario and a timing layer placed inside the tracker.
"""

from concurrent.futures import ThreadPoolExecutor
import hashlib
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import tempfile
import time

COCOA = Path(__file__).resolve().parents[1]
SCRIPT = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else COCOA / "util/cmssw/dump_cms_tracker.sh"
RELEASE, ARCH = "CMSSW_16_1_4", "el9_amd64_gcc13"
VARIANTS = ("FlatMinus10Percent", "FlatMinus05Percent", "FlatPlus05Percent", "FlatPlus10Percent", "ZeroMaterial")
SCENARIOS = ("2016", "2017", "2018", "2024", "2026", "Run4D114", "Run4D121",
             *(year + variant for year in ("2018", "2024") for variant in VARIANTS))

# STUB selects what goes wrong. The release area has its own cmsRun; the one
# in OUTSIDE stands for an inherited CMSSW environment.
CMSSET = r'''
[[ "$STUB" == source_fails ]] && return 1
arch=overwritten_by_the_setup_script
scram() {
    if [[ "$1" == -a ]]; then
        [[ "$STUB" == project_fails ]] && return 1
        mkdir -p "$4/src" "$4/bin/$2" && cp "$STUB_CMSRUN" "$4/bin/$2/cmsRun"
        return
    fi
    [[ "$STUB" == runtime_fails ]] && return 1
    [[ "$STUB" == runtime_empty ]] && return 0
    local base="$(cd .. && pwd)" version="$(basename "$(cd .. && pwd)")" arch="$SCRAM_ARCH" bin
    bin="$base/bin/$arch"
    [[ "$STUB" == other_release ]] && version=CMSSW_15_0_0
    [[ "$STUB" == other_area ]] && base="$OUTSIDE"
    [[ "$STUB" == other_arch ]] && arch=el8_amd64_gcc12
    [[ "$STUB" == no_cmsrun_in_release || "$STUB" == wrong_* ]] && bin=/nonexistent
    # Like the real runtime of a full release, this does not set CMSSW_FULL_RELEASE_BASE.
    [[ "$STUB" == wrong_full_release_base ]] && echo "export CMSSW_FULL_RELEASE_BASE='$OUTSIDE'"
    local release_base="$base"
    [[ "$STUB" == wrong_release_base ]] && release_base="$OUTSIDE"
    echo "export CMSSW_VERSION='$version' CMSSW_BASE='$base' CMSSW_RELEASE_BASE='$release_base' SCRAM_ARCH='$arch' PATH='$bin:$PATH'"
}
'''
CMSRUN = r'''#!/usr/bin/env bash
echo called >> "$CALLS"
echo "stand-in cmsRun of $CMSSW_VERSION, attempt $ATTEMPT"
for argument in "$@"; do
    [[ "$argument" == output=* ]] && output="${argument#output=}"
    [[ "$argument" == trackerxml=* ]] && { ls "$CMSSW_BASE/src/${argument#trackerxml=}"/*.xml > /dev/null || exit 1; }
done
[[ "$STUB" == cmsrun_fails ]] && exit 1
[[ "$STUB" == cmsrun_no_output ]] && exit 0
[[ "$STUB" == cmsrun_slow ]] && sleep 3
cp "$DUMP" "$output"
'''


def gdml(dd4hep=False, timing="inside", tracker=True):
    """World with a tracker, beam-pipe pieces and optionally a Barrel Timing Layer inside or beside the tracker."""
    prefix = ("tracker_", "beampipe_") if dd4hep else ("", "")
    names = [prefix[0] + "Tracker"] * tracker + [f"{prefix[1]}BeamTube{i}" for i in (1, 2, 3, 4)]
    def volume(name, daughters=()):
        placed = "".join(f'<physvol name="{d}_PV"><volumeref ref="{d}0x1"/></physvol>' for d in daughters)
        return f'<volume name="{name}0x1"><materialref ref="Air0x1"/><solidref ref="Box0x1"/>{placed}</volume>'
    layer = "BarrelTimingLayer"
    inside, beside = [layer] * (timing == "inside"), [layer] * (timing == "beside")
    volumes = [volume(layer)] * (timing is not None) + [volume(n, inside if n.endswith("Tracker") else ()) for n in names]
    return ('<?xml version="1.0"?>\n<gdml><define/><materials><material name="Air0x1" Z="7"><D value="0.001"/>'
            '<atom value="14"/></material></materials><solids><box name="Box0x1" x="1" y="1" z="1"/></solids>'
            f'<structure>{"".join(volumes)}{volume("World", names + beside)}</structure>'
            '<setup name="Default" version="1.0"><world ref="World0x1"/></setup></gdml>\n')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def contents(folder):
    return {str(p.relative_to(folder)): p.read_bytes() for p in sorted(folder.rglob("*")) if p.is_file()}


class Case:
    """A scratch folder with an output directory, a CMSSW area and an inherited cmsRun."""

    def __init__(self, root, name):
        self.folder = root / name
        self.out = self.folder / "out"
        self.area = self.folder / "area"
        self.exports = self.area / RELEASE / "src/COCOA/TkLayoutExport"
        outside = self.folder / "outside/bin" / ARCH
        outside.mkdir(parents=True)
        self.out.mkdir()
        self.calls = self.folder / "calls"
        (self.folder / "cmsset.sh").write_text(CMSSET)
        for path in (outside / "cmsRun", self.folder / "cmsRun.release"):
            path.write_text(CMSRUN)
            path.chmod(0o755)
        self.dump = self.folder / "dump.gdml"
        self.dump.write_text(gdml())
        self.attempt = 0
        self.env = {**os.environ, "CMSSET_DEFAULT": str(self.folder / "cmsset.sh"), "CMSSW_AREA": str(self.area),
                    "STUB_CMSRUN": str(self.folder / "cmsRun.release"), "OUTSIDE": str(self.folder / "outside"),
                    "CALLS": str(self.calls), "DUMP": str(self.dump), "PATH": f"{outside}:{os.environ['PATH']}"}
        for name in ("SCRAM_ARCH", "CMSSW_RELEASE", "CMSSW_RELEASE_BASE", "CMSSW_FULL_RELEASE_BASE"):
            self.env.pop(name, None)

    def run(self, *arguments, stub="", expected=0, env=None, interrupt=False, stage_kept=False):
        self.attempt += 1
        command = ["bash", str(SCRIPT), arguments[0], str(self.out), *map(str, arguments[1:])]
        process = subprocess.Popen(command, cwd=self.folder, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                                   env={**self.env, "STUB": stub, "ATTEMPT": str(self.attempt), **(env or {})})
        if interrupt:
            deadline = time.monotonic() + 30
            while not self.calls.exists() and time.monotonic() < deadline:
                time.sleep(0.05)
            process.send_signal(signal.SIGTERM)
        text = process.communicate(timeout=120)[0]
        assert process.returncode == expected, f"{command}: exit {process.returncode}, expected {expected}\n{text}"
        assert len(list(self.out.glob(".*"))) == stage_kept, f"staging directories: {list(self.out.glob('.*'))}\n{text}"
        return text

    def tool(self, name, body):
        """Environment in which a shell script runs before the command NAME, which it can stop with exit."""
        tools = self.folder / f"tools_{self.attempt}"
        tools.mkdir()
        (tools / name).write_text(f'#!/usr/bin/env bash\n{body}\nexec {shutil.which(name)} "$@"\n')
        (tools / name).chmod(0o755)
        return {"PATH": f"{tools}:{self.env['PATH']}"}

    def xml(self, path, revision="1"):
        path.mkdir(parents=True)
        (path / "tracker.xml").write_text(f"<!--\n tkLayout revision: {revision}\n-->\n<x/>\n")
        (path / "pixel.xml").write_text("<x/>\n")
        (path / "notes.txt").write_text("unrelated file\n")
        return path

    def record(self, stem):
        return (self.out / f"{stem}.provenance.txt").read_text()


# --- #236 -------------------------------------------------------------------------
def scenarios(root):
    case = Case(root, "scenarios")
    def accepted(scenario):
        full = case.out / f"cms_{scenario}_full.gdml"
        full.write_text(gdml(dd4hep=scenario.startswith("202")))
        result = subprocess.run(["bash", str(SCRIPT), scenario, str(case.out), "--reuse-dump"], env=case.env,
                                capture_output=True, text=True, timeout=60)
        assert result.returncode == 0 and (case.out / f"cms_{scenario}_tracker.gdml").exists(), (scenario, result)
    with ThreadPoolExecutor(8) as pool:
        list(pool.map(accepted, SCENARIOS))
    before = contents(case.out)
    for bad in ("2018FlatMinus50Percent", "2024FlatPercent", "2018FlatPlus10", "2018FlatMinus10PercentX", "2017ZeroMaterial",
                "2026FlatPlus10Percent", "Run4D110", "Run4", "2018 ", ""):
        full = case.out / f"cms_{bad}_full.gdml"
        full.write_text(gdml())
        case.run(bad, "--reuse-dump", expected=2 if bad else 1)
        full.unlink()
    assert contents(case.out) == before, "a rejected scenario wrote files"
    missing = case.folder / "not_created"
    subprocess.run(["bash", str(SCRIPT), "2018FlatMinus50Percent", str(missing)], env=case.env, capture_output=True)
    assert not missing.exists() and not case.calls.exists()
    return f"{len(SCENARIOS)} documented scenarios accepted, others rejected before any file is written"


def timing(root):
    case = Case(root, "timing")
    for scenario in ("2016", "2018", "2024", "2018ZeroMaterial"):
        assert "no Barrel Timing Layer" in case.run(scenario, "--with-timing", expected=2)
    assert not contents(case.out) and not case.calls.exists()
    for layer in (None, "beside"):
        case.dump.write_text(gdml(timing=layer))
        text = case.run("Run4D121", "--with-timing", expected=1)
        assert "'BarrelTimingLayer' is placed inside the kept volumes" in text, text
        assert not list(case.out.glob("*.gdml"))
    case.dump.write_text(gdml())
    for scenario in ("Run4D114", "Run4D121"):
        case.run(scenario)
        case.run(scenario, "--with-timing", "--reuse-dump")
        assert "BarrelTimingLayer" not in (case.out / f"cms_{scenario}_tracker.gdml").read_text().split("-->")[1]
        assert "BarrelTimingLayer" in (case.out / f"cms_{scenario}_tracker_with_timing.gdml").read_text().split("-->")[1]
    return "--with-timing needs a Phase-2 scenario and a layer placed inside the tracker"


# --- #249 -------------------------------------------------------------------------
def xml_input(root):
    case = Case(root, "xml_input")
    direct = case.xml(case.exports / "A")
    nested = case.xml(case.exports / "B/deeper/B")
    alias = case.folder / "C"
    alias.symlink_to(case.xml(case.exports / "C"), target_is_directory=True)
    # The export directory exists before the release area is set up.
    (case.area / RELEASE / "bin" / ARCH).mkdir(parents=True)
    release_cmsrun = case.area / RELEASE / "bin" / ARCH / "cmsRun"
    release_cmsrun.write_text(CMSRUN)
    release_cmsrun.chmod(0o755)
    before = contents(case.exports)
    for directory, tag in ((direct, None), (nested, None), (alias, None), (direct, "B"), (nested, "deeper")):
        for stub in ("", "cmsrun_fails"):
            case.run("Run4D121", "--tracker-xml", directory, *(("--tag", tag) if tag else ()), stub=stub,
                     expected=1 if stub else 0)
            assert contents(case.exports) == before, (directory, tag, stub)
    record = case.record("cms_Run4D121_A_full")
    for name in ("tracker.xml", "pixel.xml"):
        assert f"{sha(direct / name)}  {name}" in record, record
    assert "tkLayout revision: 1" in record
    empty = case.folder / "empty"
    empty.mkdir()
    assert "no .xml files" in case.run("Run4D121", "--tracker-xml", empty, expected=2)
    return "input XML untouched for identical, nested and symlinked staging paths"


def failures(root):
    results = []
    for name in ("cmsrun_fails", "cmsrun_no_output", "extraction_fails", "truncated", "interrupted", "publication_fails"):
        case = Case(root, name)
        case.run("2018")
        before = contents(case.out)
        case.calls.unlink()
        arguments = dict(stub=name if name.startswith("cmsrun") else "", expected=1)
        case.dump.write_text(gdml(timing=None))    # a different geometry
        if name == "extraction_fails":
            case.dump.write_text(gdml(tracker=False))
        elif name == "truncated":
            case.dump.write_text(gdml()[:-200])
        elif name == "interrupted":
            arguments = dict(stub="cmsrun_slow", expected=143, interrupt=True)
        elif name == "publication_fails":
            # The last move into OUTDIR fails; the restoring moves work.
            arguments["env"] = case.tool("mv", '[[ "${@: -2:1}" == */new/*_tracker.provenance.txt ]] && exit 1')
        text = case.run("2018", **arguments)
        after = contents(case.out)
        failed = [n for n in after if ".failed-" in n]
        assert len(failed) == 1 and failed[0] in text, (name, sorted(after), text)
        assert b"stand-in cmsRun" in after.pop(failed[0]) and after == before, f"{name}: earlier files changed: {text}"
        results.append(name)
        # The dump that was kept can still be reused, and a later run replaces the whole set.
        case.run("2018", "--reuse-dump")
        case.dump.write_text(gdml(timing="beside"))
        case.run("2018")
        full = case.out / "cms_2018_full.gdml"
        assert full.read_text() == case.dump.read_text() and sha(full) in case.record("cms_2018_full")
        assert sha(full) in case.record("cms_2018_tracker")
    return f"earlier files unchanged and failure log kept: {', '.join(results)}"


def rollback(root):
    # Every move to one destination fails, also those of the cleanup.
    names = [f"cms_2018_{part}.{suffix}" for part in ("full", "tracker") for suffix in ("gdml", "log", "provenance.txt")]
    for name in names:
        case = Case(root, f"rollback_{name}")
        case.run("2018")
        before = contents(case.out)
        case.dump.write_text(gdml(timing=None))
        text = case.run("2018", expected=1, env=case.tool("mv", f'[[ "${{@: -1}}" == */out/{name} ]] && exit 1'))
        after = {n: b for n, b in contents(case.out).items() if ".failed-" not in n}
        assert after == before and "earlier files unchanged" in text, (name, sorted(after), text)

    # The new full dump is in place and the earlier one cannot be moved back.
    case = Case(root, "rollback_incomplete")
    case.run("2018")
    before = contents(case.out)
    case.dump.write_text(gdml(timing=None))
    body = '[[ "${@: -1}" == */out/cms_2018_tracker.gdml || "${@: -2:1}" == */old/cms_2018_full.gdml ]] && exit 1'
    text = case.run("2018", expected=1, env=case.tool("mv", body), stage_kept=True)
    stage, = case.out.glob(".*")
    saved = stage / "old/cms_2018_full.gdml"
    assert saved.read_bytes() == before["cms_2018_full.gdml"] and str(saved) in text and f"kept {stage}" in text, text
    assert "NOT completely restored" in text and "earlier files unchanged" not in text, text
    for name in names[1:]:
        assert (case.out / name).read_bytes() == before[name], name

    # First run: there is nothing to restore, and no file of the failed run stays.
    case = Case(root, "rollback_first_run")
    case.run("2018", expected=1, env=case.tool("mv", '[[ "${@: -1}" == */out/cms_2018_tracker.gdml ]] && exit 1'))
    assert all(".failed-" in n for n in contents(case.out)), sorted(contents(case.out))
    return f"a destination that stays unwritable ({len(names)} files) loses nothing; incomplete rollback keeps the earlier file"


# --- #231 -------------------------------------------------------------------------
def checksums(root):
    """sha256sum fails, or prints nothing, at its n-th call: nothing is published."""
    for what, arguments in (("generation", ()), ("reuse", ("--reuse-dump",))):
        case = Case(root, f"checksums_{what}")
        export = case.xml(case.folder / "A")
        command = ("Run4D121", "--tracker-xml", export, *arguments)
        case.run("Run4D121", "--tracker-xml", export)
        before = contents(case.out)
        count = case.folder / "count"
        case.run(*command, env=case.tool("sha256sum", f'echo >> "{count}"'))
        calls = len(count.read_text())
        assert calls == {"generation": 6, "reuse": 4}[what], calls   # 2 x 2 XML files or 2, full dump, tracker
        after = contents(case.out)
        assert set(after) == set(before)
        for status in (1, 0):
            for n in range(1, calls + 1):
                count.write_text("")
                text = case.run(*command, expected=1, env=case.tool(
                    "sha256sum", f'echo >> "{count}"; (($(wc -l < "{count}") == {n})) && exit {status}'))
                assert "cannot compute the" in text and "checksum" in text, (what, status, n, text)
                assert {k: v for k, v in contents(case.out).items() if ".failed-" not in k} == after, (what, status, n)
    return "a failed checksum of the XML, dump or tracker stops the run before publication"


def damaged_records(root):
    case = Case(root, "damaged_records")
    case.run("2018")
    record = case.out / "cms_2018_full.provenance.txt"
    good, full = record.read_text(), case.out / "cms_2018_full.gdml"
    line = f"{sha(full)}  {full.name}\n"
    assert line in good
    damaged = {"blank checksum": good.replace(sha(full), ""), "short checksum": good.replace(sha(full), sha(full)[:-1]),
               "no checksum line": good.replace(line, ""), "two checksums": good + line, "empty": "",
               "no scenario": good.replace("scenario:", "x:"), "no release": good.replace("release:", "x:")}
    for changed in (False, True):
        if changed:
            full.write_text(full.read_text() + "\n")
        for name in (record, case.out / "cms_2018.provenance.txt"):    # current and earlier file name
            record.unlink(missing_ok=True)
            for what, text in damaged.items():
                name.write_text(text)
                before = contents(case.out)
                assert "is damaged" in case.run("2018", "--reuse-dump", expected=1), (name, what)
                assert contents(case.out) == before, (name, what)
            name.unlink()
    case.run("2018", "--reuse-dump")
    assert "unknown (no generation record)" in case.record("cms_2018_tracker")
    return f"{len(damaged)} kinds of damaged record refused, also under the earlier file name; no record still works"


def reuse(root):
    case = Case(root, "reuse")
    export = case.xml(case.folder / "A")
    generation = [f"cms_Run4D121_A_full.{suffix}" for suffix in ("gdml", "log", "provenance.txt")]
    case.run("Run4D121", "--tracker-xml", export)
    original = contents(case.out)
    case.run("Run4D121", "--tracker-xml", export, "--reuse-dump", "--with-timing", env={"CMSSW_RELEASE": "CMSSW_15_0_0"})
    after = contents(case.out)
    assert {n: after[n] for n in original} == original, "reuse changed the files of the first run"
    record = case.record("cms_Run4D121_A_tracker_with_timing")
    assert RELEASE in record and "CMSSW_15_0_0" not in record and sha(export / "tracker.xml") in record, record
    assert sha(case.out / "cms_Run4D121_A_tracker_with_timing.gdml") in record

    # Changed XML, and a changed dump, do not match the record.
    (export / "tracker.xml").write_text("<!--\n tkLayout revision: 2\n-->\n<x/>\n")
    assert "are not the ones" in case.run("Run4D121", "--tracker-xml", export, "--reuse-dump", expected=1)
    case.xml(case.folder / "same/A")
    (case.folder / "same/A/extra.xml").write_text("<x/>")
    assert "extra.xml" in case.run("Run4D121", "--tracker-xml", case.folder / "same/A", "--reuse-dump", expected=1)
    assert contents(case.out) == after
    full = case.out / generation[0]
    full.write_text(full.read_text() + "\n")
    text = case.run("Run4D121", "--tracker-xml", export, "--reuse-dump", expected=1)
    assert "is not the dump described by" in text, text

    # No record: nothing is attributed to the current environment or XML.
    (case.out / generation[2]).unlink()
    case.run("Run4D121", "--tracker-xml", export, "--reuse-dump")
    record = case.record("cms_Run4D121_A_tracker")
    assert "unknown (no generation record)" in record and "CMSSW_" not in record and "tracker.xml" not in record, record
    assert not (case.out / generation[2]).exists()

    # A dump renamed together with its record is still the other scenario.
    case = Case(root, "reuse_other_scenario")
    case.run("2018")
    text = (case.out / "cms_2018_full.provenance.txt").read_text()
    (case.out / "cms_2017_full.gdml").write_bytes((case.out / "cms_2018_full.gdml").read_bytes())
    (case.out / "cms_2017_full.provenance.txt").write_text(text.replace("cms_2018_full", "cms_2017_full"))
    assert "is scenario '2018'" in case.run("2017", "--reuse-dump", expected=1)
    return "generation log and record kept, mismatches refused, missing record gives 'unknown'"


def old_records(root):
    """cms_<SCENARIO>.provenance.txt of earlier versions: used if it is from the generation, never written."""
    case = Case(root, "old_records")
    full = case.out / "cms_2018_full.gdml"
    full.write_text(gdml())
    old = case.out / "cms_2018.provenance.txt"
    text = ("scenario:  2018 (Configuration.Geometry.GeometryExtended2018Reco_cff)\nera:       none\n"
            "release:   CMSSW_14_0_0 (el8_amd64_gcc12)\ndump:      cmsRun dump_gdml_cfg.py scenario=2018 dd4hep=0{} \n"
            "extract:   gdml_extract.py --keep OLD\nTracker_gdml volumes: OLD\n" + sha(full) + "  cms_2018_full.gdml\n" +
            64 * "0" + "  cms_2018_tracker.gdml\n")
    old.write_text(text.format(""))
    case.run("2018", "--reuse-dump")
    record = case.record("cms_2018_tracker")
    assert "CMSSW_14_0_0 (el8_amd64_gcc12)" in record and "OLD" not in record and 64 * "0" not in record, record
    assert old.read_text() == text.format("")
    old.write_text(text.format(" (existing dump reused)"))
    case.run("2018", "--reuse-dump")
    record = case.record("cms_2018_tracker")
    assert "unknown" in record and "CMSSW_14_0_0" not in record, record
    old.write_text(text.format("").replace(sha(full), 64 * "1"))
    assert "is not the dump described by" in case.run("2018", "--reuse-dump", expected=1)
    return "records of earlier versions used only if they describe the generation"


def tags(root):
    options = {"A_tracker_with_timing": ("--tag", "A", "--with-timing"), "A_with_timing_tracker": ("--tag", "A_with_timing")}
    for k, order in enumerate((list(options), list(options)[::-1])):
        case = Case(root, f"tags_{k}")
        export = case.xml(case.folder / "xml")
        for stem in order:
            case.dump.write_text(gdml() + f"<!-- {stem} -->\n")
            case.run("Run4D121", "--tracker-xml", export, *options[stem])
        for stem in options:
            tracker = case.out / f"cms_Run4D121_{stem}.gdml"
            assert f"{sha(tracker)}  {tracker.name}" in case.record(tracker.stem), stem
            assert tracker.name in tracker.with_suffix(".log").read_text(), stem
        fulls = [case.out / f"cms_Run4D121_{tag}_full" for tag in ("A", "A_with_timing")]
        assert all(sha(Path(f"{f}.gdml")) in Path(f"{f}.provenance.txt").read_text() for f in fulls)
    return "tag A with --with-timing and tag A_with_timing keep their own logs and records, in both orders"


# --- #235 -------------------------------------------------------------------------
def setup(root):
    messages = {"source_fails": "cannot source", "project_fails": "scram project", "runtime_fails": "scram runtime -sh",
                "runtime_empty": "gave no environment", "other_release": "release 'CMSSW_15_0_0' is active",
                "other_area": "project area", "other_arch": "architecture 'el8_amd64_gcc12' is active",
                "no_cmsrun_in_release": "is not from CMSSW_16_1_4", "wrong_release_base": "release base",
                "wrong_full_release_base": "full release base"}
    # Release bases inherited from another CMSSW environment do not vouch for its cmsRun.
    for name in ("CMSSW_RELEASE_BASE", "CMSSW_FULL_RELEASE_BASE"):
        case = Case(root, f"setup_inherited_{name}")
        text = case.run("2018", stub="no_cmsrun_in_release", expected=1, env={name: str(case.folder / "outside")})
        assert "is not from CMSSW_16_1_4" in text and not case.calls.exists(), (name, text)
    for stub, message in messages.items():
        case = Case(root, f"setup_{stub}")
        text = case.run("2018", stub=stub, expected=1)
        assert "CMSSW setup failed" in text and message in text, (stub, text)
        assert not case.calls.exists(), f"{stub}: cmsRun was called"
        assert not list(case.out.glob("*.gdml")), stub
    case = Case(root, "setup_works")
    text = case.run("2018", env={"CMSSW_FULL_RELEASE_BASE": str(case.folder / "outside")})
    assert f"release:   {RELEASE} ({ARCH})" in text and case.calls.read_text() == "called\n", text
    return f"{len(messages)} setup failures and inherited release bases stop the run without calling the inherited cmsRun"


def main():
    root = Path(tempfile.mkdtemp(prefix="cocoa-cms-dump-"))
    print(f"Artifacts: {root}", flush=True)
    groups = (scenarios, timing, xml_input, failures, rollback, checksums, damaged_records, reuse, old_records, tags, setup)
    failed = 0
    with ThreadPoolExecutor(len(groups)) as pool:
        for group, future in [(group, pool.submit(group, root)) for group in groups]:
            try:
                print(f"PASS {group.__name__}: {future.result()}", flush=True)
            except Exception as error:   # report every group
                failed += 1
                print(f"FAIL {group.__name__}: {type(error).__name__}: {str(error)[:1500]}", flush=True)
    if failed:
        sys.exit(1)
    print("PASS: dump_cms_tracker.sh", flush=True)


if __name__ == "__main__":
    main()

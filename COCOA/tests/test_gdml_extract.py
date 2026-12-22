"""Regressions for util/gdml_extract.py (issues #121, #137).

Run: python COCOA/tests/test_gdml_extract.py
Needs only the Python standard library; uses fixtures/synthetic_tracker.gdml
(described in test_gdml_tracker.py).

Checks:
- --keep keeps the volume with its contents and the chain of mothers, and
  drops other daughters, unused solids, materials and elements; every
  reference in the output is defined;
- --drop removes a volume wherever it is placed inside the kept volumes;
- --require accepts a volume placed inside a kept volume and rejects one that
  is placed elsewhere, dropped, or itself the kept volume (issue #236);
- the output is deterministic and its provenance comment is valid XML (no
  "--" inside the comment) and records the input checksum and the options;
- unknown, ambiguous, and kept-and-dropped volumes are rejected.
"""

import hashlib
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

COCOA = Path(__file__).resolve().parents[1]
SYNTHETIC_GDML = (COCOA / "tests/fixtures/synthetic_tracker.gdml").read_text()

TOOL = COCOA / "util/gdml_extract.py"
strip = lambda name: re.sub(r"0x[0-9a-f]+$", "", name)


def extract(folder, name, *options, expected=0):
    output = folder / f"{name}.gdml"
    result = subprocess.run([sys.executable, str(TOOL), str(folder / "input.gdml"), str(output), *options],
                            capture_output=True, text=True)
    assert result.returncode == expected, (name, result.returncode, result.stdout, result.stderr)
    return output, result.stdout + result.stderr


def content(path):
    root = ET.parse(path).getroot()
    volumes = {strip(v.get("name")): v for v in root.find("structure")}
    solids = {s.get("name") for s in root.find("solids")}
    materials = {m.get("name") for m in root.find("materials")}
    # Every reference must be defined.
    for v in root.find("structure"):
        assert v.find("solidref").get("ref") in solids, v.get("name")
        assert v.find("materialref").get("ref") in materials, v.get("name")
        for pv in v.iter("volumeref"):
            assert strip(pv.get("ref")) in volumes, pv.get("ref")
    for m in root.find("materials"):
        for child in m:
            if child.get("ref"):
                assert child.get("ref") in materials, (m.get("name"), child.get("ref"))
    daughters = {name: sorted(strip(pv.find("volumeref").get("ref")) for pv in v.findall("physvol"))
                 for name, v in volumes.items()}
    return daughters, {strip(n) for n in materials}, root


def main():
    folder = Path(tempfile.mkdtemp(prefix="cocoa-gdml-extract-"))
    print(f"Artifacts: {folder}", flush=True)
    (folder / "input.gdml").write_text(SYNTHETIC_GDML)
    sha = hashlib.sha256((folder / "input.gdml").read_bytes()).hexdigest()

    # --- keep ---------------------------------------------------------------
    first, _ = extract(folder, "shell", "--keep", "Shell")
    second, _ = extract(folder, "shell_again", "--keep", "Shell")
    assert first.read_bytes() == second.read_bytes(), "output not deterministic"
    daughters, materials, root = content(first)
    assert daughters == {"World": ["Holder", "Holder"], "Holder": ["Shell"], "Shell": []}, daughters
    assert materials == {"Lead", "Vacuum", "Pb", "H"}, materials
    comment = first.read_text().split("-->")[0]
    assert sha in comment and "kept volumes: Shell" in comment and "mother volumes kept for placement: Holder, World" in comment
    assert "--" not in comment.split("<!--", 1)[1], "'--' inside the XML comment"
    print("PASS keep: contents and mothers kept, the rest dropped, all references defined, deterministic", flush=True)

    both, _ = extract(folder, "shell_slab", "--keep", "Shell", "--keep", "Slab")
    daughters, _, _ = content(both)
    assert daughters["World"] == ["Arm", "Holder", "Holder"] and daughters["Arm"] == ["Slab"], daughters
    print("PASS keep: two volumes in different mothers", flush=True)

    # --- drop ---------------------------------------------------------------
    crowd, _ = extract(folder, "crowd", "--keep", "Crowd")
    assert content(crowd)[0]["Crowd"] == ["CrowdBox", "CrowdBox"]
    holder, out = extract(folder, "holder_without_shell", "--keep", "Holder", "--drop", "Shell")
    daughters, materials, _ = content(holder)
    assert daughters == {"World": ["Holder", "Holder"], "Holder": []}, daughters
    assert "Lead" not in materials, "material of the dropped volume kept"
    assert "dropped 1 placements of Shell" in out
    assert "dropped volumes: Shell (1 placements)" in holder.read_text().split("-->")[0]
    print("PASS drop: the volume and what only it used are removed", flush=True)

    required, _ = extract(folder, "require", "--keep", "Holder", "--require", "Shell")
    plain, _ = extract(folder, "require_plain", "--keep", "Holder")
    assert required.read_bytes() == plain.read_bytes(), "--require changed the output"
    print("PASS require: a volume inside the kept one accepted", flush=True)

    # --- rejected -------------------------------------------------------------
    for name, options, message in (("unknown", ("--keep", "Nope"), "no volume named 'Nope'"),
                                   ("ambiguous", ("--keep", "Dup"), "'Dup' is ambiguous"),
                                   ("unknown_drop", ("--keep", "Shell", "--drop", "Nope"), "no volume named 'Nope' to drop"),
                                   ("kept_and_dropped", ("--keep", "Shell", "--drop", "Shell"), "both kept and dropped"),
                                   ("required_elsewhere", ("--keep", "Holder", "--require", "Slab"), "no volume 'Slab' is placed inside"),
                                   ("required_dropped", ("--keep", "Holder", "--drop", "Shell", "--require", "Shell"),
                                    "no volume 'Shell' is placed inside"),
                                   ("required_itself", ("--keep", "Shell", "--require", "Shell"), "no volume 'Shell' is placed inside")):
        _, out = extract(folder, name, *options, expected=1)
        assert message in out, (name, out)
        print(f"PASS {name}: rejected", flush=True)
    print("PASS: gdml_extract", flush=True)


if __name__ == "__main__":
    main()

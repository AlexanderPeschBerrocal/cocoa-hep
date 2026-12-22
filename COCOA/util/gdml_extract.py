#!/usr/bin/env python3
"""Extract a self-contained sub-geometry from a GDML file.

Keeps the logical volumes named with --keep (by their name without the
0x... pointer suffix that Geant4's GDML writer appends) with everything inside
them, and the chain of mother volumes from the world down to them. Other
daughters of those mothers are dropped, and so are all solids, materials,
elements and isotopes that nothing kept refers to. Volumes therefore keep
their global position: a volume placed at (x, y, z) in the world of the input
sits at the same place in the world of the output.

--drop removes a volume, with everything inside it, wherever it is placed
inside the kept volumes (e.g. a timing layer inside a tracker envelope). The
space it occupied keeps the material of its mother.

--require fails unless a volume of that name is placed somewhere inside the
kept volumes (e.g. to make sure that a timing layer is in the output).

Auxiliary information (per-volume production cuts, regions in <userinfo>) is
dropped by default: COCOA does not import it (--keep-auxiliary keeps it).

The output starts with a comment that records the input file and its SHA-256
and the kept and dropped volumes. The same input and options give the same output
file.

Example (CMS Phase-1 tracker and the beam pipe inside it, docs/gdml_tracker.md):

    python3 COCOA/util/gdml_extract.py cms_2018_full.gdml cms_2018_tracker.gdml \\
        --keep Tracker --keep BeamTube1 --keep BeamTube2 --keep BeamTube3

Only the Python standard library is needed.
"""

import argparse
import hashlib
import os
import re
import sys
import xml.etree.ElementTree as ET

POINTER_SUFFIX = re.compile(r"0x[0-9a-fA-F]+$")
PLACEMENT_TAGS = ("physvol", "replicavol", "paramvol", "divisionvol")
# Solid children that refer to other solids: boolean operands, multi-union
# nodes (<solid>) and scaled solids (<solidref>). A reflectedSolid names its
# solid in the "solid" attribute.
SOLID_REF_TAGS = ("first", "second", "solid", "solidref")


def strip(name):
    return POINTER_SUFFIX.sub("", name)


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def daughter_refs(volume):
    """Names of the volumes placed inside a volume or assembly."""
    refs = []
    for placement in volume:
        if placement.tag in PLACEMENT_TAGS:
            refs.extend(ref.get("ref") for ref in placement.iter("volumeref"))
    return refs


def extract(root, keep_names, keep_auxiliary=False, drop_names=(), require_names=()):
    structure = root.find("structure")
    volumes = {volume.get("name"): volume for volume in structure}
    world = root.find("setup/world").get("ref")

    by_stripped = {}
    for name in volumes:
        by_stripped.setdefault(strip(name), []).append(name)

    # Dropped volumes: remove every placement of them (all volumes of that name).
    drop = set()
    for name in drop_names:
        matches = by_stripped.get(name) or ([name] if name in volumes else [])
        if not matches:
            raise SystemExit(f"gdml_extract: no volume named '{name}' to drop")
        if name in keep_names:
            raise SystemExit(f"gdml_extract: '{name}' is both kept and dropped")
        drop.update(matches)
    n_dropped = 0
    for volume in structure:
        for placement in list(volume):
            if placement.tag in PLACEMENT_TAGS and any(
                    ref.get("ref") in drop for ref in placement.iter("volumeref")):
                volume.remove(placement)
                n_dropped += 1
    keep = set()
    for name in keep_names:
        matches = by_stripped.get(name) or ([name] if name in volumes else [])
        if not matches:
            raise SystemExit(f"gdml_extract: no volume named '{name}'")
        if len(matches) > 1:
            raise SystemExit(f"gdml_extract: '{name}' is ambiguous: {', '.join(matches)}")
        keep.add(matches[0])

    # Volumes inside the kept ones.
    inside = set()
    stack = list(keep)
    while stack:
        name = stack.pop()
        if name in inside:
            continue
        inside.add(name)
        stack.extend(daughter_refs(volumes[name]))

    placed_inside = {strip(ref) for name in inside for ref in daughter_refs(volumes[name])}
    for name in require_names:
        if name not in placed_inside:
            raise SystemExit(f"gdml_extract: no volume '{name}' is placed inside the kept volumes")

    # Mothers on a path from the world to a kept volume.
    ancestors = set()
    memo = {}

    def leads_to_kept(name):
        # GDML volume graphs are acyclic (a volume is defined before it is placed).
        if name in inside:
            return True
        if name not in memo:
            found = False
            for daughter in set(daughter_refs(volumes[name])):
                found = leads_to_kept(daughter) or found
            if found:
                ancestors.add(name)
            memo[name] = found
        return memo[name]

    sys.setrecursionlimit(max(10000, sys.getrecursionlimit()))
    if not leads_to_kept(world):
        raise SystemExit("gdml_extract: none of the kept volumes is placed in the world")
    kept_volumes = inside | ancestors
    missing = [volumes[name] for name in keep if name not in kept_volumes]
    assert not missing

    # Drop the other daughters of the mothers, and unused volumes.
    for name in ancestors - inside:
        volume = volumes[name]
        for placement in list(volume):
            if placement.tag in PLACEMENT_TAGS and not any(
                    ref.get("ref") in kept_volumes for ref in placement.iter("volumeref")):
                volume.remove(placement)
    for volume in list(structure):
        if volume.get("name") not in kept_volumes:
            structure.remove(volume)
        elif not keep_auxiliary:
            for auxiliary in volume.findall("auxiliary"):
                volume.remove(auxiliary)

    # Solids, following boolean operands.
    solids_section = root.find("solids")
    solids = {solid.get("name"): solid for solid in solids_section}
    used_solids = set()
    stack = [volume.find("solidref").get("ref") for volume in structure if volume.find("solidref") is not None]
    while stack:
        name = stack.pop()
        if name in used_solids:
            continue
        used_solids.add(name)
        if solids[name].get("solid"):
            stack.append(solids[name].get("solid"))
        for child in solids[name].iter():
            if child.tag in SOLID_REF_TAGS and child.get("ref"):
                stack.append(child.get("ref"))
    for solid in list(solids_section):
        if solid.get("name") not in used_solids:
            solids_section.remove(solid)

    # Materials, elements and isotopes (fractions and composites refer to
    # materials, elements or isotopes).
    materials_section = root.find("materials")
    entries = {entry.get("name"): entry for entry in materials_section}
    used_materials = set()
    stack = [volume.find("materialref").get("ref") for volume in structure if volume.find("materialref") is not None]
    while stack:
        name = stack.pop()
        if name in used_materials or name not in entries:
            # Not defined in the file: a NIST name resolved by Geant4.
            continue
        used_materials.add(name)
        for child in entries[name]:
            if child.get("ref") and child.tag in ("fraction", "composite"):
                stack.append(child.get("ref"))
    for entry in list(materials_section):
        if entry.get("name") not in used_materials:
            materials_section.remove(entry)

    if not keep_auxiliary:
        userinfo = root.find("userinfo")
        if userinfo is not None:
            root.remove(userinfo)

    return {
        "dropped_placements": n_dropped,
        "volumes": len(kept_volumes),
        "solids": len(used_solids),
        "materials": sum(1 for entry in materials_section if entry.tag == "material"),
        "mothers": sorted(strip(name) for name in ancestors - inside),
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("input")
    parser.add_argument("output")
    parser.add_argument("--keep", action="append", required=True, metavar="VOLUME",
                        help="logical volume to keep with its contents (name without the 0x suffix); repeatable")
    parser.add_argument("--drop", action="append", default=[], metavar="VOLUME",
                        help="volume to remove, with its contents, wherever it is placed; repeatable")
    parser.add_argument("--require", action="append", default=[], metavar="VOLUME",
                        help="fail unless this volume is placed inside a kept volume; repeatable")
    parser.add_argument("--keep-auxiliary", action="store_true",
                        help="keep per-volume auxiliary information and <userinfo> (regions)")
    args = parser.parse_args(argv)

    tree = ET.parse(args.input)
    root = tree.getroot()
    summary = extract(root, args.keep, args.keep_auxiliary, args.drop, args.require)

    provenance = (
        "\n  Extracted by COCOA/util/gdml_extract.py\n"
        f"  input:  {os.path.basename(args.input)}\n"
        f"  sha256: {sha256(args.input)}\n"
        f"  kept volumes: {', '.join(args.keep)}\n"
        + (f"  dropped volumes: {', '.join(args.drop)} ({summary['dropped_placements']} placements)\n"
           if args.drop else "")
        + f"  mother volumes kept for placement: {', '.join(summary['mothers'])}\n"
        f"  auxiliary information: {'kept' if args.keep_auxiliary else 'dropped'}\n")
    # "--" may not appear inside an XML comment (file names could contain it).
    root.insert(0, ET.Comment(provenance.replace("--", "- -")))
    ET.indent(tree, space="  ")
    tree.write(args.output, encoding="UTF-8", xml_declaration=True)
    print(f"{args.output}: {summary['volumes']} volumes, {summary['solids']} solids, "
          f"{summary['materials']} materials (mothers kept: {', '.join(summary['mothers'])})"
          + (f"; dropped {summary['dropped_placements']} placements of {', '.join(args.drop)}" if args.drop else ""))


if __name__ == "__main__":
    main()

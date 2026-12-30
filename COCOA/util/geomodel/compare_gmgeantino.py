#!/usr/bin/env python3
"""Cross-check COCOA's GDML material scan with GeoModel's gmgeantino (issue #325).

    compare_gmgeantino.py --cocoa BUILD/COCOA --gmgeantino BUILD/bin/gmgeantino --out DIR

Run in the COCOA runtime (setup_cvmfs.sh). DIR must not exist yet. Scans
support_before.gdml and support_after.gdml, which differ only in the thickness
of one passive aluminium tube, with both programs along the same directions and
compares the change of X/X0 (after minus before) with each other and with the
path length through the tube divided by its radiation length.

Without --gmgeantino only COCOA is compared with the expected path length.

Writes DIR/comparison.csv (one row per ray), DIR/comparison.md (tables),
DIR/comparison.png, and the macros, logs and ROOT files of every run. Exit
status 1 if a check fails. See docs/gmgeantino.md.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import xml.etree.ElementTree as ET

import numpy as np

HERE = Path(__file__).resolve().parent
COCOA_DIR = HERE.parents[1]
STATES = ("before", "after")
SUPPORT = "Support"
ETA_MAX = 1.99          # COCOA draws eta uniformly in +-ETA_MAX
N_RAYS = 400
SEED = 5
# gmgeantino always makes 500 eta bins; this range puts eta = 0 at a bin centre.
GM_BINS = 500
GM_ETA = (-2.004, 1.996)
# r-z maps of gmgeantino have 1000 x 1000 bins. Faces of the tubes (multiples of
# 0.5 mm in r) are at bin centres. Steps that start at r > 499.75 mm are not
# counted: only world vacuum is there.
GM_R = (-0.25, 499.75)
GM_Z = (-1001, 999)
GM_EVENTS = 5000       # each event picks one of the directions at random
TOLERANCE = 1e-6        # X/X0, absolute, per ray
# Radiation lengths in mm from the PDG (g/cm2 over g/cm3). The expected X/X0 uses
# the X0 that COCOA reports, so a wrong X0 would cancel in the comparison.
PDG_X0 = {"G4_Al": 10 * 24.01 / 2.699, "G4_Be": 10 * 65.19 / 1.848, "G4_Si": 10 * 21.82 / 2.329}
X0_TOLERANCE = 1e-3     # relative


def tubes(path):
    """{volume: (rmin, rmax, half length, material)}; all tubes are centred at the origin."""
    root = ET.parse(path).getroot()
    solids = {s.get("name"): s for s in root.find("solids").findall("tube")}
    placed = {p.find("volumeref").get("ref") for p in root.iter("physvol")
              if p.find("position") is None and p.find("rotation") is None}
    out = {}
    for volume in root.find("structure").findall("volume"):
        solid = solids.get(volume.find("solidref").get("ref"))
        if solid is not None:
            assert volume.get("name") in placed, f"{path}: {volume.get('name')} is not placed at the origin"
            out[volume.get("name")] = (float(solid.get("rmin")), float(solid.get("rmax")),
                                       float(solid.get("z")) / 2, volume.find("materialref").get("ref"))
    return out


def check_fixtures(paths):
    """The files may differ only in rmax of the support's solid."""
    texts = []
    for path in paths:
        root = ET.parse(path).getroot()
        volume = next(v for v in root.iter("volume") if v.get("name") == SUPPORT)
        solid = next(s for s in root.find("solids") if s.get("name") == volume.find("solidref").get("ref"))
        solid.set("rmax", "")
        texts.append(ET.canonicalize(ET.tostring(root), strip_text=True))
    assert texts[0] == texts[1], "the GDML files differ in more than the support thickness"
    before, after = (tubes(p) for p in paths)
    material = before[SUPPORT][3]
    assert [v[3] for v in before.values()].count(material) == 1, "the support material must be unique"
    assert before[SUPPORT] != after[SUPPORT], "the support does not change"
    return before, after


def path_length(tube, eta):
    """Length in mm of a straight ray from the origin inside a tube centred there."""
    rmin, rmax, half, _ = tube
    r_exit = np.minimum(rmax, half / np.maximum(np.abs(np.sinh(eta)), 1e-300))
    return np.maximum(r_exit - rmin, 0) * np.cosh(eta)


def execute(command, folder):
    with open(folder / "run.log", "w") as log:
        result = subprocess.run([str(c) for c in command], cwd=folder, stdout=log, stderr=subprocess.STDOUT, timeout=900)
    if result.returncode:
        sys.exit(f"{command[0]} failed with status {result.returncode}; see {folder / 'run.log'}")


def run_cocoa(executable, folder, gdml, volumes, eta_range, events):
    """Returns eta, phi, X/X0 outside the calorimeter, and {material: X0 in mm}."""
    import uproot
    folder.mkdir()
    for asset in ("tracking_configuration", "pflow_configuration"):
        (folder / asset).symlink_to(COCOA_DIR / asset, target_is_directory=True)
    text = (COCOA_DIR / "config/config_geantino_scan_cms_tracker.json").read_text()
    config = json.loads(re.sub(r"^\s*//.*$", "", text, flags=re.M))
    geometry = config["Geometry_definition"]
    geometry["Tracker_gdml"] = {"file": str(gdml), "volumes": volumes, "name_prefix": "GM_"}
    for system in ("ECAL", "HCAL"):  # the calorimeter is not used; fewer cells start faster
        geometry["Detector_granularity"][f"Number_of_pixels_{system}"] = [8, 8, 8]
    config.update(Save_geometry_json=False, Save_geometry_gdml=False)
    (folder / "config.json").write_text(json.dumps(config, indent=2))
    (folder / "scan.in").write_text(
        "/generator/select particleGun\n"
        f"/generator/geantino/eta {eta_range[0]!r} {eta_range[1]!r}\n"
        f"/generator/geantino/phi {-math.pi!r} {math.pi!r}\n/run/beamOn {events}\n")
    execute([executable, "-c", "config.json", "-m", "scan.in", "-s", SEED, "-o", "scan.root"], folder)
    # The default file source of uproot can stall in LCG_109 (issue #259).
    with uproot.open(folder / "scan.root", handler=uproot.source.file.MultithreadedFileSource) as f:
        a = f["Out_Tree"].arrays(["geantino_init_eta", "geantino_init_phi", "geantino_radiation_length_layers"],
                                 library="np")
        m = f["Materials"].arrays(["name", "x0_mm"], library="np")
    assert len(a["geantino_init_eta"]) == events
    x0 = np.array([layers[0] for layers in a["geantino_radiation_length_layers"]], dtype=float)
    return a["geantino_init_eta"], a["geantino_init_phi"], x0, dict(zip(m["name"], m["x0_mm"]))


def one_ray_per_bin(eta):
    """Indices of rays (the first in each gmgeantino eta bin, away from the bin edges)."""
    position = (eta - GM_ETA[0]) / (GM_ETA[1] - GM_ETA[0]) * GM_BINS
    chosen = {}
    for i, p in enumerate(position):
        if 0 < p < GM_BINS and abs(p - round(p)) > 1e-3:
            chosen.setdefault(int(p), i)
    return np.array(list(chosen.values())), np.array(list(chosen))


def run_gmgeantino(executable, folder, gdml, eta, phi):
    """One particle source per direction. Returns {profile name: (bin values, bin entries)}."""
    import uproot
    folder.mkdir()
    lines = ["/run/numberOfThreads 1", "/FSLdet/setField 0 tesla"]
    for name, (low, high) in (("r", GM_R), ("z", GM_Z)):
        lines += [f"/gmaps/{name}min {low} mm", f"/gmaps/{name}max {high} mm"]
    lines += [f"/gmaps/etamin {GM_ETA[0]}", f"/gmaps/etamax {GM_ETA[1]}", "/run/initialize", "/gps/verbose 0"]
    for i, (e, p) in enumerate(zip(eta, phi)):
        if i:
            lines.append("/gps/source/add 1")
        direction = np.array([math.cos(p), math.sin(p), math.sinh(e)]) / math.cosh(e)
        lines += ["/gps/particle geantino", "/gps/energy 10 GeV", "/gps/pos/centre 0 0 0 mm",
                  "/gps/direction " + " ".join(f"{c:.17g}" for c in direction)]
    lines.append(f"/run/beamOn {GM_EVENTS}")
    (folder / "scan.g4").write_text("\n".join(lines) + "\n")
    # -e: eta profiles per volume and material; -l: r-z maps per element
    execute([executable, "-g", gdml, "-m", "scan.g4", "-o", "maps.root", "-e", "-l"], folder)
    out = {}
    with uproot.open(folder / "maps.root", handler=uproot.source.file.MultithreadedFileSource) as f:
        for key in f.keys(cycle=False):
            name = key.split("/")[-1]
            if name == "etaRadLen" or re.match(r"(M_.*_RL|RZRadLen_E_.*)$", name):
                h = f[key]
                shape = [h.member(axis).member("fNbins") + 2 for axis in ("fXaxis", "fYaxis")[:h.values().ndim]]
                entries = np.asarray(h.member("fBinEntries")).reshape(shape[::-1]).T
                out[name] = (np.asarray(h.values()), entries[tuple(slice(1, -1) for _ in shape)])
    return out


def rz_changes(before, after):
    """Per element: number of r-z bins whose content or entries change, and their extent in r and |z|."""
    r_centre = GM_R[0] + (np.arange(1000) + 0.5) * (GM_R[1] - GM_R[0]) / 1000
    z_centre = GM_Z[0] + (np.arange(1000) + 0.5) * (GM_Z[1] - GM_Z[0]) / 1000
    out = {}
    names = sorted(n for n in set(before) | set(after) if n.startswith("RZRadLen_E_"))
    assert all(n in before and n in after for n in names), "an element is seen in one geometry only"
    for name in names:
        (v0, n0), (v1, n1) = before[name], after[name]
        # Entry-weighted sums; 1e-9 % X0 separates material from the world vacuum.
        changed = np.abs(v0 * n0 - v1 * n1) > 1e-9
        z, r = np.nonzero(changed)
        out[name.removeprefix("RZRadLen_E_")] = {
            "used": int(((n0 > 0) & (v0 > 1e-9)).sum()), "changed": int(changed.sum()),
            "r": (r_centre[r].min(), r_centre[r].max()) if len(r) else None,
            "z": np.abs(z_centre[z]).max() if len(z) else None}
    return out


def plot(path, eta, expected, scans, thickness):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ink, grid = "#52514e", "#e1e0d9"
    fig, axes = plt.subplots(2, 1, figsize=(8, 6), sharex=True, gridspec_kw={"height_ratios": [3, 1.6]})
    order = np.argsort(eta)
    axes[0].plot(eta[order], expected[order], color="0.45", lw=1.5, label="path length / X0")
    styles = {"COCOA": dict(color="#257de0", marker="o", ms=7, mfc="none"),
              "gmgeantino": dict(color="#f47230", marker="x", ms=4.5)}
    for name, delta in scans.items():
        axes[0].plot(eta, delta, ls="", label=name, **styles[name])
        axes[1].plot(eta, (delta - expected) * 1e9, ls="", label=name, **styles[name])
    axes[0].set_ylabel("change of X/X0 (after − before)")
    axes[0].set_title(f"Support tube, {thickness['before']:g} mm → {thickness['after']:g} mm thick: same rays in every scan", fontsize=11, loc="left")
    axes[0].legend(frameon=False, fontsize=9, loc="center", bbox_to_anchor=(0.5, 0.35))
    axes[1].axhline(0, color="0.45", lw=1)
    axes[1].set_ylabel("scan − expected\n[10⁻⁹ X/X0]")
    axes[1].set_xlabel("η")
    for ax in axes:
        ax.grid(color=grid, lw=0.8)
        ax.set_axisbelow(True)
        ax.tick_params(colors=ink)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=130)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--cocoa", type=Path, required=True, help="COCOA executable")
    parser.add_argument("--gmgeantino", type=Path, help="gmgeantino executable (without it: COCOA only)")
    parser.add_argument("--out", type=Path, required=True, help="output directory, must not exist")
    parser.add_argument("--before", type=Path, default=HERE / "support_before.gdml")
    parser.add_argument("--after", type=Path, default=HERE / "support_after.gdml")
    args = parser.parse_args()
    gdml = {"before": args.before.resolve(), "after": args.after.resolve()}
    geometry = dict(zip(STATES, check_fixtures(gdml.values())))
    volumes = list(geometry["before"])
    out = args.out.resolve()
    out.mkdir(parents=True)

    with ThreadPoolExecutor(4) as pool:
        jobs = {(state, kind): pool.submit(run_cocoa, args.cocoa.resolve(), out / f"cocoa_{state}_{kind}", gdml[state],
                                           volumes, eta_range, events)
                for state in STATES
                for kind, eta_range, events in (("normal", (0., 0.), 1), ("scan", (-ETA_MAX, ETA_MAX), N_RAYS))}
        runs = {key: job.result() for key, job in jobs.items()}
    # Ray 0 is at normal incidence.
    eta, phi, x0 = {}, {}, {}
    for state in STATES:
        eta[state], phi[state], x0[state] = (np.concatenate([runs[state, "normal"][i], runs[state, "scan"][i]])
                                             for i in range(3))
    assert np.array_equal(eta["before"], eta["after"]) and np.array_equal(phi["before"], phi["after"]), \
        "COCOA drew other directions for the second geometry"
    rays, bins = one_ray_per_bin(eta["before"])
    assert rays[0] == 0
    eta, phi = eta["before"][rays], phi["before"][rays]
    totals = {"COCOA": {state: x0[state][rays] for state in STATES}}

    gm = None
    if args.gmgeantino:
        with ThreadPoolExecutor(2) as pool:
            jobs = {state: pool.submit(run_gmgeantino, args.gmgeantino.resolve(), out / f"gmgeantino_{state}",
                                       gdml[state], eta, phi) for state in STATES}
            gm = {state: job.result() for state, job in jobs.items()}
        for state in STATES:
            assert np.all(gm[state]["etaRadLen"][1][bins] > 0), "a direction was never drawn by gmgeantino"
            assert gm[state]["etaRadLen"][1].sum() == GM_EVENTS, "gmgeantino lost events"
        totals["gmgeantino"] = {state: gm[state]["etaRadLen"][0][bins] / 100 for state in STATES}  # percent

    x0_mm = runs["before", "normal"][3]
    expected = {state: sum(path_length(t, eta) / x0_mm[t[3]] for t in geometry[state].values()) for state in STATES}
    expected_change = expected["after"] - expected["before"]
    change = {name: t["after"] - t["before"] for name, t in totals.items()}

    support = {state: geometry[state][SUPPORT] for state in STATES}
    thickness = {state: support[state][1] - support[state][0] for state in STATES}
    lengths = {state: path_length(support[state], eta) for state in STATES}
    crosses = (lengths["before"] > 0) | (lengths["after"] > 0)
    # Through the full thickness of both supports, not out of an end face.
    full = np.all([np.isclose(lengths[state], thickness[state] * np.cosh(eta), rtol=1e-12) for state in STATES], axis=0)
    regions = {"normal incidence (also in the next row)": np.arange(len(eta)) == 0, "through the support": full,
               "leaves through its end face": crosses & ~full, "control (misses it)": ~crosses}

    failures = []

    def check(ok, message):
        if not ok:
            failures.append(message)

    materials = sorted({t[3] for t in geometry["before"].values()})
    for material in materials:
        if material in PDG_X0:
            check(abs(x0_mm[material] / PDG_X0[material] - 1) < X0_TOLERANCE,
                  f"{material}: COCOA's X0 is {x0_mm[material]:.4f} mm, PDG {PDG_X0[material]:.4f} mm")
        else:
            print(f"NOTE: no reference X0 for {material}, not checked")
    check(full.sum() > 20 and (~crosses).sum() > 20, "too few rays in a region")
    lines = ["Change of X/X0 (after − before), mean over the rays:\n\n",
             "| Rays | Number | Expected | " + " | ".join(change) + " | Largest difference to expected |\n",
             "|---" * (4 + len(change)) + "|\n"]
    for region, sel in regions.items():
        if not sel.any():
            continue
        worst = max(np.abs(c[sel] - expected_change[sel]).max() for c in change.values())
        lines.append(f"| {region} | {sel.sum()} | {expected_change[sel].mean():.7f} | "
                     + " | ".join(f"{c[sel].mean():.7f}" for c in change.values()) + f" | {worst:.1e} |\n")
        check(worst < TOLERANCE, f"{region}: change differs from the expected one by {worst:.2e} X/X0")
    lines.append("\nTotal X/X0, largest difference of any ray to the expected value:\n\n| Program | before | after |\n|---|---|---|\n")
    for name, t in totals.items():
        worst = {state: np.abs(t[state] - expected[state]).max() for state in STATES}
        lines.append(f"| {name} | {worst['before']:.1e} | {worst['after']:.1e} |\n")
        for state in STATES:
            check(worst[state] < TOLERANCE, f"{name} {state}: total differs by {worst[state]:.2e} X/X0")

    if gm:
        lines.append("\nChange by material (gmgeantino η profiles), mean over the rays through the support and control rays:\n\n"
                     "| Material | Through the support | Control |\n|---|---|---|\n")
        for material in materials:
            c = (gm["after"][f"M_{material}_RL"][0] - gm["before"][f"M_{material}_RL"][0])[bins] / 100
            lines.append(f"| {material} | {c[full].mean():z.7f} | {c[~crosses].mean():z.7f} |\n")
            wanted = expected_change if material == support["before"][3] else 0
            check(np.abs(c - wanted).max() < TOLERANCE, f"{material}: unexpected change in its eta profile")
        lines.append("\nBins of the gmgeantino r–z maps that change:\n\n"
                     "| Element | Bins with material | Changed | r [mm] | largest \\|z\\| [mm] |\n|---|---|---|---|---|\n")
        changes = rz_changes(gm["before"], gm["after"])
        element = support["before"][3].removeprefix("G4_")
        check(element in changes and changes[element]["changed"] > 0, f"no change in the r-z map of {element}")
        for name, c in changes.items():
            r = f"{c['r'][0]:.1f}–{c['r'][1]:.1f}" if c["r"] else "–"
            z = f"{c['z']:.0f}" if c["z"] is not None else "–"
            lines.append(f"| {name} | {c['used']} | {c['changed']} | {r} | {z} |\n")
            if name != element:
                check(c["changed"] == 0, f"the r-z map of {name} changes")
            elif c["changed"]:
                rmin, _, half, _ = support["after"]
                rmax = max(support[state][1] for state in STATES)
                check(rmin - 0.5 <= c["r"][0] and c["r"][1] <= rmax + 0.5 and c["z"] <= half + 2,
                      f"the r-z map of {name} changes outside the support")

    with open(out / "comparison.csv", "w", newline="") as f:
        writer = csv.writer(f)
        columns = {"eta": eta, "phi": phi, "expected_before": expected["before"], "expected_after": expected["after"]}
        for name, t in totals.items():
            columns.update({f"{name.lower()}_{state}": t[state] for state in STATES})
        writer.writerow(columns)
        writer.writerows([f"{v:.10g}" for v in row] for row in zip(*columns.values()))
    text = "".join(lines)
    (out / "comparison.md").write_text(text)
    plot(out / "comparison.png", eta, expected_change, change, thickness)
    print(text)
    print("X0 used [mm]: " + ", ".join(f"{m} {x0_mm[m]:.4f}" for m in materials))
    if failures:
        sys.exit("FAIL: " + "\nFAIL: ".join(failures))
    print(f"PASS: all changes and totals within {TOLERANCE:g} X/X0 per ray; output in {out}")


if __name__ == "__main__":
    main()

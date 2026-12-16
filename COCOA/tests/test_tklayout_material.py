"""Regressions for the tkLayout material comparison tools (issue #140).

Run in the COCOA runtime (PyROOT): python COCOA/tests/test_tklayout_material.py
Retains artifacts in a temporary directory.

util/tklayout/trace_regions.py, on a synthetic tracker GDML written by the
test that follows the naming of tkLayout geometries exported from CMSSW
(Tracker > Phase2PixelBarrel / Phase2OTBarrel > ...Module with tkLayout_SenSi,
service and support volumes, BeamTube1), traced in the transverse plane where
every expected x/X0 is a thickness divided by a radiation length:
- groups and kinds: beam pipe, inner and outer modules and services, the
  support placed directly in Tracker, air; volumes outside Tracker and the
  beam pipe are not counted;
- tkLayout's tracking-volume locations: from the first to the last module
  whose silicon is crossed. An outer module whose sensor covers only half of
  phi: a ray through its sensor starts the outer tracking volume there, a ray
  through the other half starts it at the next module (its hybrid and the
  service before that module fall in "between"); with --hit module every
  module crossing counts;
- radiation and interaction lengths come from the Materials tree by name
  (also with an import prefix), not from TGeo;
- the command line writes the documented columns.
util/tklayout/compare_material.py: the matched quantities (totals without
air, inner, outer with the tracker-level support, beam pipe, beyond); bins are
compared by both edges (issue #158): equal lower but different last upper
edges, a gap and a non-positive width are rejected, a valid control passes.
util/tklayout/tklayout_material.py on a synthetic tkLayout report (canvases
named as tkLayout writes them): profiles and location stack are found by
name; a profile with other bins than the reference stops the CSV export.
"""

import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

COCOA = Path(__file__).resolve().parents[1]
TOOLS = COCOA / "util/tklayout"
sys.path.insert(0, str(TOOLS))

import numpy as np  # noqa: E402
import ROOT  # noqa: E402

ROOT.gROOT.SetBatch(True)
ROOT.gErrorIgnoreLevel = ROOT.kError

import compare_material  # noqa: E402
import trace_regions  # noqa: E402

# Radiation lengths (mm) given to COCOA's Materials tree; interaction lengths
# are twice as long. The GDML densities differ, so that a TGeo X0 would differ.
X0 = {"Vacuum": 1e12, "Air": 1e5, "tkLayout_SenSi": 93.7, "Service": 50.0, "Hybrid": 25.0, "Pipe": 100.0}

# (name, mother, rmin, rmax, material, deltaphi in deg)
TUBES = [
    ("BeamTube1", "World", 10, 11, "Pipe", 360),
    ("Tracker", "World", 15, 1000, "Air", 360),
    ("Phase2PixelBarrel", "Tracker", 20, 200, "Air", 360),
    ("ITLayer1R1BModule", "Phase2PixelBarrel", 50, 52, "Air", 360),
    ("ITLayer1R1BModuleActive", "ITLayer1R1BModule", 50.5, 50.8, "tkLayout_SenSi", 360),
    ("ITLayer1R1BModuleHybrid", "ITLayer1R1BModule", 51, 52, "Hybrid", 360),
    ("serviceR100Z1", "Phase2PixelBarrel", 100, 102, "Service", 360),
    ("Phase2OTBarrel", "Tracker", 300, 900, "Air", 360),
    ("OTLayer1R1BModule", "Phase2OTBarrel", 400, 404, "Air", 360),
    ("OTLayer1R1BModuleActive", "OTLayer1R1BModule", 401, 401.3, "tkLayout_SenSi", 180),
    ("OTLayer1R1BModuleHybrid", "OTLayer1R1BModule", 402, 404, "Hybrid", 360),
    ("serviceR600Z1", "Phase2OTBarrel", 600, 602, "Service", 360),
    ("OTLayer2R1BModule", "Phase2OTBarrel", 800, 804, "Air", 360),
    ("OTLayer2R1BModuleActive", "OTLayer2R1BModule", 801, 801.3, "tkLayout_SenSi", 360),
    ("OTLayer2R1BModuleHybrid", "OTLayer2R1BModule", 802, 804, "Hybrid", 360),
    ("serviceR850Z1", "Phase2OTBarrel", 850, 852, "Service", 360),
    ("supportR950Z1", "Tracker", 950, 952, "Service", 360),
    ("Outside", "World", 1100, 1110, "Service", 360),  # outside Tracker: not counted
]


def write_gdml(path):
    materials = "".join(
        f'<material name="{m}0x1234abcd" Z="{z}"><D value="{d}"/><atom value="{a}"/></material>\n'
        for m, z, d, a in (("Vacuum", 1, 1e-25, 1.008), ("Air", 7, 0.0012, 14.01), ("tkLayout_SenSi", 14, 2.33, 28.09),
                           ("Service", 6, 1.7, 12.01), ("Hybrid", 29, 3.0, 63.55), ("Pipe", 4, 1.85, 9.01)))
    solids = '<box name="WorldBox" x="6000" y="6000" z="6000" lunit="mm"/>\n' + "".join(
        f'<tube name="{n}_shape0x55aa" rmin="{r1}" rmax="{r2}" z="1000" startphi="0" deltaphi="{dphi}" '
        f'aunit="deg" lunit="mm"/>\n' for n, _, r1, r2, _, dphi in TUBES)
    volumes = []

    def volume(name, solid, material):
        daughters = "".join(f'<physvol><volumeref ref="{n}0x99"/></physvol>' for n, mother, *_ in TUBES if mother == name)
        volumes.append(f'<volume name="{name}0x99"><materialref ref="{material}0x1234abcd"/>'
                       f'<solidref ref="{solid}"/>{daughters}</volume>\n')

    # GDML needs daughters defined before their mothers.
    for n, _, _, _, m, _ in reversed(TUBES):
        volume(n, f"{n}_shape0x55aa", m)
    volume("World", "WorldBox", "Vacuum")
    path.write_text(f'<?xml version="1.0"?>\n<gdml><define/><materials>{materials}</materials>'
                    f'<solids>{solids}</solids><structure>{"".join(volumes)}</structure>'
                    f'<setup name="Default" version="1.0"><world ref="World0x99"/></setup></gdml>\n')


def write_materials(path):
    f = ROOT.TFile(str(path), "RECREATE")
    tree = ROOT.TTree("Materials", "")
    name = ROOT.std.string()
    x0 = np.zeros(1, dtype=np.float32)
    lam = np.zeros(1, dtype=np.float32)
    tree.Branch("name", name)
    tree.Branch("x0_mm", x0, "x0_mm/F")
    tree.Branch("lambda_mm", lam, "lambda_mm/F")
    for material, value in X0.items():
        # COCOA prefixes imported materials (name_prefix).
        name.replace(0, name.size(), ("CMS_" if material != "Vacuum" else "") + material)
        x0[0], lam[0] = value, 2 * value
        tree.Fill()
    tree.Write()
    f.Close()


def t(material, thickness):
    return thickness / X0[material]


def check(result, expected, label):
    names = [f"{g}_{k}" for g in trace_regions.GROUPS for k in trace_regions.KINDS] + \
            [f"loc_{l}" for l in trace_regions.LOCATIONS]
    got = dict(zip(names, result[:18]))
    for key, value in expected.items():
        assert math.isclose(got[key], value, rel_tol=2e-4, abs_tol=1e-7), (label, key, got[key], value)
    unexpected = {k: v for k, v in got.items() if k not in expected and abs(v) > 1e-7 and not k.endswith("_air")}
    assert not unexpected, (label, unexpected)
    # interaction lengths are twice the radiation lengths for every material
    for a, b in zip(result[:18], result[18:]):
        assert math.isclose(b, a / 2, rel_tol=1e-6, abs_tol=1e-12), (label, a, b)


def write_report(folder, bins=8, odd_bins=None):
    """A minimal tkLayout report: the five profiles and the location stack (x/X0 = 0.1 * k, lambda = x/X0 / 3)."""
    folder.mkdir(parents=True, exist_ok=True)
    keep = []

    def profile(name, title_y, value, n):
        h = ROOT.TH1D(name, "", n, 0.0, 4.0)
        h.GetYaxis().SetTitle(title_y)
        for i in range(1, n + 1):
            h.SetBinContent(i, value)
        keep.append(h)
        return h

    def canvas(file_stem, pads):
        f = ROOT.TFile(str(folder / f"{file_stem}.root"), "RECREATE")
        c = ROOT.TCanvas(file_stem, "", 400, 300)
        c.Divide(len(pads), 1)
        for i, objects in enumerate(pads, start=1):
            c.cd(i)
            for obj in objects:
                obj.Draw("same")
        c.Write()
        f.Close()

    def pair(prefix, value, n):
        return [[profile(prefix + "_profile_px", "x/X_{0}", value, n)],
                [profile(prefix + "_profile_px", "#lambda/#lambda_{0}", value / 3, n)]]

    canvas("fullLayoutMatOverviewTrackingVolume000", pair("Material_total_fullLayoutMatOverviewTrackingVolume", 0.5, bins))
    for file_stem, part, kind, value in (("Total MB (Tracking volume)000", "outer", "Tracking", 0.3),
                                         ("Total MB (Tracking volume)001", "pixel", "Tracking", 0.1),
                                         ("Total MB (Full volume)000", "outer", "Full", 0.35),
                                         ("Total MB (Full volume)001", "pixel", "Full", 0.15)):
        n = odd_bins if (odd_bins and part == "pixel" and kind == "Full") else bins
        canvas(file_stem, pair(f"Material_{part}_Total_MB_{kind}_volume", value, n))
    stacks = []
    for kind, scale in (("rcomplocation", 1.0), ("icomplocation", 1 / 3)):
        stack = ROOT.THStack(f"Material_total_fullLayoutMatCategoriesTrackingVolume_{kind}trackingvolumestack", "")
        for title, value in (("Beam pipe", 0.01), ("Services and Supports under Pixel Tracking Volume", 0.0),
                             ("Pixel Tracking Volume", 0.1), ("Services and Supports between Pixel and Outer Tracking Volumes", 0.09),
                             ("Outer Tracking Volume", 0.3)):
            h = profile(f"{kind}_{len(keep)}", "", value * scale, bins)
            h.SetTitle(title)
            stack.Add(h)
        keep.append(stack)
        stacks.append([stack])
    canvas("fullLayoutMatCategoriesTrackingVolume000", stacks)


def main():
    folder = Path(tempfile.mkdtemp(prefix="cocoa-tklayout-material-"))
    print(f"Artifacts: {folder}", flush=True)
    gdml, materials = folder / "tracker.gdml", folder / "materials.root"
    write_gdml(gdml)
    write_materials(materials)
    tracer = trace_regions.Tracer(gdml, materials)
    assert all(math.isfinite(v) and v > 0 for v in tracer.x0), "every material found in the Materials tree"

    modules_it = t("tkLayout_SenSi", 0.3) + t("Hybrid", 1)
    sensor_ot, hybrid_ot = t("tkLayout_SenSi", 0.3), t("Hybrid", 2)
    common = {
        "beam_pipe_service": t("Pipe", 1), "it_module": modules_it, "it_service": t("Service", 2),
        "ot_service": 2 * t("Service", 2), "tracker_service": t("Service", 2),
        "loc_beam_pipe": t("Pipe", 1), "loc_inner": modules_it,
        "loc_beyond": 2 * t("Service", 2),  # service at r = 850 and the support at r = 950
    }

    # phi = 90 deg: through the sensor of the first outer module.
    through = dict(common, ot_module=2 * (sensor_ot + hybrid_ot),
                   loc_between=t("Service", 2), loc_outer=2 * (sensor_ot + hybrid_ot) + t("Service", 2))
    check(tracer.ray(0.0, math.pi / 2, 1500, 3194), through, "sensor hit")
    print("PASS sensor hit: groups, kinds and locations; lambda from the Materials tree", flush=True)

    # phi = 270 deg: misses that sensor; the outer tracking volume starts at r = 800.
    missed = dict(common, ot_module=hybrid_ot + sensor_ot + hybrid_ot,
                  loc_between=t("Service", 2) + hybrid_ot + t("Service", 2), loc_outer=sensor_ot + hybrid_ot)
    check(tracer.ray(0.0, 3 * math.pi / 2, 1500, 3194), missed, "sensor missed")
    print("PASS sensor missed: the module's hybrid and the service before the next module are 'between'", flush=True)

    check(tracer.ray(0.0, 3 * math.pi / 2, 1500, 3194, hit="module"),
          dict(missed, loc_between=t("Service", 2), loc_outer=hybrid_ot + t("Service", 2) + sensor_ot + hybrid_ot),
          "--hit module")
    print("PASS --hit module: any module crossing bounds the tracking volume", flush=True)

    # Command line: one bin at |eta| < 0.001, rays at random phi.
    out = folder / "trace.csv"
    result = subprocess.run([sys.executable, str(TOOLS / "trace_regions.py"), str(gdml), str(materials), str(out),
                             "--bins", "1", "--eta-max", "0.001", "--rays", "200"], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    row = next(csv.DictReader(open(out)))
    expected_columns = {"eta_low", "eta_high", "n_rays"} | {
        f"{q}_{c}" for q in ("x0", "lambda") for c in
        [f"{g}_{k}" for g in trace_regions.GROUPS for k in trace_regions.KINDS] +
        [f"loc_{l}" for l in trace_regions.LOCATIONS] + ["total"]}
    assert set(row) == expected_columns, set(row) ^ expected_columns
    # The half-phi sensor: ot_module is the same either way, 'between' is the mean of both cases within statistics.
    assert math.isclose(float(row["x0_ot_module"]), through["ot_module"] - 0.5 * sensor_ot, rel_tol=0.1)
    between = float(row["x0_loc_between"])
    assert through["loc_between"] < between < missed["loc_between"], between
    total = sum(float(row[f"x0_{g}_{k}"]) for g in trace_regions.GROUPS for k in trace_regions.KINDS)
    assert math.isclose(float(row["x0_total"]), total, rel_tol=1e-9)
    print("PASS command line: columns, total, phi average", flush=True)

    # compare_material: matched quantities.
    n = 2
    tr = {k: np.full(n, float(v)) for k, v in row.items()}
    tq = {}
    for part, value in (("inner_full", 0.1), ("outer_full", 0.2)):
        tq[f"{part}_x_X0"], tq[f"{part}_lambda_I"] = np.full(n, value), np.full(n, 2 * value)
    for loc, value in (("beam_pipe", 0.01), ("under_inner", 0.0), ("inner", 0.05), ("between", 0.02), ("outer", 0.15)):
        tq[f"loc_{loc}_x_X0"], tq[f"loc_{loc}_lambda_I"] = np.full(n, value), np.full(n, 2 * value)
    c = compare_material.combine(tq, tr, {})
    air = sum(float(row[f"x0_{g}_air"]) for g in trace_regions.GROUPS)
    assert math.isclose(c["x0_cmssw_total"][0], float(row["x0_total"]) - air, rel_tol=1e-9)
    assert math.isclose(c["x0_tklayout_total"][0], 0.31)
    assert math.isclose(c["x0_cmssw_outer"][0],
                        float(row["x0_ot_module"]) + float(row["x0_ot_service"]) + float(row["x0_tracker_service"]))
    assert math.isclose(c["x0_tklayout_loc_beyond"][0], 0.31 - 0.23)
    print("PASS compare_material: matched quantities", flush=True)

    # compare_material: bins are compared by both edges (issue #158).
    def table(low, high):
        return {"eta_low": np.array(low, dtype=float), "eta_high": np.array(high, dtype=float)}

    assert compare_material.check_bins(table([0, 1], [1, 2]), table([0, 1], [1, 2])) is None, "valid control rejected"
    cases = {
        "upper edge": (table([0], [4]), table([0], [1])),
        "last upper edge": (table([0, 1], [1, 4]), table([0, 1], [1, 2])),
        "gap": (table([0, 1.5], [1, 2]), table([0, 1.5], [1, 2])),
        "width": (table([0, 1], [1, 1]), table([0, 1], [1, 1])),
        "count": (table([0, 1], [1, 2]), table([0], [1])),
    }
    for name, (tk, tr) in cases.items():
        assert compare_material.check_bins(tk, tr), f"{name}: accepted"
    print("PASS compare_material: bins with other upper edges, gaps or empty widths are rejected", flush=True)

    # tklayout_material: profiles found by name; mismatched binning stops the export.
    report = folder / "report"
    write_report(report)
    out = folder / "report.csv"
    result = subprocess.run([sys.executable, str(TOOLS / "tklayout_material.py"), str(report), "--csv", str(out)],
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    rows = list(csv.DictReader(open(out)))
    assert len(rows) == 8 and math.isclose(float(rows[3]["outer_full_x_X0"]), 0.35) and \
        math.isclose(float(rows[3]["loc_between_lambda_I"]), 0.03) and math.isclose(float(rows[-1]["eta_high"]), 4.0), rows[3]
    odd = folder / "report_odd"
    write_report(odd, odd_bins=16)
    result = subprocess.run([sys.executable, str(TOOLS / "tklayout_material.py"), str(odd), "--csv", str(folder / "odd.csv")],
                            capture_output=True, text=True)
    assert result.returncode != 0 and "other bins than total_tracking" in result.stderr + result.stdout, \
        (result.returncode, result.stderr[-300:])
    print("PASS tklayout_material: profiles by name; a profile with other bins stops the CSV export", flush=True)
    print("PASS: tklayout material tools", flush=True)


if __name__ == "__main__":
    main()

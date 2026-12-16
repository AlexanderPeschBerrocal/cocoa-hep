#!/usr/bin/env python3
"""Material budget versus eta from a tkLayout report (issue #138, docs/tklayout.md).

    tklayout_material.py REPORT_DIR [--eta 0.1 0.5 ...] [--window 0.05] [--csv OUT.csv]

REPORT_DIR is a tkLayout report directory (www/layouts/<name>) made with the
material option (-m). Prints x/X0 and lambda/lambda_I, averaged over
|eta| +- window, for:

  total_tracking   whole tracker (inner + outer, beam pipe, services and
                   supports) inside the tracking volume
  outer_tracking   outer tracker inside the tracking volume
  outer_full       outer tracker including its services outside the tracking volume
  inner_tracking   inner (pixel) tracker inside the tracking volume
  inner_full       inner tracker including its services outside the tracking volume

and the whole tracker inside the tracking volume split by location (tkLayout's
"Total per location" plot; the tracking volumes run, per track, from the
first to the last module with a hit, for the inner and the outer tracker):

  loc_beam_pipe    beam pipe (a constant thickness in tkLayout)
  loc_under_inner  services and supports under the inner tracking volume
  loc_inner        inner tracking volume
  loc_between      services and supports between the inner and outer tracking volumes
  loc_outer        outer tracking volume

With --csv, writes every bin (0 < eta < 4; the number of bins grows with
tkLayout's -N) of these profiles.
tkLayout writes each plot as a canvas; the histograms are found by name, not by
file number. Needs PyROOT (e.g. after `source ~/tkLayout/setup_el9.sh`).
"""

import argparse
import csv
from pathlib import Path
import sys

import ROOT

ROOT.gROOT.SetBatch(True)

# (label, canvas file, histogram name prefix)
PROFILES = [
    ("total_tracking", "fullLayoutMatOverviewTrackingVolume", "Material_total_fullLayoutMatOverviewTrackingVolume"),
    ("outer_tracking", "Total MB (Tracking volume)", "Material_outer_Total_MB_Tracking_volume"),
    ("outer_full", "Total MB (Full volume)", "Material_outer_Total_MB_Full_volume"),
    ("inner_tracking", "Total MB (Tracking volume)", "Material_pixel_Total_MB_Tracking_volume"),
    ("inner_full", "Total MB (Full volume)", "Material_pixel_Total_MB_Full_volume"),
]

# (label, title of the histogram in the location stack)
LOCATIONS = [
    ("loc_beam_pipe", "Beam pipe"),
    ("loc_under_inner", "Services and Supports under Pixel Tracking Volume"),
    ("loc_inner", "Pixel Tracking Volume"),
    ("loc_between", "Services and Supports between Pixel and Outer Tracking Volumes"),
    ("loc_outer", "Outer Tracking Volume"),
]
LOCATION_CANVAS = "fullLayoutMatCategoriesTrackingVolume000"


def histograms(pad):
    for obj in pad.GetListOfPrimitives():
        if obj.InheritsFrom("TPad"):
            yield from histograms(obj)
        elif obj.InheritsFrom("TH1"):
            yield obj


def find_profiles(report, stem, prefix):
    """(x/X0, lambda/lambda_I) histograms named prefix* in the canvases report/stem<NNN>.root."""
    found = []
    for path in sorted(report.glob(f"{stem}[0-9][0-9][0-9].root")):
        if path.name[len(stem):-len(".root")].isdigit():
            f = ROOT.TFile.Open(str(path))
            for key in f.GetListOfKeys():
                canvas = key.ReadObj()
                if canvas.InheritsFrom("TPad"):
                    for h in histograms(canvas):
                        if h.GetName().startswith(prefix):
                            clone = h.Clone(f"{prefix}_{len(found)}")
                            clone.SetDirectory(0)
                            found.append(clone)
            f.Close()
    if len(found) != 2:
        sys.exit(f"{report}: expected x/X0 and lambda histograms named {prefix}* in {stem}NNN.root, found {len(found)}"
                 " (was tkLayout run with -m?)")
    radiation = [h for h in found if "X_{0}" in h.GetYaxis().GetTitle()]
    interaction = [h for h in found if "lambda" in h.GetYaxis().GetTitle()]
    if len(radiation) != 1 or len(interaction) != 1:
        sys.exit(f"{report}: cannot tell x/X0 from lambda in {prefix}*")
    return radiation[0], interaction[0]


def find_locations(report):
    """{label: (x/X0, lambda/lambda_I)} from the location stacks of the tracking-volume plot."""
    path = report / f"{LOCATION_CANVAS}.root"
    if not path.exists():
        sys.exit(f"{path} missing (was tkLayout run with -m?)")
    f = ROOT.TFile.Open(str(path))
    canvas = f.Get(LOCATION_CANVAS)
    stacks = {}
    for pad in canvas.GetListOfPrimitives():
        if pad.InheritsFrom("TPad"):
            for obj in pad.GetListOfPrimitives():
                if obj.InheritsFrom("THStack"):
                    kind = "x0" if "rcomplocation" in obj.GetName() else "lambda" if "icomplocation" in obj.GetName() else None
                    if kind:
                        stacks[kind] = {h.GetTitle(): h for h in obj.GetHists()}
    result = {}
    for label, title in LOCATIONS:
        pair = []
        for kind in ("x0", "lambda"):
            h = stacks.get(kind, {}).get(title)
            if h is None:
                sys.exit(f"{path}: no '{title}' in the {kind} location stack")
            clone = h.Clone(f"{label}_{kind}")
            clone.SetDirectory(0)
            pair.append(clone)
        result[label] = tuple(pair)
    f.Close()
    return result


def window_mean(h, eta, window):
    first = h.GetXaxis().FindBin(eta - window + 1e-9)
    last = h.GetXaxis().FindBin(eta + window - 1e-9)
    return sum(h.GetBinContent(i) for i in range(first, last + 1)) / (last - first + 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("report", type=Path)
    parser.add_argument("--eta", type=float, nargs="+", default=[0.1, 0.5, 1.0, 1.3, 1.6, 2.0, 2.4, 2.8])
    parser.add_argument("--window", type=float, default=0.05)
    parser.add_argument("--csv", type=Path)
    args = parser.parse_args()

    profiles = {label: find_profiles(args.report, stem, prefix) for label, stem, prefix in PROFILES}
    profiles.update(find_locations(args.report))

    for quantity, index in (("x/X0", 0), ("lambda/lambda_I", 1)):
        print(f"{quantity:16s}" + "".join(f"{e:7.2f}" for e in args.eta) + "   (|eta|, mean over +-%g)" % args.window)
        for label, hists in profiles.items():
            print(f"{label:16s}" + "".join(f"{window_mean(hists[index], e, args.window):7.3f}" for e in args.eta))
        print()

    if args.csv:
        reference = profiles["total_tracking"][0]
        # Rows are written by bin index: every profile must have the reference binning.
        ref_edges = [reference.GetXaxis().GetBinLowEdge(i) for i in range(1, reference.GetNbinsX() + 2)]
        for label, hists in profiles.items():
            for h in hists:
                edges = [h.GetXaxis().GetBinLowEdge(i) for i in range(1, h.GetNbinsX() + 2)]
                if len(edges) != len(ref_edges) or any(abs(a - b) > 1e-9 for a, b in zip(edges, ref_edges)):
                    sys.exit(f"{args.report}: {label} ({h.GetName()}) has other bins than total_tracking; "
                             "cannot write one CSV row per bin")
        with open(args.csv, "w", newline="") as out:
            writer = csv.writer(out)
            writer.writerow(["eta_low", "eta_high"] + [f"{label}_{q}" for label in profiles for q in ("x_X0", "lambda_I")])
            for i in range(1, reference.GetNbinsX() + 1):
                row = [reference.GetXaxis().GetBinLowEdge(i), reference.GetXaxis().GetBinUpEdge(i)]
                for hists in profiles.values():
                    row += [hists[0].GetBinContent(i), hists[1].GetBinContent(i)]
                writer.writerow(row)
        print(f"wrote {args.csv}")


if __name__ == "__main__":
    main()

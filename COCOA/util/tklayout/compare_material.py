#!/usr/bin/env python3
"""Compare tkLayout's material budget with the same tracker in COCOA (issue #140).

    compare_material.py TKLAYOUT.csv TRACE.csv SCAN.root [SCAN.root ...] --out PREFIX
                        [--eta 0.1 0.5 ...] [--window 0.05] [--label NAME]

TKLAYOUT.csv   tklayout_material.py --csv of the tkLayout report (-m, large -N)
TRACE.csv      trace_regions.py of the tracker GDML exported from CMSSW
SCAN.root      COCOA geantino scans (Detector_Geantino) with that GDML as
               Tracker_gdml; |eta| should cover the range of the comparison

Writes PREFIX.csv (every eta bin), PREFIX.md (tables at the --eta values,
mean over +- window) and PREFIX.png (x/X0 versus |eta|), and prints the tables.

Matching quantities:
  total     tkLayout inner_full + outer_full + beam pipe   vs  trace without air
  inner     inner_full                                     vs  it_module + it_service
  outer     outer_full                                     vs  ot_module + ot_service + tracker_service
  beam pipe loc_beam_pipe                                  vs  beam_pipe_service
  loc_*     tkLayout tracking-volume locations             vs  the same rule in the trace
The trace total (air included) is checked against the geantino scans (closure).
"""

import argparse
import csv
import math
from pathlib import Path
import sys

import numpy as np

QUANTITIES = ("x0", "lambda")


def read_csv(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    if not rows:
        sys.exit(f"{path}: empty")
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}


def scan_profile(paths, edges):
    """Mean x/X0 and lambda/lambda_I of the non-calorimeter layer per |eta| bin, with its error."""
    import ROOT
    ROOT.gROOT.SetBatch(True)
    eta, x0, lam = [], [], []
    for path in paths:
        f = ROOT.TFile.Open(str(path))
        tree = None
        for key in f.GetListOfKeys():
            obj = key.ReadObj()
            if obj.InheritsFrom("TTree") and obj.GetBranch("geantino_init_eta"):
                tree = obj
                break
        if tree is None:
            sys.exit(f"{path}: no tree with geantino_init_eta (not a Detector_Geantino output?)")
        for entry in tree:
            eta.append(abs(float(entry.geantino_init_eta)))
            x0.append(float(entry.geantino_radiation_length_layers[0]))
            lam.append(float(entry.geantino_interaction_length_layers[0]))
        f.Close()
    eta, x0, lam = map(np.array, (eta, x0, lam))
    index = np.digitize(eta, edges) - 1
    n = len(edges) - 1
    out = {"scan_n": np.bincount(index[(index >= 0) & (index < n)], minlength=n).astype(float)}
    for name, values in (("x0", x0), ("lambda", lam)):
        mean = np.full(n, np.nan)
        error = np.full(n, np.nan)
        for b in range(n):
            v = values[index == b]
            if len(v):
                mean[b] = v.mean()
                error[b] = v.std(ddof=1) / math.sqrt(len(v)) if len(v) > 1 else np.nan
        out[f"scan_{name}"] = mean
        out[f"scan_{name}_err"] = error
    return out


def combine(tk, tr, scan):
    """Matched columns per bin."""
    out = {"eta_low": tr["eta_low"], "eta_high": tr["eta_high"]}
    out.update(scan)
    for q in QUANTITIES:
        tq = "x_X0" if q == "x0" else "lambda_I"
        air = tr[f"{q}_it_air"] + tr[f"{q}_ot_air"] + tr[f"{q}_tracker_air"] + tr[f"{q}_beam_pipe_air"]
        out[f"{q}_cmssw_total_with_air"] = tr[f"{q}_total"]
        out[f"{q}_cmssw_air"] = air
        out[f"{q}_cmssw_total"] = tr[f"{q}_total"] - air
        out[f"{q}_tklayout_total"] = tk[f"inner_full_{tq}"] + tk[f"outer_full_{tq}"] + tk[f"loc_beam_pipe_{tq}"]
        out[f"{q}_cmssw_inner"] = tr[f"{q}_it_module"] + tr[f"{q}_it_service"]
        out[f"{q}_tklayout_inner"] = tk[f"inner_full_{tq}"]
        out[f"{q}_cmssw_outer"] = tr[f"{q}_ot_module"] + tr[f"{q}_ot_service"] + tr[f"{q}_tracker_service"]
        out[f"{q}_tklayout_outer"] = tk[f"outer_full_{tq}"]
        out[f"{q}_cmssw_beam_pipe"] = tr[f"{q}_beam_pipe_service"]
        out[f"{q}_tklayout_beam_pipe"] = tk[f"loc_beam_pipe_{tq}"]
        for part in ("module", "service"):
            out[f"{q}_cmssw_inner_{part}"] = tr[f"{q}_it_{part}"]
            out[f"{q}_cmssw_outer_{part}"] = tr[f"{q}_ot_{part}"] + (tr[f"{q}_tracker_service"] if part == "service" else 0)
        for loc in ("beam_pipe", "under_inner", "inner", "between", "outer"):
            out[f"{q}_cmssw_loc_{loc}"] = tr[f"{q}_loc_{loc}"]
            out[f"{q}_tklayout_loc_{loc}"] = tk[f"loc_{loc}_{tq}"]
        out[f"{q}_cmssw_loc_beyond"] = tr[f"{q}_loc_beyond"]
        out[f"{q}_tklayout_loc_beyond"] = out[f"{q}_tklayout_total"] - sum(
            tk[f"loc_{loc}_{tq}"] for loc in ("beam_pipe", "under_inner", "inner", "between", "outer"))
    return out


def window(values, low, high, eta, width):
    centre = 0.5 * (low + high)
    sel = np.abs(centre - eta) < width
    return float(np.nanmean(values[sel])) if sel.any() else float("nan")


def tables(c, etas, width, label):
    header = "| |η| | " + " | ".join(f"{e:g}" for e in etas) + " |\n|---|" + "---|" * len(etas) + "\n"
    lines = []

    def row(name, values, fmt="{:.3f}"):
        lines.append(f"| {name} | " + " | ".join(fmt.format(window(values, c['eta_low'], c['eta_high'], e, width))
                                                 for e in etas) + " |\n")

    lines.append(f"### x/X0, {label}: totals\n\n" + header)
    row("COCOA geantino scan (Geant4)", c["scan_x0"])
    row("trace of the same GDML, air included", c["x0_cmssw_total_with_air"])
    row("trace without air", c["x0_cmssw_total"])
    row("tkLayout (inner + outer full volume + beam pipe)", c["x0_tklayout_total"])
    row("tkLayout / trace without air", c["x0_tklayout_total"] / c["x0_cmssw_total"])
    lines.append("\n### x/X0 by part (CMSSW from the trace)\n\n" + header)
    for part, name in (("inner", "inner tracker"), ("outer", "outer tracker incl. support tube"), ("beam_pipe", "beam pipe")):
        row(f"{name}: tkLayout", c[f"x0_tklayout_{part}"])
        row(f"{name}: CMSSW", c[f"x0_cmssw_{part}"])
    row("CMSSW inner: modules", c["x0_cmssw_inner_module"])
    row("CMSSW inner: services and supports", c["x0_cmssw_inner_service"])
    row("CMSSW outer: modules", c["x0_cmssw_outer_module"])
    row("CMSSW outer: services and supports", c["x0_cmssw_outer_service"])
    row("CMSSW: air", c["x0_cmssw_air"])
    lines.append("\n### x/X0 by tkLayout tracking-volume location\n\n" + header)
    for loc, name in (("beam_pipe", "beam pipe"), ("under_inner", "under the inner tracking volume"),
                      ("inner", "inner tracking volume"), ("between", "between inner and outer"),
                      ("outer", "outer tracking volume"), ("beyond", "beyond the tracking volumes")):
        row(f"{name}: tkLayout", c[f"x0_tklayout_loc_{loc}"])
        row(f"{name}: CMSSW", c[f"x0_cmssw_loc_{loc}"])
    lines.append("\n### λ/λ_I totals\n\n" + header)
    row("COCOA geantino scan (Geant4)", c["scan_lambda"])
    row("trace without air", c["lambda_cmssw_total"])
    row("tkLayout", c["lambda_tklayout_total"])
    row("tkLayout / trace without air", c["lambda_tklayout_total"] / c["lambda_cmssw_total"])
    return "".join(lines)


def smooth(values, low, high, width):
    """Mean over the bins whose centres lie within +- width."""
    centre = 0.5 * (low + high)
    return np.array([np.nanmean(values[np.abs(centre - e) < width + 1e-9]) for e in centre])


def plot(c, path, label, width):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    eta = 0.5 * (c["eta_low"] + c["eta_high"])
    fig, axes = plt.subplots(3, 1, figsize=(8, 10), sharex=True, gridspec_kw={"height_ratios": [3, 3, 1.4]})
    ax = axes[0]
    ax.plot(eta, c["scan_x0"], color="0.6", lw=2.5, label="COCOA geantino scan (Geant4)")
    ax.plot(eta, c["x0_cmssw_total"], color="C0", lw=1, label="CMSSW GDML, trace without air")
    ax.plot(eta, c["x0_tklayout_total"], color="C3", lw=1, label="tkLayout")
    ax.set_ylabel("x/X0")
    ax.set_title(f"{label}\nmaterial in COCOA's tracker region", fontsize=10)
    ax.legend(frameon=False, fontsize=9)
    ax = axes[1]
    for i, (part, name) in enumerate((("inner", "inner tracker"), ("outer", "outer tracker + support tube"),
                                      ("beam_pipe", "beam pipe"))):
        ax.plot(eta, c[f"x0_cmssw_{part}"], color=f"C{i}", lw=1, label=f"{name}: CMSSW")
        ax.plot(eta, c[f"x0_tklayout_{part}"], color=f"C{i}", lw=1, ls="--", label=f"{name}: tkLayout")
    ax.plot(eta, c["x0_cmssw_air"], color="0.5", lw=1, ls=":", label="air (CMSSW only)")
    ax.set_ylabel("x/X0")
    ax.legend(frameon=False, fontsize=8, ncol=2)
    ax = axes[2]
    ax.axhline(1, color="0.5", lw=0.8)
    low, high = c["eta_low"], c["eta_high"]
    ratio = c["x0_tklayout_total"] / c["x0_cmssw_total"]
    ax.plot(eta, ratio, color="C3", lw=0.6, alpha=0.3)
    ax.plot(eta, smooth(c["x0_tklayout_total"], low, high, width) / smooth(c["x0_cmssw_total"], low, high, width),
            color="C3", lw=1.2, label=f"tkLayout / CMSSW without air (mean over ±{width:g}; faint: per bin)")
    ax.plot(eta, smooth(c["x0_cmssw_total_with_air"], low, high, width) / smooth(c["scan_x0"], low, high, width),
            color="C0", lw=1.2, label="trace / geantino scan")
    ax.set_ylim(0.8, 1.2)
    ax.set_ylabel("ratio")
    ax.set_xlabel("|η|")
    ax.legend(frameon=False, fontsize=8, loc="lower left")
    for a in axes:
        a.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=120)


EDGE_TOLERANCE = 1e-6


def check_bins(tk, tr, tolerance=EDGE_TOLERANCE):
    """None if both tables have the same contiguous binning (lower and upper edges), else the problem."""
    for name, table in (("tkLayout", tk), ("trace", tr)):
        low, high = table["eta_low"], table["eta_high"]
        if len(low) == 0 or len(low) != len(high):
            return f"{name}: no bins or unequal eta_low/eta_high columns"
        width = high - low
        if not (np.all(np.isfinite(low)) and np.all(np.isfinite(high)) and np.all(width > tolerance)):
            return f"{name}: bins must have finite, positive widths"
        if not np.allclose(low[1:], high[:-1], rtol=0, atol=tolerance):
            i = int(np.argmax(np.abs(low[1:] - high[:-1]) > tolerance))
            return f"{name}: bins are not contiguous (bin {i} ends at {high[i]:g}, bin {i + 1} starts at {low[i + 1]:g})"
    if len(tk["eta_low"]) != len(tr["eta_low"]) or not (
            np.allclose(tk["eta_low"], tr["eta_low"], rtol=0, atol=tolerance)
            and np.allclose(tk["eta_high"], tr["eta_high"], rtol=0, atol=tolerance)):
        return ("tkLayout and trace bins differ (lower or upper edges): run trace_regions.py with --bins and "
                "--eta-max of the tkLayout CSV")
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("tklayout", type=Path)
    parser.add_argument("trace", type=Path)
    parser.add_argument("scans", type=Path, nargs="+")
    parser.add_argument("--out", type=Path, required=True, help="output prefix")
    parser.add_argument("--eta", type=float, nargs="+", default=[0.1, 0.5, 1.0, 1.3, 1.6, 2.0, 2.4, 2.8, 3.2, 3.6])
    parser.add_argument("--window", type=float, default=0.05)
    parser.add_argument("--label", default="tracker")
    args = parser.parse_args()

    tk = read_csv(args.tklayout)
    tr = read_csv(args.trace)
    problem = check_bins(tk, tr)
    if problem:
        sys.exit(problem)
    edges = np.append(tr["eta_low"], tr["eta_high"][-1])
    c = combine(tk, tr, scan_profile(args.scans, edges))

    keys = list(c)
    with open(f"{args.out}.csv", "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(keys)
        for i in range(len(c["eta_low"])):
            writer.writerow([f"{c[k][i]:.6g}" for k in keys])
    text = tables(c, args.eta, args.window, args.label)
    Path(f"{args.out}.md").write_text(text)
    print(text)
    plot(c, f"{args.out}.png", args.label, args.window)
    print(f"wrote {args.out}.csv, {args.out}.md, {args.out}.png")


if __name__ == "__main__":
    main()

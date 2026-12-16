#!/usr/bin/env python3
"""Material of a tkLayout-made CMS tracker GDML, split as tkLayout splits it (issue #140).

    trace_regions.py TRACKER.gdml MATERIALS.root OUT.csv [--bins 300] [--eta-max 4]
                     [--rays 64] [--rmax 1500] [--zmax 3194] [--seed 1]

Traces straight rays from the origin through a tracker GDML exported from
CMSSW (made with util/cmssw/dump_cms_tracker.sh from a geometry whose tracker
was designed with tkLayout, e.g. Run4D121) and integrates x/X0 and
lambda/lambda_I per eta bin (|eta|, both signs, phi uniform), up to COCOA's
tracker region (r < rmax, |z| < zmax, in mm).

Radiation and interaction lengths are Geant4's, read by material name from the
Materials tree of a COCOA output made with the same GDML (e.g. the geantino
scan), so that the totals can be compared with that scan directly.

Each step is classified
- by group, from the volume path: beam pipe (BeamTube*), inner tracker
  (Phase2Pixel*), outer tracker (Phase2OT*), tracker (the Tracker volume
  itself and volumes placed directly in it, e.g. the outer support tube), or
  other (outside these; not counted);
- by kind: module (inside a *Module volume), service (any other volume made
  of something else than air or vacuum), air (Air and Vacuum; tkLayout has no
  air);
- by tkLayout's tracking-volume location, applied per ray as in tkLayout's
  Track::assignTrackingVolumesToHits: from the first to the last module with
  active silicon (tkLayout_SenSi) crossed by the ray (--hit module: any
  module crossed), separately for the inner and the outer tracker: beam
  pipe, under the inner tracking volume, inner tracking volume, between,
  outer tracking volume, beyond (outside both tracking volumes; only in
  tkLayout's "full volume" plots).

Writes one row per eta bin: n_rays, then <quantity>_<column> for quantity in
x0, lambda and column in the groups x kinds (it_module, it_service, it_air,
ot_module, ..., beam_pipe, tracker_service, tracker_air), the locations
(loc_beam_pipe, loc_under_inner, loc_inner, loc_between, loc_outer,
loc_beyond; without air) and total (everything but "other", air included).
"""

import argparse
import csv
import math
from pathlib import Path
import re
import sys

import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.gErrorIgnoreLevel = ROOT.kError

GROUPS = ["beam_pipe", "it", "ot", "tracker"]
KINDS = ["module", "service", "air"]
LOCATIONS = ["beam_pipe", "under_inner", "inner", "between", "outer", "beyond"]

ROOT.gInterpreter.Declare(r"""
#include <TGeoManager.h>
#include <TGeoNavigator.h>
#include <TGeoNode.h>
#include <TGeoVolume.h>
#include <TGeoMaterial.h>
#include <cmath>
#include <string>
#include <vector>

namespace tklayout_trace {

// Volume name of a path component "<name>[0x...]_<copy>".
inline std::string Base(const std::string &component) {
    std::string name = component;
    const auto underscore = name.rfind('_');
    if (underscore != std::string::npos && underscore + 1 < name.size() &&
        name.find_first_not_of("0123456789", underscore + 1) == std::string::npos)
        name.resize(underscore);
    const auto address = name.find("0x");
    if (address != std::string::npos) name.resize(address);
    return name;
}

inline bool StartsWith(const std::string &s, const char *prefix) { return s.rfind(prefix, 0) == 0; }

inline bool EndsWith(const std::string &s, const std::string &suffix) {
    return s.size() >= suffix.size() && s.compare(s.size() - suffix.size(), suffix.size(), suffix) == 0;
}

enum Group { kBeam = 0, kIT = 1, kOT = 2, kTracker = 3, kOther = 4 };
enum Kind { kModule = 0, kService = 1, kAir = 2 };

struct Step {
    double s;  // path length at the middle of the step
    double x0, lambda;
    int group, kind;
};

// Traces one ray; adds x/X0 and lambda/lambda_I to `out`:
// [group*3 + kind] for groups 0..3 (12 values), then 6 locations, for x0;
// then the same 18 values for lambda.
void Trace(TGeoManager *geo, double eta, double phi, double rmax, double zmax,
           const std::vector<double> &x0_mm, const std::vector<double> &lambda_mm,
           const std::vector<int> &is_air, const std::vector<int> &is_active,
           bool any_module_crossing, std::vector<double> &out) {
    TGeoNavigator *nav = geo->GetCurrentNavigator();
    if (!nav) nav = geo->AddNavigator();
    const double theta = 2. * std::atan(std::exp(-eta));
    const double dir[3] = {std::sin(theta) * std::cos(phi), std::sin(theta) * std::sin(phi), std::cos(theta)};
    const double limit = std::min(rmax / std::sin(theta), zmax / std::abs(std::cos(theta)));  // mm
    nav->InitTrack(0., 0., 0., dir[0], dir[1], dir[2]);

    std::vector<Step> steps;
    // First and last active module crossing (entry, exit) per tracker part.
    double first[2] = {0., 0.}, last[2] = {0., 0.};
    bool any[2] = {false, false};
    std::string module_path;
    int module_part = -1;
    double module_entry = 0., module_exit = 0.;
    bool module_active = false;
    auto close_module = [&]() {
        if (!module_path.empty() && module_active) {
            if (!any[module_part] || module_entry < first[module_part]) first[module_part] = module_entry;
            if (!any[module_part] || module_exit > last[module_part]) last[module_part] = module_exit;
            any[module_part] = true;
        }
        module_path.clear();
        module_active = false;
    };

    double s = 0.;  // mm
    for (int i = 0; i < 2000000 && s < limit; ++i) {
        TGeoNode *node = nav->GetCurrentNode();
        if (!node || nav->IsOutside()) break;
        const std::string path = nav->GetPath();
        TGeoMaterial *material = node->GetVolume()->GetMaterial();
        const int index = material ? material->GetIndex() : -1;

        // Classify from the path.
        int group = kOther, kind = kService;
        std::string this_module;
        std::vector<std::string> components;
        for (std::size_t a = 1, b; a < path.size(); a = b + 1) {
            b = path.find('/', a);
            if (b == std::string::npos) b = path.size();
            components.push_back(path.substr(a, b - a));
        }
        int tracker_level = -1;
        for (std::size_t c = 0; c < components.size(); ++c) {
            const std::string base = Base(components[c]);
            if (StartsWith(base, "BeamTube")) { group = kBeam; break; }
            if (base == "Tracker") { tracker_level = int(c); break; }
        }
        if (tracker_level >= 0) {
            group = kTracker;
            if (tracker_level + 1 < int(components.size())) {
                const std::string top = Base(components[tracker_level + 1]);
                if (StartsWith(top, "Phase2Pixel")) group = kIT;
                else if (StartsWith(top, "Phase2OT")) group = kOT;
            }
            std::string prefix;
            for (std::size_t c = 0; c < components.size(); ++c) {
                prefix += "/" + components[c];
                if (int(c) > tracker_level && EndsWith(Base(components[c]), "Module")) {
                    this_module = prefix;
                    break;
                }
            }
        }
        if (index >= 0 && is_air[index]) kind = kAir;
        else if (!this_module.empty()) kind = kModule;

        nav->FindNextBoundaryAndStep();
        double step = std::min(nav->GetStep() * 10., limit - s);  // TGeo works in cm
        if (step < 0.) step = 0.;

        // Module crossings, for the tracking volumes.
        if (this_module != module_path) {
            close_module();
            if (!this_module.empty() && (group == kIT || group == kOT)) {
                module_path = this_module;
                module_part = group == kIT ? 0 : 1;
                module_entry = s;
            }
        }
        if (!module_path.empty()) {
            module_exit = s + step;
            if (step > 0. && (any_module_crossing || (index >= 0 && is_active[index]))) module_active = true;
        }

        if (group != kOther && index >= 0 && step > 0.)
            steps.push_back({s + 0.5 * step, step / x0_mm[index], step / lambda_mm[index], group, kind});
        s += step;
    }
    close_module();

    for (const Step &st : steps) {
        const int slot = st.group * 3 + st.kind;
        out[slot] += st.x0;
        out[18 + slot] += st.lambda;
        if (st.kind == kAir) continue;
        int location;
        if (st.group == kBeam) location = 0;
        else {
            // tkLayout: an absent part has first = last = 0.
            const double d = st.s;
            if (d < first[0]) location = 1;
            else if (d >= first[0] && d <= last[0]) location = 2;
            else if (d > last[0] && d < first[1]) location = 3;
            else if (d >= first[1] && d <= last[1]) location = 4;
            else location = 5;
        }
        out[12 + location] += st.x0;
        out[18 + 12 + location] += st.lambda;
    }
}

}  // namespace tklayout_trace
""")


def strip(name):
    return re.sub(r"0x[0-9a-fA-F]+", "", name)


def geant4_lengths(materials_root):
    """{stripped name without the import prefix: (x0_mm, lambda_mm)} from a COCOA output."""
    f = ROOT.TFile.Open(str(materials_root))
    tree = f.Get("Materials") if f else None
    if not tree:
        sys.exit(f"{materials_root}: no Materials tree")
    lengths = {}
    for entry in tree:
        name = strip(str(entry.name))
        lengths.setdefault(name, (float(entry.x0_mm), float(entry.lambda_mm)))
    f.Close()
    return lengths


class Tracer:
    """A tracker GDML with Geant4's radiation and interaction lengths per material."""

    def __init__(self, gdml, materials_root):
        lengths = geant4_lengths(materials_root)
        self.geo = ROOT.TGeoManager.Import(str(gdml))
        if not self.geo:
            sys.exit(f"{gdml}: cannot be read")
        n_materials = self.geo.GetListOfMaterials().GetSize()
        self.x0 = ROOT.std.vector("double")(n_materials, 1e30)
        self.lam = ROOT.std.vector("double")(n_materials, 1e30)
        self.is_air = ROOT.std.vector("int")(n_materials, 0)
        self.is_active = ROOT.std.vector("int")(n_materials, 0)
        missing = []
        for material in self.geo.GetListOfMaterials():
            name = strip(material.GetName())
            found = lengths.get(name) or next(
                (v for k, v in lengths.items() if k.endswith("_" + name) and not k.startswith("G4_")), None)
            if found is None:
                missing.append(name)
                continue
            i = material.GetIndex()
            self.x0[i], self.lam[i] = found
            self.is_air[i] = int(name in ("Air", "Vacuum"))
            self.is_active[i] = int(name == "tkLayout_SenSi")
        if missing:
            sys.exit(f"materials not in {materials_root}: {', '.join(sorted(missing)[:10])} ({len(missing)})")
        self._out = ROOT.std.vector("double")(36, 0.)

    def ray(self, eta, phi, rmax, zmax, hit="sensor"):
        """[x0 by group and kind (12), x0 by location (6), the same 18 for lambda] of one ray."""
        for i in range(36):
            self._out[i] = 0.
        ROOT.tklayout_trace.Trace(self.geo, eta, phi, rmax, zmax, self.x0, self.lam, self.is_air, self.is_active,
                                  hit == "module", self._out)
        return list(self._out)


def trace_bins(args, bins):
    """Rows of the output for the given eta bins."""
    tracer = Tracer(args.gdml, args.materials)
    columns = [f"{g}_{k}" for g in GROUPS for k in KINDS] + [f"loc_{l}" for l in LOCATIONS]
    rng = ROOT.TRandom3(args.seed)
    width = args.eta_max / args.bins
    rows = []
    for n, b in enumerate(bins):
        rng.SetSeed(args.seed * 100003 + b)
        sums = [0.] * 36
        for _ in range(args.rays):
            eta = (b + rng.Uniform()) * width * (1 if rng.Uniform() < 0.5 else -1)
            phi = rng.Uniform(2 * math.pi)
            for i, v in enumerate(tracer.ray(eta, phi, args.rmax, args.zmax, args.hit)):
                sums[i] += v
        mean = [v / args.rays for v in sums]
        row = {"eta_low": b * width, "eta_high": (b + 1) * width, "n_rays": args.rays}
        for q, offset in (("x0", 0), ("lambda", 18)):
            for i, c in enumerate(columns):
                row[f"{q}_{c}"] = mean[offset + i]
            row[f"{q}_total"] = sum(mean[offset:offset + 12])
        rows.append(row)
        if n % 25 == 0:
            print(f"bin {b}: |eta| {row['eta_low']:.3f} x/X0 {row['x0_total']:.4f}", flush=True)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("gdml", type=Path)
    parser.add_argument("materials", type=Path, help="COCOA output with the Materials tree (same GDML)")
    parser.add_argument("output", type=Path)
    parser.add_argument("--bins", type=int, default=300, help="eta bins in 0..eta-max (tkLayout: 300 with -N >= 2000)")
    parser.add_argument("--eta-max", type=float, default=4.0)
    parser.add_argument("--rays", type=int, default=64, help="rays per bin (random |eta| in the bin, sign and phi)")
    parser.add_argument("--rmax", type=float, default=1500.0, help="mm")
    parser.add_argument("--zmax", type=float, default=1500.0 * math.sinh(1.5), help="mm")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--hit", choices=("sensor", "module"), default="sensor",
                        help="what starts and ends a tracking volume: crossing a module's active silicon "
                             "(as tkLayout) or crossing any part of a module volume")
    parser.add_argument("--jobs", type=int, default=1, help="processes (bins are shared out; same result)")
    parser.add_argument("--first-bin", type=int, default=0, help="for splitting a run")
    parser.add_argument("--last-bin", type=int, default=None, help="exclusive")
    args = parser.parse_args()

    last_bin = args.bins if args.last_bin is None else args.last_bin
    bins = list(range(args.first_bin, last_bin))
    if args.jobs > 1:
        # One process per chunk of bins, each with its own geometry; rays per
        # bin are seeded by bin, so the result does not depend on --jobs.
        import multiprocessing
        chunks = [bins[i::args.jobs] for i in range(args.jobs)]
        with multiprocessing.get_context("fork").Pool(args.jobs) as pool:
            parts = pool.starmap(trace_bins, [(args, chunk) for chunk in chunks if chunk])
        rows = sorted((row for part in parts for row in part), key=lambda r: r["eta_low"])
    else:
        rows = trace_bins(args, bins)
    with open(args.output, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {args.output} ({len(rows)} bins)")


if __name__ == "__main__":
    main()

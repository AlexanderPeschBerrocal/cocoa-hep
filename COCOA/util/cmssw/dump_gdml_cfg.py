# Write the Geant4 geometry of a CMSSW geometry scenario as GDML (issue #137,
# docs/gdml_tracker.md). Run inside a CMSSW environment (cmsenv), or use
# dump_cms_tracker.sh, which also sets up CMSSW and extracts the tracker:
#   cmsRun dump_gdml_cfg.py scenario=2018 output=cms_2018.gdml [era=Run3_2024] [dd4hep=1]
#          [trackerxml=DIR]
# The era (Configuration.Eras.Era_<era>_cff) registers the sensitive detectors
# and hit collections of the subsystems in that geometry; Run-3 eras also
# switch to the DD4hep geometry (dd4hep=1). One event with dummy physics and no
# field is simulated; CMSSW writes the GDML when the Geant4 geometry is built.
#
# trackerxml (issue #139, docs/tklayout.md): a directory, relative to the
# CMSSW search path (e.g. $CMSSW_BASE/src), with the CMSSW files exported by
# tkLayout (tklayout --xml). They replace the scenario's files of the same
# names (TRACKER_EXPORT_FILES) in Geometry/Tracker{Common,Sim,Reco}Data/data/PhaseII/;
# everything else of the scenario (trackerParameters.xml, the common tracker
# files, the rest of CMS) stays. DDD scenarios only (Phase-2). Tube and
# polycone solids of the replacement files are checked first (rMin < rMax,
# dz > 0): tkLayout has exported a tube with rMin > rMax.
import re

import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing

options = VarParsing("analysis")
options.register("scenario", "2018", VarParsing.multiplicity.singleton, VarParsing.varType.string,
                 "Geometry scenario X of Configuration.Geometry.Geometry[DD4hep]ExtendedXReco_cff")
options.register("output", "cms.gdml", VarParsing.multiplicity.singleton, VarParsing.varType.string, "GDML file")
options.register("dd4hep", 0, VarParsing.multiplicity.singleton, VarParsing.varType.int, "1: DD4hep geometry")
options.register("era", "", VarParsing.multiplicity.singleton, VarParsing.varType.string, "e.g. Run3_2024, Phase2C22I13M9")
options.register("trackerxml", "", VarParsing.multiplicity.singleton, VarParsing.varType.string,
                 "directory (in the CMSSW search path) with tkLayout's exported tracker files")
options.parseArguments()

TRACKER_EXPORT_FILES = ("tracker.xml", "otst.xml", "pixel.xml", "pixbar.xml", "pixfwd.xml",
                        "trackerStructureTopology.xml", "pixelStructureTopology.xml", "trackersens.xml",
                        "pixelsens.xml", "trackerProdCuts.xml", "pixelProdCuts.xml", "trackerRecoMaterial.xml")


def check_solids(path):
    """Tubs and Polycone solids with rMin >= rMax or dz <= 0 in a DDD file."""
    def length(value):
        number = float(re.match(r"[-+0-9.eE]+", value).group(0))
        return number * {"mm": 1.0, "cm": 10.0, "m": 1000.0}.get(value.partition("*")[2] or "mm", float("nan"))
    text = open(path).read()
    bad = []
    for name, r1, r2, dz in re.findall(r'<Tubs name="([^"]+)" rMin="([^"]+)" rMax="([^"]+)" dz="([^"]+)"', text):
        if not length(r1) < length(r2) or not length(dz) > 0:
            bad.append(f"{name} (rMin {r1}, rMax {r2}, dz {dz})")
    for name, body in re.findall(r'<Polycone name="([^"]+)"[^>]*>(.*?)</Polycone>', text, re.S):
        for r1, r2 in re.findall(r'<ZSection[^>]*rMin="([^"]+)" rMax="([^"]+)"', body):
            if "[" not in r1 + r2 and not length(r1) <= length(r2):
                bad.append(f"{name} (rMin {r1}, rMax {r2})")
    return bad


def replace_tracker_files(source, directory):
    import os
    replaced, files = set(), []
    for f in source.geomXMLFiles:
        m = re.fullmatch(r"Geometry/Tracker(?:Common|Sim|Reco)Data/data/PhaseII/[^/]+/([A-Za-z]+\.xml)", f)
        if m and m.group(1) in TRACKER_EXPORT_FILES:
            if m.group(1) in replaced:
                raise RuntimeError(f"trackerxml: the scenario lists {m.group(1)} twice")
            replaced.add(m.group(1))
            files.append(f"{directory}/{m.group(1)}")
        else:
            files.append(f)
    missing = set(TRACKER_EXPORT_FILES) - replaced
    if missing:
        raise RuntimeError(f"trackerxml: the scenario has no {', '.join(sorted(missing))} to replace")
    search = [p for p in os.environ.get("CMSSW_SEARCH_PATH", "").split(":") if p]
    for name in TRACKER_EXPORT_FILES:
        path = next((os.path.join(p, directory, name) for p in search if os.path.isfile(os.path.join(p, directory, name))), None)
        if path is None:
            raise RuntimeError(f"trackerxml: {directory}/{name} not found in CMSSW_SEARCH_PATH")
        bad = check_solids(path)
        if bad:
            raise RuntimeError(f"trackerxml: invalid solids in {path}: {'; '.join(bad[:5])}")
    source.geomXMLFiles = cms.vstring(*files)
    print(f"trackerxml: replaced {len(replaced)} tracker files with {directory}/*")

if options.era:
    import importlib
    era = getattr(importlib.import_module(f"Configuration.Eras.Era_{options.era}_cff"), options.era)
    process = cms.Process("DumpGDML", era)
else:
    process = cms.Process("DumpGDML")
flavour = "DD4hepExtended" if options.dd4hep else "Extended"
process.load(f"Configuration.Geometry.Geometry{flavour}{options.scenario}Reco_cff")
if options.trackerxml:
    if options.dd4hep or not hasattr(process, "XMLIdealGeometryESSource"):
        raise RuntimeError("trackerxml: needs a DDD scenario (XMLIdealGeometryESSource), e.g. Run4D121")
    replace_tracker_files(process.XMLIdealGeometryESSource, options.trackerxml)

from SimG4Core.PrintGeomInfo.g4TestGeometry_cfi import checkOverlap
process = checkOverlap(process)       # one event, dummy physics, no field
if options.dd4hep:
    process.g4SimHits.g4GeometryDD4hepSource = True
process.g4SimHits.FileNameGDML = options.output
process.MessageLogger.cerr.FwkReport.reportEvery = 1

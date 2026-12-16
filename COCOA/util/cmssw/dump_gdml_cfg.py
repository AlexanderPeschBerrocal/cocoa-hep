# Write the Geant4 geometry of a CMSSW geometry scenario as GDML (issue #137,
# docs/gdml_tracker.md). Run inside a CMSSW environment (cmsenv), or use
# dump_cms_tracker.sh, which also sets up CMSSW and extracts the tracker:
#   cmsRun dump_gdml_cfg.py scenario=2018 output=cms_2018.gdml [era=Run3_2024] [dd4hep=1]
# The era (Configuration.Eras.Era_<era>_cff) registers the sensitive detectors
# and hit collections of the subsystems in that geometry; Run-3 eras also
# switch to the DD4hep geometry (dd4hep=1). One event with dummy physics and no
# field is simulated; CMSSW writes the GDML when the Geant4 geometry is built.
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing

options = VarParsing("analysis")
options.register("scenario", "2018", VarParsing.multiplicity.singleton, VarParsing.varType.string,
                 "Geometry scenario X of Configuration.Geometry.Geometry[DD4hep]ExtendedXReco_cff")
options.register("output", "cms.gdml", VarParsing.multiplicity.singleton, VarParsing.varType.string, "GDML file")
options.register("dd4hep", 0, VarParsing.multiplicity.singleton, VarParsing.varType.int, "1: DD4hep geometry")
options.register("era", "", VarParsing.multiplicity.singleton, VarParsing.varType.string, "e.g. Run3_2024, Phase2C22I13M9")
options.parseArguments()

if options.era:
    import importlib
    era = getattr(importlib.import_module(f"Configuration.Eras.Era_{options.era}_cff"), options.era)
    process = cms.Process("DumpGDML", era)
else:
    process = cms.Process("DumpGDML")
flavour = "DD4hepExtended" if options.dd4hep else "Extended"
process.load(f"Configuration.Geometry.Geometry{flavour}{options.scenario}Reco_cff")

from SimG4Core.PrintGeomInfo.g4TestGeometry_cfi import checkOverlap
process = checkOverlap(process)       # one event, dummy physics, no field
if options.dd4hep:
    process.g4SimHits.g4GeometryDD4hepSource = True
process.g4SimHits.FileNameGDML = options.output
process.MessageLogger.cerr.FwkReport.reportEvery = 1

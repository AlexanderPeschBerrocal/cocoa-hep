#!/usr/bin/env bash
# Dump a CMS geometry scenario from CMSSW to GDML and extract the tracker and
# the beam pipe inside COCOA's tracker volume for Geometry_definition.Tracker_gdml
# (issue #137, docs/gdml_tracker.md).
#
#   dump_cms_tracker.sh SCENARIO OUTDIR [--with-timing]
#
# SCENARIO: 2016 (Phase-0), 2017, 2018 (Phase-1), 2024, 2026 (Phase-1, Run 3),
# Run4D114, Run4D121 (Phase-2; default without the Barrel Timing Layer, which
# CMSSW places inside the Tracker volume; --with-timing keeps it).
#
# Environment: CMSSW_RELEASE (default CMSSW_16_1_4), SCRAM_ARCH (default
# el9_amd64_gcc13), CMSSW_AREA (directory for the CMSSW project area, default
# OUTDIR/cmssw). Needs /cvmfs/cms.cern.ch.
#
# Writes OUTDIR/cms_<SCENARIO>_full.gdml (whole detector), OUTDIR/cms_<SCENARIO>_tracker.gdml,
# OUTDIR/cms_<SCENARIO>.log and OUTDIR/cms_<SCENARIO>.provenance.txt (release,
# scenario, era, commands, checksums).
set -euo pipefail

scenario="${1:?usage: dump_cms_tracker.sh SCENARIO OUTDIR [--with-timing]}"
outdir="${2:?usage: dump_cms_tracker.sh SCENARIO OUTDIR [--with-timing]}"
with_timing="${3:-}"
cocoa_util_cmssw="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
release="${CMSSW_RELEASE:-CMSSW_16_1_4}"
export SCRAM_ARCH="${SCRAM_ARCH:-el9_amd64_gcc13}"

# era, DD4hep flag, tracker volume, beam-pipe pieces within |z| < 3194 mm, dropped volumes
# (beam pipe: the sections along the tracker; the Phase-1 BeamTube8 flange at
# z = 3120-3162 mm, |eta| ~ 4.6, is left out).
drop=""
case "$scenario" in
    2016|2017|2018) era=""; dd4hep=0; keep="Tracker BeamTube1 BeamTube2 BeamTube3" ;;
    2024|2026)      era="Run3_${scenario}"; dd4hep=1
                    keep="tracker_Tracker beampipe_BeamTube1 beampipe_BeamTube2 beampipe_BeamTube4" ;;
    Run4D114)       era="Phase2C17I13M9"; dd4hep=0; keep="Tracker BeamTube1 BeamTube2 BeamTube4"; drop="BarrelTimingLayer" ;;
    Run4D121)       era="Phase2C22I13M9"; dd4hep=0; keep="Tracker BeamTube1 BeamTube2 BeamTube4"; drop="BarrelTimingLayer" ;;
    *) echo "dump_cms_tracker.sh: scenario '$scenario' not validated; see docs/gdml_tracker.md" >&2; exit 2 ;;
esac
[[ "$with_timing" == "--with-timing" ]] && drop=""

mkdir -p "$outdir"
outdir="$(cd "$outdir" && pwd)"
area="${CMSSW_AREA:-$outdir/cmssw}"
full="$outdir/cms_${scenario}_full.gdml"
tracker="$outdir/cms_${scenario}_tracker.gdml"
log="$outdir/cms_${scenario}.log"

mkdir -p "$area"
(
    set +u
    source /cvmfs/cms.cern.ch/cmsset_default.sh
    cd "$area"
    [[ -d "$release" ]] || scram -a "$SCRAM_ARCH" project "$release"
    cd "$release/src"
    eval "$(scram runtime -sh)"
    cd "$outdir"
    rm -f "$full"     # Geant4 does not overwrite GDML files
    cmsRun "$cocoa_util_cmssw/dump_gdml_cfg.py" scenario="$scenario" output="$full" dd4hep="$dd4hep" ${era:+era=$era}
) > "$log" 2>&1 || { echo "cmsRun failed; see $log" >&2; exit 1; }

args=()
for volume in $keep; do args+=(--keep "$volume"); done
for volume in $drop; do args+=(--drop "$volume"); done
python3 "$cocoa_util_cmssw/../gdml_extract.py" "$full" "$tracker" "${args[@]}" | tee -a "$log"

{
    echo "scenario:  $scenario (Configuration.Geometry.Geometry$([[ $dd4hep == 1 ]] && echo DD4hep)Extended${scenario}Reco_cff)"
    echo "era:       ${era:-none}"
    echo "release:   $release ($SCRAM_ARCH)"
    echo "dump:      cmsRun COCOA/util/cmssw/dump_gdml_cfg.py scenario=$scenario dd4hep=$dd4hep ${era:+era=$era}"
    echo "extract:   gdml_extract.py ${args[*]}"
    echo "Tracker_gdml volumes: $(echo "$keep" | sed 's/ /, /g')"
    sha256sum "$full" "$tracker" | sed "s|$outdir/||"
} > "$outdir/cms_${scenario}.provenance.txt"
cat "$outdir/cms_${scenario}.provenance.txt"

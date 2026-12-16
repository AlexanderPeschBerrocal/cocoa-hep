#!/usr/bin/env bash
# Dump a CMS geometry scenario from CMSSW to GDML and extract the tracker and
# the beam pipe inside COCOA's tracker volume for Geometry_definition.Tracker_gdml
# (issue #137, docs/gdml_tracker.md).
#
#   dump_cms_tracker.sh SCENARIO OUTDIR [--with-timing] [--reuse-dump]
#                       [--tracker-xml DIR [--tag NAME]]
#
# SCENARIO: 2016 (Phase-0), 2017, 2018 (Phase-1), 2024, 2026 (Phase-1, Run 3),
# Run4D114, Run4D121 (Phase-2; default without the Barrel Timing Layer, which
# CMSSW places inside the Tracker volume; --with-timing keeps it and writes
# cms_<SCENARIO>_tracker_with_timing.gdml), and the official tracker-material
# variants of 2018 and 2024: <year>FlatMinus10Percent, FlatMinus05Percent,
# FlatPlus05Percent, FlatPlus10Percent, ZeroMaterial.
#
# --reuse-dump extracts from an existing OUTDIR/cms_<SCENARIO>_full.gdml
# instead of running CMSSW again (e.g. for --with-timing after a default run).
#
# --tracker-xml DIR (issue #139, docs/tklayout.md; Phase-2 scenarios): use the
# tracker exported by tkLayout (tklayout --xml; DIR = <standard
# directory>/xml/<layout>) in place of the scenario's tracker. DIR is copied
# into the CMSSW area (src/COCOA/TkLayoutExport/<NAME>); the outputs are
# named cms_<SCENARIO>_<NAME>_*, NAME defaulting to DIR's name, and the
# provenance records the checksum of every exported file.
#
# Environment: CMSSW_RELEASE (default CMSSW_16_1_4), SCRAM_ARCH (default
# el9_amd64_gcc13), CMSSW_AREA (directory for the CMSSW project area, default
# OUTDIR/cmssw). Needs /cvmfs/cms.cern.ch.
#
# Writes OUTDIR/cms_<SCENARIO>_full.gdml (whole detector), OUTDIR/cms_<SCENARIO>_tracker.gdml,
# OUTDIR/cms_<SCENARIO>.log and OUTDIR/cms_<SCENARIO>.provenance.txt (release,
# scenario, era, commands, checksums).
set -euo pipefail

usage="usage: dump_cms_tracker.sh SCENARIO OUTDIR [--with-timing] [--reuse-dump] [--tracker-xml DIR [--tag NAME]]"
scenario="${1:?$usage}"
outdir="${2:?$usage}"
shift 2
with_timing=""
reuse=""
tracker_xml=""
tag=""
while (($#)); do
    case "$1" in
        --with-timing) with_timing=1 ;;
        --reuse-dump)  reuse=1 ;;
        --tracker-xml) tracker_xml="${2:?--tracker-xml needs a directory}"; shift ;;
        --tag)         tag="${2:?--tag needs a name}"; shift ;;
        *) echo "dump_cms_tracker.sh: unknown option '$1'; $usage" >&2; exit 2 ;;
    esac
    shift
done
if [[ -n "$tracker_xml" ]]; then
    [[ -d "$tracker_xml" ]] || { echo "dump_cms_tracker.sh: --tracker-xml: no directory $tracker_xml" >&2; exit 2; }
    tracker_xml="$(cd "$tracker_xml" && pwd)"
    tag="${tag:-$(basename "$tracker_xml")}"
    [[ "$tag" =~ ^[A-Za-z0-9_.-]+$ ]] || { echo "dump_cms_tracker.sh: --tag '$tag': letters, digits, _ . - only" >&2; exit 2; }
    [[ "$scenario" == Run4* ]] || { echo "dump_cms_tracker.sh: --tracker-xml needs a Phase-2 scenario (Run4D...)" >&2; exit 2; }
elif [[ -n "$tag" ]]; then
    echo "dump_cms_tracker.sh: --tag without --tracker-xml" >&2; exit 2
fi
name="${scenario}${tag:+_$tag}"
cocoa_util_cmssw="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
release="${CMSSW_RELEASE:-CMSSW_16_1_4}"
export SCRAM_ARCH="${SCRAM_ARCH:-el9_amd64_gcc13}"

# era, DD4hep flag, tracker volume, beam-pipe pieces within |z| < 3194 mm, dropped volumes
# (beam pipe: the sections along the tracker; the Phase-1 BeamTube8 flange at
# z = 3120-3162 mm, |eta| ~ 4.6, is left out).
drop=""
case "$scenario" in
    2016|2017|2018|2018Flat*Percent|2018ZeroMaterial)
                    era=""; dd4hep=0; keep="Tracker BeamTube1 BeamTube2 BeamTube3" ;;
    2024|2026|2024Flat*Percent|2024ZeroMaterial)
                    era="Run3_${scenario:0:4}"; dd4hep=1
                    keep="tracker_Tracker beampipe_BeamTube1 beampipe_BeamTube2 beampipe_BeamTube4" ;;
    Run4D114)       era="Phase2C17I13M9"; dd4hep=0; keep="Tracker BeamTube1 BeamTube2 BeamTube4"; drop="BarrelTimingLayer" ;;
    Run4D121)       era="Phase2C22I13M9"; dd4hep=0; keep="Tracker BeamTube1 BeamTube2 BeamTube4"; drop="BarrelTimingLayer" ;;
    *) echo "dump_cms_tracker.sh: scenario '$scenario' not validated; see docs/gdml_tracker.md" >&2; exit 2 ;;
esac
[[ -n "$with_timing" ]] && drop=""

mkdir -p "$outdir"
outdir="$(cd "$outdir" && pwd)"
area="${CMSSW_AREA:-$outdir/cmssw}"
full="$outdir/cms_${name}_full.gdml"
tracker="$outdir/cms_${name}_tracker${with_timing:+_with_timing}.gdml"
log="$outdir/cms_${name}${with_timing:+_with_timing}.log"

if [[ -n "$reuse" ]]; then
    [[ -s "$full" ]] || { echo "dump_cms_tracker.sh: --reuse-dump: $full does not exist" >&2; exit 2; }
    echo "reusing $full" > "$log"
else
    mkdir -p "$area"
    (
        set +u
        source /cvmfs/cms.cern.ch/cmsset_default.sh
        cd "$area"
        [[ -d "$release" ]] || scram -a "$SCRAM_ARCH" project "$release"
        cd "$release/src"
        eval "$(scram runtime -sh)"
        if [[ -n "$tracker_xml" ]]; then
            rm -rf "COCOA/TkLayoutExport/$tag"
            mkdir -p "COCOA/TkLayoutExport/$tag"
            cp "$tracker_xml"/*.xml "COCOA/TkLayoutExport/$tag/"
        fi
        cd "$outdir"
        rm -f "$full"     # Geant4 does not overwrite GDML files
        cmsRun "$cocoa_util_cmssw/dump_gdml_cfg.py" scenario="$scenario" output="$full" dd4hep="$dd4hep" ${era:+era=$era} \
            ${tracker_xml:+trackerxml=COCOA/TkLayoutExport/$tag}
    ) > "$log" 2>&1 || { echo "cmsRun failed; see $log" >&2; exit 1; }
fi

args=()
for volume in $keep; do args+=(--keep "$volume"); done
for volume in $drop; do args+=(--drop "$volume"); done
python3 "$cocoa_util_cmssw/../gdml_extract.py" "$full" "$tracker" "${args[@]}" | tee -a "$log"

{
    echo "scenario:  $scenario (Configuration.Geometry.Geometry$([[ $dd4hep == 1 ]] && echo DD4hep)Extended${scenario}Reco_cff)"
    echo "era:       ${era:-none}"
    echo "release:   $release ($SCRAM_ARCH)"
    echo "dump:      cmsRun COCOA/util/cmssw/dump_gdml_cfg.py scenario=$scenario dd4hep=$dd4hep ${era:+era=$era}${tracker_xml:+ trackerxml=COCOA/TkLayoutExport/$tag}${reuse:+ (existing dump reused)}"
    echo "extract:   gdml_extract.py ${args[*]}"
    echo "Tracker_gdml volumes: $(echo "$keep" | sed 's/ /, /g')"
    sha256sum "$full" "$tracker" | sed "s|$outdir/||"
    if [[ -n "$tracker_xml" ]]; then
        echo "tracker from tkLayout export $tracker_xml:"
        grep -h -m1 "tkLayout revision" "$tracker_xml/tracker.xml" | sed 's/^ */  /' || true
        for cfg in "$tracker_xml"/*.cfg; do [[ -f "$cfg" ]] && echo "  layout with includes: $(basename "$cfg")"; done
        (cd "$tracker_xml" && sha256sum ./*.xml | sed 's|\./|  |')
    fi
} > "$outdir/cms_${name}${with_timing:+_with_timing}.provenance.txt"
cat "$outdir/cms_${name}${with_timing:+_with_timing}.provenance.txt"

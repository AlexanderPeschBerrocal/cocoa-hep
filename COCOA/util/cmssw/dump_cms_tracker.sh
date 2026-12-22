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
# CMSSW places inside the Tracker volume), and the official tracker-material
# variants of 2018 and 2024: <year>FlatMinus10Percent, FlatMinus05Percent,
# FlatPlus05Percent, FlatPlus10Percent, ZeroMaterial. Other names are rejected.
#
# --with-timing (Phase-2 scenarios) keeps the Barrel Timing Layer and writes
# cms_<SCENARIO>_tracker_with_timing.gdml. The run fails if the dump has no
# such layer inside the kept volumes.
#
# --reuse-dump extracts from an existing OUTDIR/cms_<SCENARIO>_full.gdml
# instead of running CMSSW again (e.g. for --with-timing after a default run).
# The dump must match the checksum, scenario and tkLayout XML of its generation
# record, and an unreadable or incomplete record is an error; without a record
# its origin is recorded as unknown.
#
# --tracker-xml DIR (issue #139, docs/tklayout.md; Phase-2 scenarios): use the
# tracker exported by tkLayout (tklayout --xml; DIR = <standard
# directory>/xml/<layout>) in place of the scenario's tracker. DIR is only
# read: the files are copied to a directory of this run in the CMSSW area
# (src/COCOA/TkLayoutExport/<NAME>.XXXXXX), removed afterwards. The outputs are
# named cms_<SCENARIO>_<NAME>_*, NAME defaulting to DIR's name, and the
# generation record has the checksum of every exported file.
#
# Environment: CMSSW_RELEASE (default CMSSW_16_1_4), SCRAM_ARCH (default
# el9_amd64_gcc13), CMSSW_AREA (directory for the CMSSW project area, default
# OUTDIR/cmssw), CMSSET_DEFAULT (CMS setup script, default
# /cvmfs/cms.cern.ch/cmsset_default.sh).
#
# Writes in OUTDIR, for the full dump (not touched by --reuse-dump):
#   cms_<SCENARIO>_full.gdml             whole detector
#   cms_<SCENARIO>_full.log              CMSSW output
#   cms_<SCENARIO>_full.provenance.txt   generation record: release, scenario,
#                                        era, command, checksums
# and for the extracted tracker (with --with-timing: ..._tracker_with_timing.*):
#   cms_<SCENARIO>_tracker.gdml, cms_<SCENARIO>_tracker.log,
#   cms_<SCENARIO>_tracker.provenance.txt (extraction, and the generation
#   record of the dump it was made from).
# Everything is made in a staging directory in OUTDIR and moved into place only
# after generation, extraction and checksums succeeded. A failed run leaves the
# earlier files as they were and its log as cms_<SCENARIO>.failed-<time>.log. If
# earlier files cannot be put back, the staging directory with them is kept and
# its path printed.
set -euo pipefail

usage="usage: dump_cms_tracker.sh SCENARIO OUTDIR [--with-timing] [--reuse-dump] [--tracker-xml DIR [--tag NAME]]"
usage_error() { echo "dump_cms_tracker.sh: $1" >&2; exit 2; }
fail() { echo "dump_cms_tracker.sh: $1" >&2; exit 1; }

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
        *) usage_error "unknown option '$1'; $usage" ;;
    esac
    shift
done

# era, DD4hep flag, tracker volume, beam-pipe pieces within |z| < 3194 mm, timing layer
# (beam pipe: the sections along the tracker; the Phase-1 BeamTube8 flange at
# z = 3120-3162 mm, |eta| ~ 4.6, is left out).
timing=""
case "$scenario" in
    2016|2017|2018|2018FlatMinus10Percent|2018FlatMinus05Percent|2018FlatPlus05Percent|2018FlatPlus10Percent|2018ZeroMaterial)
                    era=""; dd4hep=0; keep="Tracker BeamTube1 BeamTube2 BeamTube3" ;;
    2024|2026|2024FlatMinus10Percent|2024FlatMinus05Percent|2024FlatPlus05Percent|2024FlatPlus10Percent|2024ZeroMaterial)
                    era="Run3_${scenario:0:4}"; dd4hep=1
                    keep="tracker_Tracker beampipe_BeamTube1 beampipe_BeamTube2 beampipe_BeamTube4" ;;
    Run4D114)       era="Phase2C17I13M9"; dd4hep=0; keep="Tracker BeamTube1 BeamTube2 BeamTube4"; timing="BarrelTimingLayer" ;;
    Run4D121)       era="Phase2C22I13M9"; dd4hep=0; keep="Tracker BeamTube1 BeamTube2 BeamTube4"; timing="BarrelTimingLayer" ;;
    *) usage_error "scenario '$scenario' not validated; see docs/gdml_tracker.md" ;;
esac
[[ -z "$with_timing" || -n "$timing" ]] ||
    usage_error "--with-timing: scenario $scenario has no Barrel Timing Layer (Phase-2 scenarios only)"
if [[ -n "$tracker_xml" ]]; then
    [[ -d "$tracker_xml" ]] || usage_error "--tracker-xml: no directory $tracker_xml"
    tracker_xml="$(cd -- "$tracker_xml" && pwd)"
    compgen -G "$tracker_xml/*.xml" > /dev/null || usage_error "--tracker-xml: no .xml files in $tracker_xml"
    tag="${tag:-$(basename -- "$tracker_xml")}"
    [[ "$tag" =~ ^[A-Za-z0-9_.-]+$ ]] || usage_error "--tag '$tag': letters, digits, _ . - only"
    [[ "$scenario" == Run4* ]] || usage_error "--tracker-xml needs a Phase-2 scenario (Run4D...)"
elif [[ -n "$tag" ]]; then
    usage_error "--tag without --tracker-xml"
fi

# File names. Log and record are named after the GDML file they describe: a
# shorter common name was ambiguous for tags ending in _with_timing (issue #231).
base="cms_${scenario}${tag:+_$tag}"
full="${base}_full"
tracker="${base}_tracker${with_timing:+_with_timing}"
cocoa_util="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
# (cmsset_default.sh, sourced below, overwrites a variable "arch".)
release="${CMSSW_RELEASE:-CMSSW_16_1_4}"
scram_arch="${SCRAM_ARCH:-el9_amd64_gcc13}"
cmsset="${CMSSET_DEFAULT:-/cvmfs/cms.cern.ch/cmsset_default.sh}"

if [[ -n "$reuse" ]]; then
    [[ -s "$outdir/$full.gdml" ]] || usage_error "--reuse-dump: $outdir/$full.gdml does not exist"
fi
mkdir -p -- "$outdir"
outdir="$(cd -- "$outdir" && pwd)"

# --- Staging and publication ---------------------------------------------------
# On the file system of OUTDIR, so that the final moves are renames.
stage="$(mktemp -d "$outdir/.$base.XXXXXX")"
mkdir "$stage/new" "$stage/old"
publishing=()
published=""
finish() {
    local status=$? file failed keep_stage="" earlier="earlier files unchanged"
    trap - EXIT
    trap '' INT TERM HUP
    set +e
    # Interrupted publication: put the earlier files back. A file still in
    # new/ was not moved, so the one in OUTDIR is the earlier one: leave it.
    for file in ${publishing[@]+"${publishing[@]}"}; do
        [[ -e "$stage/new/$file" ]] && continue
        if [[ -e "$stage/old/$file" ]]; then
            mv -f -- "$stage/old/$file" "$outdir/$file" && continue
            echo "dump_cms_tracker.sh: cannot restore $outdir/$file; the earlier file is $stage/old/$file" >&2
        else
            mv -f -- "$outdir/$file" "$stage/new/$file" && continue
            echo "dump_cms_tracker.sh: cannot remove $outdir/$file, a file of the failed run" >&2
        fi
        keep_stage=1
        earlier="earlier files NOT completely restored"
    done
    if ((status)) && [[ -z "$published" ]]; then
        [[ -s "$stage/log" ]] || cat "$stage/new/$full.log" "$stage/new/$tracker.log" > "$stage/log" 2>/dev/null
        if [[ -s "$stage/log" ]]; then
            failed="$outdir/$base.failed-$(date +%Y%m%d-%H%M%S)-$$.log"
            mv -- "$stage/log" "$failed" || { failed="$stage/log"; keep_stage=1; }
            echo "dump_cms_tracker.sh: failed, $earlier; log: $failed" >&2
        fi
    fi
    if [[ -n "$keep_stage" ]]; then
        echo "dump_cms_tracker.sh: kept $stage for recovery; delete it when it is no longer needed" >&2
    else
        rm -rf -- "${stage:?}"
    fi
    exit "$status"
}
trap finish EXIT
trap 'exit 129' HUP
trap 'exit 130' INT
trap 'exit 143' TERM

publish() {
    local file
    for file in "$@"; do [[ -s "$stage/new/$file" ]] || fail "$file was not written"; done
    for file in "$@"; do
        if [[ -e "$outdir/$file" || -L "$outdir/$file" ]]; then
            [[ -f "$outdir/$file" ]] || fail "$outdir/$file is not a file"
            cp -pl -- "$outdir/$file" "$stage/old/$file" 2>/dev/null || cp -p -- "$outdir/$file" "$stage/old/$file" ||
                fail "cannot back up $outdir/$file"
        fi
    done
    # For a failure below, when the logs may already be in OUTDIR.
    cat "$stage/new/$full.log" "$stage/new/$tracker.log" > "$stage/log" 2>/dev/null || [[ -n "$reuse" ]] ||
        fail "cannot write $stage/log"
    for file in "$@"; do
        publishing+=("$file")
        mv -f -- "$stage/new/$file" "$outdir/$file" || fail "cannot write $outdir/$file"
    done
    publishing=() published=1
}

# Callers must check the status: a failure inside echo "$(digest ...)" is lost
# (issue #231).
digest() {
    local sum
    sum="$(sha256sum < "$1")" && sum="${sum%% *}" && [[ "$sum" =~ ^[0-9a-f]{64}$ ]] && echo "$sum" && return
    echo "dump_cms_tracker.sh: cannot compute the sha256 checksum of $1" >&2
    return 1
}
# "<sha256> <name>" of every XML file of a directory, or listed in a record.
xml_digests() {
    local file sum
    for file in "$1"/*.xml; do
        sum="$(digest "$file")" || return 1
        echo "$sum $(basename -- "$file")"
    done | LC_ALL=C sort -k2
}
recorded_xml_digests() { awk '$1 ~ /^[0-9a-f]+$/ && length($1) == 64 && $2 ~ /\.xml$/ {print $1, $2}' "$1" | LC_ALL=C sort -k2; }

# --- Full dump -----------------------------------------------------------------
# Runs in a subshell with stdout and stderr in the log. Every step is checked
# explicitly: bash ignores "set -e" in a command followed by ||, and
# eval "$(scram ...)" succeeds when scram fails (issue #235).
generate() (
    die() { echo "dump_cms_tracker.sh: $1"; echo "dump_cms_tracker.sh: $1" >&3; exit 1; }
    set +eu
    # The runtime of a full release does not set CMSSW_FULL_RELEASE_BASE: an
    # inherited value would survive and vouch for a cmsRun of another release.
    unset CMSSW_VERSION CMSSW_BASE CMSSW_RELEASE_BASE CMSSW_FULL_RELEASE_BASE
    source "$cmsset" || die "CMSSW setup failed: cannot source $cmsset"
    export SCRAM_ARCH="$scram_arch"
    mkdir -p -- "$area" && cd -- "$area" && area="$(pwd -P)" || die "CMSSW setup failed: cannot use the area $area"
    if [[ ! -d "$release" ]]; then
        scram -a "$scram_arch" project "$release" || die "CMSSW setup failed: scram project $release"
    fi
    cd -- "$area/$release/src" || die "CMSSW setup failed: no $area/$release/src"
    runtime="$(scram runtime -sh)" || die "CMSSW setup failed: scram runtime -sh"
    [[ -n "$runtime" ]] || die "CMSSW setup failed: scram runtime -sh gave no environment"
    eval "$runtime" || die "CMSSW setup failed: the scram runtime environment"
    # An inherited environment could still provide a cmsRun of another release.
    [[ "$CMSSW_VERSION" == "$release" ]] || die "CMSSW setup failed: release '$CMSSW_VERSION' is active, not $release"
    [[ "$SCRAM_ARCH" == "$scram_arch" ]] || die "CMSSW setup failed: architecture '$SCRAM_ARCH' is active, not $scram_arch"
    [[ -n "$CMSSW_BASE" && "$(realpath -- "$CMSSW_BASE")" == "$(realpath -- "$area/$release")" ]] ||
        die "CMSSW setup failed: project area '$CMSSW_BASE' is active, not $area/$release"
    # The release itself, and for a patch release (X_patchN) the full release X.
    [[ -z "$CMSSW_RELEASE_BASE" || "$(basename -- "$CMSSW_RELEASE_BASE")" == "$release" ]] ||
        die "CMSSW setup failed: release base '$CMSSW_RELEASE_BASE' is not $release"
    [[ -z "$CMSSW_FULL_RELEASE_BASE" || "$(basename -- "$CMSSW_FULL_RELEASE_BASE")" == "${release%_patch*}" ]] ||
        die "CMSSW setup failed: full release base '$CMSSW_FULL_RELEASE_BASE' is not ${release%_patch*}"
    cmsrun="$(type -P cmsRun)" || die "CMSSW setup failed: no cmsRun"
    owner=""
    for directory in "$CMSSW_BASE" "$CMSSW_RELEASE_BASE" "$CMSSW_FULL_RELEASE_BASE"; do
        [[ -n "$directory" && "$cmsrun" == "$directory/bin/$scram_arch/"* ]] && owner="$directory"
    done
    [[ -n "$owner" ]] || die "CMSSW setup failed: $cmsrun is not from $release"

    xml_copy=""
    if [[ -n "$tracker_xml" ]]; then
        # A new directory per run: nothing that exists is removed or
        # overwritten, whatever DIR points to (issue #249).
        mkdir -p COCOA/TkLayoutExport && xml_copy="$(mktemp -d "COCOA/TkLayoutExport/$tag.XXXXXX")" ||
            die "cannot stage the tracker XML in $PWD/COCOA/TkLayoutExport"
        xml_copy_path="$PWD/$xml_copy"
        trap 'rm -rf -- "${xml_copy_path:?}"' EXIT
        cp -- "$tracker_xml"/*.xml "$xml_copy/" || die "cannot copy the tracker XML of $tracker_xml"
        xml_digests "$xml_copy" > "$stage/xml" && xml_digests "$tracker_xml" > "$stage/xml_input" ||
            die "cannot compute the checksums of the tracker XML"
        cmp "$stage/xml" "$stage/xml_input" || die "the copied tracker XML differs from $tracker_xml"
    fi
    cd -- "$stage" || die "cannot use $stage"
    "$cmsrun" "$cocoa_util/cmssw/dump_gdml_cfg.py" scenario="$scenario" output="$stage/new/$full.gdml" dd4hep="$dd4hep" \
        ${era:+era="$era"} ${xml_copy:+trackerxml="$xml_copy"} || die "cmsRun failed"
    [[ -s "$stage/new/$full.gdml" ]] || die "cmsRun wrote no geometry"
)

if [[ -z "$reuse" ]]; then
    area="${CMSSW_AREA:-$outdir/cmssw}"
    generate 3>&2 > "$stage/new/$full.log" 2>&1 || exit 1
    full_sum="$(digest "$stage/new/$full.gdml")" || exit 1
    generation="$stage/new/$full.provenance.txt"
    {
        echo "scenario:  $scenario (Configuration.Geometry.Geometry$([[ $dd4hep == 1 ]] && echo DD4hep)Extended${scenario}Reco_cff)"
        echo "era:       ${era:-none}"
        echo "release:   $release ($scram_arch)"
        echo "dump:      cmsRun COCOA/util/cmssw/dump_gdml_cfg.py scenario=$scenario dd4hep=$dd4hep${era:+ era=$era}${tracker_xml:+ trackerxml=<copy of the tkLayout export>}"
        echo "$full_sum  $full.gdml"
        if [[ -n "$tracker_xml" ]]; then
            echo "tracker from tkLayout export $tracker_xml:"
            grep -h -m1 "tkLayout revision" "$tracker_xml/tracker.xml" | sed 's/^ */  /' || true
            for cfg in "$tracker_xml"/*.cfg; do [[ ! -f "$cfg" ]] || echo "  layout with includes: $(basename -- "$cfg")"; done
            sed 's/^\([0-9a-f]*\) /  \1  /' "$stage/xml"
        fi
    } > "$generation"
    generation_file="$full.provenance.txt"
else
    ln -s -- "$outdir/$full.gdml" "$stage/new/$full.gdml"
    full_sum="$(digest "$outdir/$full.gdml")" || exit 1
    # cms_<SCENARIO>.provenance.txt: written by earlier versions of this script,
    # which replaced it on every --reuse-dump with the then current release and
    # XML files (issue #231). Such a record says nothing about the dump.
    generation=""
    generation_file="$full.provenance.txt"
    if [[ -e "$outdir/$generation_file" || -L "$outdir/$generation_file" ]]; then
        generation="$outdir/$generation_file"
    else
        generation_file="$base.provenance.txt"
        if [[ -e "$outdir/$generation_file" || -L "$outdir/$generation_file" ]] &&
           ! grep -q "(existing dump reused)" "$outdir/$generation_file"; then generation="$outdir/$generation_file"; fi
    fi
    if [[ -n "$generation" ]]; then
        # A record that does not identify the dump is an error, not "no record".
        recorded="$(awk -v name="$full.gdml" '$NF == name {print (NF == 2 ? $1 : "")}' "$generation")" || recorded=""
        [[ "$recorded" =~ ^[0-9a-f]{64}$ ]] && grep -q "^scenario: *[^ ]" "$generation" && grep -q "^release: *[^ ]" "$generation" ||
            fail "--reuse-dump: the generation record $outdir/$generation_file is damaged (it needs scenario, release and one checksum of $full.gdml)"
        [[ "$recorded" == "$full_sum" ]] ||
            fail "--reuse-dump: $full.gdml (sha256 $full_sum) is not the dump described by $generation_file ($recorded)"
        recorded="$(awk '$1 == "scenario:" {print $2; exit}' "$generation")"
        [[ "$recorded" == "$scenario" ]] || fail "--reuse-dump: $full.gdml is scenario '$recorded' according to $generation_file, not $scenario"
        if [[ -n "$tracker_xml" ]]; then
            xml_digests "$tracker_xml" > "$stage/xml_input" || exit 1
            recorded_xml_digests "$generation" > "$stage/xml"
            diff "$stage/xml" "$stage/xml_input" > "$stage/xml_diff" || {
                sed 's/^/  /' "$stage/xml_diff" >&2
                fail "--reuse-dump: the XML files in $tracker_xml are not the ones $full.gdml was made from ($generation_file; < recorded, > supplied)"
            }
        fi
    fi
fi

# --- Tracker -------------------------------------------------------------------
args=()
for volume in $keep; do args+=(--keep "$volume"); done
if [[ -n "$timing" ]]; then
    if [[ -n "$with_timing" ]]; then args+=(--require "$timing"); else args+=(--drop "$timing"); fi
fi
(cd -- "$stage/new" && python3 "$cocoa_util/gdml_extract.py" "$full.gdml" "$tracker.gdml" "${args[@]}") 2>&1 |
    tee "$stage/new/$tracker.log" || fail "extraction of the tracker failed"

tracker_sum="$(digest "$stage/new/$tracker.gdml")" || exit 1
{
    echo "scenario:  $scenario"
    echo "extract:   gdml_extract.py ${args[*]}"
    echo "Tracker_gdml volumes: ${keep// /, }"
    echo "$full_sum  $full.gdml"
    echo "$tracker_sum  $tracker.gdml"
    if [[ -n "$generation" ]]; then
        echo "generation of $full.gdml ($generation_file):"
        # Earlier versions kept the extraction in the same file.
        grep -Ev "^extract:|^Tracker_gdml volumes:|_tracker(_with_timing)?\.gdml$" "$generation" | sed 's/^/  /'
    else
        echo "generation of $full.gdml: unknown (no generation record);"
        echo "  release${tracker_xml:+, tkLayout XML} and scenario not verified"
    fi
} > "$stage/new/$tracker.provenance.txt"

files=("$tracker.gdml" "$tracker.log" "$tracker.provenance.txt")
[[ -n "$reuse" ]] || files=("$full.gdml" "$full.log" "$full.provenance.txt" "${files[@]}")
publish "${files[@]}"
cat "$outdir/$tracker.provenance.txt"

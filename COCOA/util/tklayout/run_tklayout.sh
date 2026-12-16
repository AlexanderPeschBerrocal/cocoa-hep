#!/usr/bin/env bash
# Run tkLayout on a layout configuration and keep the report in OUTDIR
# (issue #138, docs/tklayout.md).
#
#   run_tklayout.sh LAYOUT.cfg OUTDIR [tklayout options ...]
#
# e.g. run_tklayout.sh ~/tkLayout/geometries/CMS_Phase2/OT800_IT702.cfg \
#          /net/data_cms3a-1/$USER/tklayout -m -r --xml
#
# tkLayout reads its directories from a configuration file (normally
# ~/.tkgeometryrc, here a generated one passed with TKGEOMETRYRC, so that the
# home directory is not touched):
#   OUTDIR/www/layouts/<name>/      HTML report, plots (.png/.pdf/.root), CSVs
#   OUTDIR/tkgeometry/xml/<name>/   CMSSW XML export (--xml)
#   OUTDIR/<name>.log               program output
# <name> is the layout file name without .cfg, or the --html-dir value.
#
# The report has about 1000 files; writing them to NFS takes minutes. With
# TKLAYOUT_WORK set to a directory on a local disk, the report is written there
# and copied to OUTDIR afterwards (e.g. 40 s instead of 4 min on lx3bgpu2).
#
# Environment: TKLAYOUT_DIR (tkLayout source and build, default ~/tkLayout;
# build it with `source setup_el9.sh && make -j 16`), TKLAYOUT_SETUP (script
# that sets up the environment tkLayout was built with, default
# TKLAYOUT_DIR/setup_el9.sh), TKLAYOUT_WORK (optional local work directory).
# Needs /cvmfs/sft.cern.ch.
set -euo pipefail

usage="usage: run_tklayout.sh LAYOUT.cfg OUTDIR [tklayout options ...]"
cfg="${1:?$usage}"
outdir="${2:?$usage}"
shift 2

tklayout_dir="${TKLAYOUT_DIR:-$HOME/tkLayout}"
binary="$tklayout_dir/bin/tklayout"
[[ -x "$binary" ]] || { echo "no tkLayout build at $binary (set TKLAYOUT_DIR)" >&2; exit 1; }
[[ -f "$cfg" ]] || { echo "no layout file $cfg" >&2; exit 1; }

name="$(basename "$cfg" .cfg)"
args=("$@")
for ((i = 0; i < ${#args[@]}; ++i)); do
    case "${args[i]}" in
        --html-dir) name="${args[i + 1]:?--html-dir needs a value}" ;;
        --html-dir=*) name="${args[i]#--html-dir=}" ;;
    esac
done

mkdir -p "$outdir"
outdir="$(realpath "$outdir")"
workdir="$(realpath -m "${TKLAYOUT_WORK:-$outdir}")"
mkdir -p "$workdir/www/layouts/style" "$outdir/tkgeometry/xml"
cp -R "$tklayout_dir/style/." "$workdir/www/layouts/style/"
# tkLayout reads @include-std files and material tables from
# <standard directory>/config and the CMSSW XML templates from
# <standard directory>/xml (make install copies both there). config is linked
# to the source tree, so that edited includes are used without reinstalling.
# tkLayout creates missing directories itself, so an empty one is replaced.
[[ -d "$outdir/tkgeometry/config" && ! -L "$outdir/tkgeometry/config" ]] && rmdir "$outdir/tkgeometry/config" 2> /dev/null || true
if [[ -e "$outdir/tkgeometry/config" && ! -L "$outdir/tkgeometry/config" ]]; then
    echo "note: using the existing $outdir/tkgeometry/config, not $tklayout_dir/config" >&2
else
    ln -sfn "$tklayout_dir/config" "$outdir/tkgeometry/config"
fi
find "$tklayout_dir/xml" -maxdepth 1 -type f -name '*.xml' -exec cp {} "$outdir/tkgeometry/xml/" \;

# No trailing newline: tkLayout reports an empty last line as an error.
rc="$workdir/tkgeometryrc"
printf '%s\n%s\n%s\n%s\n%s\n%s' \
    "TKG_BINDIRECTORY=\"$tklayout_dir/bin\"" \
    "TKG_LAYOUTDIRECTORY=\"$workdir/www/layouts\"" \
    "TKG_STANDARDDIRECTORY=\"$outdir/tkgeometry\"" \
    'TKG_MOMENTA="1.00, 10.00, 100.00"' \
    'TKG_TRIGGERMOMENTA="1.00, 2.00, 5.00, 10.00"' \
    'TKG_THRESHOLD_PROB="0.01, 0.50, 0.90, 0.95"' > "$rc"

set +u
# shellcheck disable=SC1091
source "${TKLAYOUT_SETUP:-$tklayout_dir/setup_el9.sh}" > /dev/null
set -u

log="$outdir/$name.log"
echo "tkLayout $(git -C "$tklayout_dir" describe --always --dirty 2> /dev/null || echo unknown) on $cfg" | tee "$log"
echo "options: $*" | tee -a "$log"
start=$SECONDS
# Includes in the layout files are relative to the layout's directory.
(cd "$(dirname "$cfg")" && TKGEOMETRYRC="$rc" "$binary" "$(basename "$cfg")" "$@") >> "$log" 2>&1 || {
    echo "tkLayout failed, see $log" >&2
    exit 1
}
echo "tkLayout finished in $((SECONDS - start)) s" | tee -a "$log"

if [[ "$workdir" != "$outdir" ]]; then
    mkdir -p "$outdir/www/layouts/style"
    rm -rf "${outdir:?}/www/layouts/$name"
    cp -R "$workdir/www/layouts/$name" "$outdir/www/layouts/"
    cp -R "$workdir/www/layouts/style/." "$outdir/www/layouts/style/"
    rm -rf "${workdir:?}/www/layouts/$name"
fi
echo "report: $outdir/www/layouts/$name/index.html"
[[ -d "$outdir/tkgeometry/xml/$name" ]] && echo "CMSSW XML: $outdir/tkgeometry/xml/$name"
exit 0

# tkLayout: building and running it locally

[tkLayout](https://github.com/tkLayout/tkLayout) is the CMS tool for designing
tracker layouts (G. Bianchi, JINST 9 (2014) C03054; documentation at
https://tklayout.web.cern.ch). It builds a tracker from text configuration
files, adds module, service and support material, and writes an HTML report with
material budgets and analytical track resolutions, plus an XML export for
CMSSW. This page covers building it, running it on the CMS Phase-2 layouts it
ships, and which of its outputs other programs can read (issue #138). Using
these outputs in COCOA is the subject of #139–#143 (overview #144).

tkLayout is GPL-3 licensed and is not part of this repository: clone and build
it separately. The helpers in `util/tklayout/` only run it and read its output.

## Build

On EL9 with `/cvmfs/sft.cern.ch` (tested on lx3bgpu2 with tkLayout `551e6d1c`
of 2026-12-15):

```bash
git clone https://github.com/tkLayout/tkLayout.git ~/tkLayout   # 74 MB
cd ~/tkLayout
source setup_el9.sh        # LCG_105a, x86_64-el9-gcc13-opt: ROOT 6.30, Boost, gcc 13
make -j 16                 # about 1.5 min; writes bin/tklayout
```

LCG_109 (ROOT 6.38, gcc 13) works as well. Source
`/cvmfs/sft.cern.ch/lcg/views/LCG_109/x86_64-el9-gcc13-opt/setup.sh` and set
`BOOST_LIB` to that view's `lib` directory, as `setup_el9.sh` does for
LCG_105a. For `OT800_IT711` with
`-m -r -N 2000 --xml`, both builds give identical CSVs and material profiles,
and the CMSSW XML differs only in its generation date. Run a build with the
environment it was built with: put the setup lines in a script and pass it to
`run_tklayout.sh` as `TKLAYOUT_SETUP`.

`make install` is not needed with `util/tklayout/run_tklayout.sh` (see below).
Without the script, `make install` asks for three directories and writes them
to `~/.tkgeometryrc` (or to the file named by `$TKGEOMETRYRC`):

| Setting | Content |
|---|---|
| `TKG_BINDIRECTORY` | where `make install` copies `bin/tklayout` |
| `TKG_LAYOUTDIRECTORY` | HTML reports, one directory per layout |
| `TKG_STANDARDDIRECTORY` | `config/` (material tables and `@include-std` files) and `xml/` (CMSSW XML templates) copied from the source tree, and the XML export in `xml/<layout>/` |

Two gotchas:
- Because `make install` copies `config/`, an edited `@include-std` file is
  only used after another `make install`.
- tkLayout reports an empty last line in the configuration file as an error;
  it still reads the file correctly.

## Run

```bash
export TKLAYOUT_WORK=/user/$USER/tklayout/work      # local disk, optional
COCOA/util/tklayout/run_tklayout.sh ~/tkLayout/geometries/CMS_Phase2/OT800_IT711.cfg \
    /net/data_cms3a-1/$USER/tklayout/runs -m -r -N 2000 --xml
```

The script:
- writes its own tkLayout configuration (no `~/.tkgeometryrc` needed);
- links `<OUTDIR>/tkgeometry/config` to the source tree, so that edited
  includes are used at once;
- runs tkLayout in the layout's directory (includes are relative to it);
- writes the log to `<OUTDIR>/<layout>.log`;
- sources `TKLAYOUT_SETUP` (default `$TKLAYOUT_DIR/setup_el9.sh`) for the
  environment; `TKLAYOUT_DIR` is the tkLayout build (default `~/tkLayout`);
- with `TKLAYOUT_WORK` set, writes the report on that disk and copies it to
  `<OUTDIR>/www/layouts/<layout>/` afterwards.

The report has about 1000 files. Writing them directly to NFS took 3.5 of the
4 minutes of a run; on local disk the whole run takes under a minute.

Useful options (`tklayout --help` lists all):

| Option | Effect |
|---|---|
| `-m` | material budget and weights |
| `-r` | analytical track resolutions (pT, d0, z0, φ, cot θ versus η at 1, 10 and 100 GeV; with and without multiple scattering) |
| `-N 2000` | tracks for the material scan. The default of 100 tracks over 0 < η < 4 gives about one track per η bin, hence spiky profiles; 2000 costs no noticeable time |
| `--xml` | CMSSW XML export to `<OUTDIR>/tkgeometry/xml/<layout>/` |
| `--dump-json` | `tracker.json` with module positions (no orientation or material) |
| `--html-dir NAME` | report directory name (default: layout file name) |
| `-a` | all analyses (adds cabling, bandwidth, trigger and power, slower) |

The report opens in a browser from the file system
(`<OUTDIR>/www/layouts/<layout>/index.html`); no web server is needed.

## Which shipped layout is which CMS tracker

`geometries/CMS_Phase2/` has 106 layouts, named `OT<outer version>_IT<inner
version>.cfg`. The CMSSW XML files record the tkLayout layout they were made
from. In CMSSW_16_1_4:
- **T35** (baseline, D121) and **T39** (D114, same material, larger pixels in
  the topology) take the inner tracker from `OT800_IT711` (exported
  2024-01-11).
- Their outer tracker comes from `OT800_IT615` (exported 2021-02-08).

The closest shipped layout is therefore **`OT800_IT711.cfg`**. The CMSSW
README's "Inner Tracker v7.0.2" for T35 corresponds to `OT800_IT702.cfg`.
The two have the same outer tracker. Their inner trackers differ by less than
0.01 X0 when averaged over ±0.05 in η, and by up to 0.06 X0 in single narrow
bins.

## Results for `OT800_IT711` (2000 material tracks)

x/X0 at |η| ± 0.05 (`util/tklayout/tklayout_material.py`):

| \|η\| | 0.1 | 0.5 | 1.0 | 1.3 | 1.6 | 2.0 | 2.4 | 2.8 |
|---|---|---|---|---|---|---|---|---|
| outer tracker, full volume | 0.264 | 0.305 | 0.451 | 0.545 | 0.517 | 0.360 | 0.264 | 0.051 |
| inner tracker, full volume | 0.094 | 0.114 | 0.149 | 0.253 | 0.245 | 0.339 | 0.709 | 0.879 |
| sum | 0.358 | 0.419 | 0.600 | 0.798 | 0.762 | 0.699 | 0.973 | 0.930 |
| CMSSW Run4D121 (T35) in COCOA, geantino scan ([gdml_tracker.md](gdml_tracker.md)) | 0.367 | 0.417 | 0.600 | 0.811 | 0.778 | 0.726 | 1.039 | 0.965 |

The two agree within 4 % up to |η| = 2 and within 7 % beyond. This is a first
look; the comparison is open:
- whether "full volume" and COCOA's tracker region cover the same services;
- the beam pipe, which tkLayout counts only in its "tracking volume" total;
- the outer tracker in CMSSW comes from a 2021 export.

These belong to #140.

The run took 64 s with `-m -r -N 2000 --xml`. The report is 53 MB, the XML
export 7.5 MB.

## Outputs that programs can read

In `www/layouts/<layout>/`:

| File | Content | Use |
|---|---|---|
| `fullLayoutMatOverviewTrackingVolume000.root` | x/X0 and λ/λ_I versus η (0–4; 100 bins with the default `-N`, 300 with `-N 2000`), whole tracker in the tracking volume | #140 |
| `Total MB (Tracking volume)000/001.root`, `Total MB (Full volume)000/001.root` | the same for the outer (000) and inner (001) tracker, inside the tracking volume or including services outside it; per subdetector and per category (modules, supports and cooling, cabling) in `… MB in <subdetector> …root` | #140, #143 |
| `matMapR000.root`, `matMapI000.root` | 2D maps (r, z) of x/X0 and λ/λ_I | #140, #143 |
| `allVolumesMaterials_Outer.csv`, `allVolumesMaterials_Pixels.csv` | every service and support volume as a ring (z1, z2, r1, r2) with its X0 and λ_I fraction, mass per element or mixture, subdetector and category (345k and 61k lines) | #142, #143 |
| `modulesMaterials_Outer.csv`, `modulesMaterials_Pixels.csv` | material per module type (per subdetector, layer or disk, ring) by component and element | #142, #143 |
| `allCoordinates*.csv`, `DetId_modules_list.csv`, `DetId_sensors_list.csv`, `barrel*/endcapCoordinates*.csv` | every module and sensor: DetId, centre, tilt, skew and yaw angles, corner positions | #142 |
| `chemical_elements.csv`, `chemical_compounds.csv`, `chemical_mixtures.csv` | material tables (density, X0, λ_I, composition) | #142 |
| `ptres_*`, `dxyres_*`, `dzres_*`, `phires_*`, `cotThetares_*` `.root` | resolution profiles versus η for 1, 10 and 100 GeV; `tracker`, `pixel` and `trigger` variants; with (`MS`) and without (`noMS`) multiple scattering; at constant pT (`_Pt`) or p (`_P`) | #141 |
| `tracker.json` (`--dump-json`) | module positions | — |

Every plot is a ROOT `TCanvas` (and also `.png` and `.pdf`). The histograms are
inside the canvas pads. `tklayout_material.py` finds them by name, because the
file numbering (`000`, `001`) depends on the options.

In `tkgeometry/xml/<layout>/` (`--xml`):
- `tracker.xml`, `pixel.xml`, `pixbar.xml`, `pixfwd.xml`, `otst.xml` and
  `*StructureTopology.xml`, `*sens.xml`, `*ProdCuts.xml`,
  `trackerRecoMaterial.xml`: the CMSSW (DDD) geometry files that replace the
  ones in `Geometry/TrackerCommonData/data/PhaseII/<version>/` for #139.
- `<layout>_<date>.cfg`: the layout with all includes resolved, for
  provenance.

Not usable for COCOA as is: tkLayout's ROOT `TGeo` geometry (`Vizard`), which
is a simplified picture of the layout.

## Reading the material

```bash
source ~/tkLayout/setup_el9.sh       # PyROOT
python3 COCOA/util/tklayout/tklayout_material.py <OUTDIR>/www/layouts/OT800_IT711 \
    [--eta 0.1 0.5 1.0 ...] [--window 0.05] [--csv material.csv]
```

The script prints x/X0 and λ/λ_I for:
- the whole tracker in the tracking volume;
- the outer and inner tracker, each in the tracking volume and in the full
  volume.

With `--csv` it writes every η bin.

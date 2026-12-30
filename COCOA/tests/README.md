# HepMC conversion regressions

## Geometry, output and viewer regressions

With the same dependencies as the executable (plus uproot, awkward and numpy).
The suites read ROOT files with uproot's `MultithreadedFileSource`, as
`util/validate_output.py` does: the default source can stall in LCG_109
(issue #259).

```bash
python COCOA/tests/test_geometry_output.py /path/to/build/COCOA
python COCOA/tests/test_truth_record.py /path/to/build/COCOA
python COCOA/tests/test_electron_gun.py /path/to/build/COCOA
python COCOA/tests/test_config_validation.py /path/to/build/COCOA
python COCOA/tests/test_run_failures.py /path/to/build/COCOA
python COCOA/tests/test_output_tools.py /path/to/build/COCOA
python COCOA/tests/test_transport_limits.py /path/to/build/COCOA
python COCOA/tests/test_calorimeter_options.py /path/to/build/COCOA
python COCOA/tests/test_truth_graph.py /path/to/build/COCOA
python COCOA/tests/test_dalitz_recipe.py /path/to/build/COCOA
python COCOA/tests/test_geantino_scan.py /path/to/build/COCOA
python COCOA/tests/test_tracker_backing.py /path/to/build/COCOA
python COCOA/tests/test_fiducial_cuts.py /path/to/build/COCOA
python COCOA/tests/test_service_shift.py /path/to/build/COCOA
python COCOA/tests/test_gdml_tracker.py /path/to/build/COCOA
python COCOA/tests/test_random_seed.py /path/to/build/COCOA
python COCOA/tests/test_primary_deposits.py /path/to/build/COCOA
python COCOA/tests/test_tracker_material.py /path/to/build/COCOA
python COCOA/tests/test_shard_merge.py /path/to/build/COCOA
python COCOA/tests/test_topo_noise.py /path/to/build/COCOA
python COCOA/tests/test_geometry_fingerprint.py /path/to/build/COCOA
python COCOA/tests/test_input_checks.py /path/to/build/COCOA
python COCOA/tests/test_output_buffers.py /path/to/build/COCOA
python COCOA/tests/test_cells_tracks.py /path/to/build/COCOA
python COCOA/tests/test_track_perigee.py /path/to/build/COCOA
python COCOA/tests/test_generator_input.py /path/to/build/COCOA
python COCOA/tests/test_tracker_layout.py /path/to/build/COCOA
python COCOA/tests/test_gdml_extract.py
python COCOA/tests/test_cms_dump_script.py
python COCOA/tests/test_gdml_viewers.py
python COCOA/tests/test_tklayout_material.py
python COCOA/tests/test_cmake_package_paths.py
```

The configuration suite (a few seconds) checks that unknown keys at any level,
a section that is not an object, invalid JSON and values of the wrong type (an
object or string for a number, a string for true/false, a wrong list element, a
negative pixel count, a fraction for an integer; issue #179) stop the run with
exit status 1 and a message naming the file and the key, that every shipped
`config/*.json` passes the key and type checks, and that
`RunInfo.macro_applied` records the `--seed`, `--input` and `--nEvents`
overrides while `macro_text` stays verbatim. A macro piped through
`/dev/stdin` must appear in `macro_text` byte for byte, including comments,
blank lines, a CRLF line and the lines after `/run/beamOn` (issue #180).
Nonzero numbers that are too small for a double (`1e-400`, `-1e-400`, 400
zeros before the first digit) must be rejected with their key and literal, also
in lists, inline variations and variation files, after comments or a byte-order
mark; zeros in any form and representable tiny values are read (issue #289: such
a number became 0, which switches a limit off).

The generator-input suite (about 20 seconds) runs the same cases through the
executable: late decays of unknown particles, an unknown final-state particle,
neutralinos in the final state, a carbon nucleus in the first event, photons
that start in the calorimeter and cross the tracker, photons that come back from
the calorimeter (issue #216), an orphan particle, weighted and unweighted HepMC files, Pythia with biased phase
space and the particle gun. It also merges two weighted files, checks that files
with other weight names are not merged, and checks
that the validator accepts all outputs and reports corrupted `gen_*` values
(issues #61, #112).

The calibration-table suite (about 15 seconds) runs 16 muons with track smearing
in three working directories, two with the shipped tables and one with the q/p
widths set to zero (issue #102). The recorded `calibration_*` fields and `run_key`
must be the same for the first two and differ for the third, the recorded text
and MD5 must be those of the files, `compare_outputs.py` and `merge_outputs.py`
must name the difference, and the validator must report corrupted fields.

The run-failure suite (about 15 seconds) checks that failed runs exit with
status 1 and a `COCOA: fatal error` message: an output path in a missing or
read-only or non-searchable directory, a directory as output path or a read-only output file
(all detected before the geometry is built), missing `tracking_configuration`
or `pflow_configuration` tables in the working directory, and a ROOT write
failure during the run (a file-size limit standing in for a full disk). A
geometry JSON or GDML file with such a path, or without any path, must be
rejected with the path named, also when only the overlap check runs; a dangling
link, found only by the writer, must give exit status 1 too, and existing files
must be replaced (issue #346: the GDML export aborted without naming the file). An
output name that ROOT reads as a URL (`out.root?reproducible`, `#anchor`,
`file:` prefix) is rejected before anything is written, and a read-only file of
that name keeps its content and mode (issue #181: ROOT replaced it, because
the checks tested the literal name). Environment variables and `~` in the output
name are rejected in the same way; `test_input_checks.py` covers them (issue
#268). Tracking tables that are empty,
header-only, have the wrong number of columns, a field that is not a finite
number, decreasing bin edges, or an efficiency outside [0, 1] or a negative
resolution stop the run before any event without an output file (issue #182:
an empty efficiency table gave an invalid histogram and exit 0). The same holds for
PFlow templates with a negative width, a repeated or a missing bin (issue #32). A valid run,
also with a relative output name and a CRLF table with a blank line, must still
exit with 0.

The output-tools suite (a few minutes) simulates one small sample with
every table (tracks, topo-clusters, particle flow, superclusters, jets,
conversions, nuclear interactions, truth-graph edges). It requires
`util/validate_output.py` to pass on it (the sample includes conversion-leg
tracks) and to report each deliberate corruption, applied in memory
(out-of-range indices, dropped rows, NaN or out-of-range values, a wrong seed,
a wrong leg PDG ID, `Volumes.material_idx`, particles that claim another
particle's track, issue #185, and the cases of issues #176-#178, #186-#189 and
#196: negative pT, NaN daughter momenta, wrong `node_idx`, an out-of-range
`cell_layer`, one endpoint of an edge pair missing, two positrons at one
vertex, calorimeter entries off the finite cylinder, an unscattered photon
losing energy before the calorimeter, a lost event graph, and a graph although
recording was disabled). Valid variations must pass: a triplet conversion, the
last layer, the barrel/endcap corner, a photon that returns from the
calorimeter and is absorbed in the tracker, an absent edge pair, and no graph
with recording disabled. In a merged sample the secondary photon conversion
threshold must apply to the events of its own run (#331).
Valid but inconsistent links must be reported with
event and row (issues #170, #172): a material that is not the volume's, a
conversion in a non-tracker volume, a flipped `particle_end_in_tracker`, a
nuclear subtype 14, an incoming track ID of -1 and a primary's vertex with
another track's ID. A geometry fingerprint (or its version-1 value) of 32
non-hex characters must fail. Each column the checks read is removed in turn:
the validator must name it, must not raise, and must still find an unrelated
corruption (issues #160, #296); missing track coordinates are named too. The
sample's configuration has comments, trailing commas and other forms that
COCOA's JSON reader accepts, and must be checked like plain JSON (issue #282). A
missing truth graph, and a graph or links although recording was disabled, must
fail also if the generator is undetermined; particle-gun runs and events without
particles may lack the graph (issue #283). A second sample with high granularity
must pass in `Low_Tree` and `High_Tree`, and missing `High_Tree` columns and
invalid references between the trees must be reported, also if the other tree's
row counts are missing or for another number of events (issue #311).
Two tracks of one conversion leg, a track given to a neutral particle and a
wrong `track_pdgid` must fail, a leg without a track is valid (issue #272). The
tracker flag of an end state must be checked with unknown material, and messages
must give the row in the table, also behind rows without a link (issue #293).
Every column in turn gets too few or too many rows or another nesting, and
every link column is stored as floats, also without any entry: the validator must report it, must not raise, and must still
find an unrelated corruption (issue #275). A run with superclustering must have
the `supercluster_*` table; a run without it and `High_Tree` need not (issue #314).
Each missing geometry-fingerprint field must be named by the validator and, in
both directions, by the comparator; a file from before version 2 must still
match (issue #295). An unknown version, a malformed digest, and a file that has a
`run_key` but no version fields must fail in the comparison, also against a file
from before version 2.
The transport limits in `RunInfo` must be finite, not negative, equal to the
configured value or its default, and on if they killed tracks; limits stored as
float in older files are compared in float precision (issue #289).
It requires `util/compare_outputs.py` to find the file identical to itself, to
report a missing branch, changed `Volumes`/`RunInfo` content, a duplicated or
invalid edge and a changed branch type, and to accept a new branch and a
different host. Against a synthetic schema-1 reference it must report each
negative or out-of-range link of the schema-1 mapping as a named failure
without raising, and accept a valid secondary-photon leg (issue #184).
It must report an endpoint changed while only the other one is ignored (either
side), an endpoint stored as float32, a changed edge attribute, a differing
second `RunInfo` row and unequal `RunInfo` row counts, and accept reordered
edges (also with an attribute) and both endpoints ignored (issue #159). Edge
attributes that are NaN in both files must compare equal; an attribute without
one value per edge, unusable columns of the schema-1 mapping and a primary
photon linked to a muon must be named differences, without an exception; ignored
links must not be checked (issues #275, #312). A configuration that differs only
in comments or output paths must compare equal, `true` and 1 must not, and one
that is not a JSON object must be named with its row and file (issue #312).
The four running modes other than `Standard` and `Detector_Geantino` must pass with
the columns they write. Impossible accepted tracks (wrong layer coordinates, a
perigee farther from the axis than the vertex) must be failures, unusable tracks
with placeholders must not, and tracks affected by #10 and #362 must be known
defects that do not hide another impossible track (issue #363).

The transport-limit suite (about 3 minutes) follows a 2 MeV electron produced
at the origin without longitudinal momentum, which circles in the vacuum of the
field volume and never reaches material. With the default
`Max_charged_track_length_in_field_mm` (1 km) it must be killed after just over
1 km and counted in `RunInfo`, while a 1 GeV pi+ in the same run is not
affected. With the limit set to 0 the 100000-step limit must kill it instead,
counted separately. A negative or non-numeric limit, and an explicit `null`
(issue #193: it silently selected the 1 km default), must stop the run with
status 1 before any event. With track profiling on, the kill line and the
track line of the killed looper must report the same path in the field volume,
also with the limit disabled (issue #192). The literals `1e-400` and `-1e-400`
must stop the run too (issue #289). `RunInfo` must record two limits
that differ below float precision as distinct values and a limit of 1e-50 mm
as positive (issue #194).

The calorimeter-option suite (about 2 minutes) compares a 400-geantino
material scan with one volume per calorimeter cell (default) and with
`Calorimeter_cell_volumes: false` (one volume per η ring): the X0 and λ per
layer must agree. It then
simulates a 20 GeV π+ with the default settings, with the calorimeter neutron
and time cuts, and with `Kill_particles_entering_calorimeter`. The primary's
tracker truth and calorimeter-face columns must be bit-identical, `RunInfo`
must record the settings and count the killed tracks, and with the calorimeter
kill the calorimeter tables must be empty (no noise either) and the pion must
end outside the tracker, with its calorimeter extrapolation at the entry point. Particles that start on
the inner face of the barrel ECAL and move outwards must be stopped there and
counted as starting in the calorimeter, not as entering it; a muon that starts
at the same point and moves inwards crosses the tracker and counts as entering
(issue #222). `RunInfo` must record thresholds of 1e-50, 1e40, 0.1 and 0 in
double precision, as they are applied (issue #223). A negative or non-numeric
cut and a non-boolean switch must stop the run with status 1.

The service-shift suite (about 1 minute) checks `barrel_service_dr_mm`: a
+20 mm shift of barrel layer 6 moves its carbon support and its eight cooling
pipes by exactly 20 mm and leaves the front-end boards unchanged. The carbon
displacement is computed from the support's volume (issue #220: before, the
test only required it to grow). -0.1 mm and the limit -0.2 mm are accepted and
move the support and the pipes inwards by that amount; -0.20001 mm and -10 mm
are rejected when the variation is read. With `barrel_carbon_supports` switched
off the limit is -1.5 mm: -1 mm and -1.5 mm move the pipes and pass the overlap
check, -1.50001 mm is rejected. A nonzero shift with the carbon supports and
the cooling pipes switched off moves nothing and is rejected (#220). Shifting
layers 5 and 6 in one variation moves each by its own amount, and a layer key
other than the literal "0" to "8" ("01", "+1", " 1", "1.0", "-0", "9") is
rejected, so no two keys can name the same layer (#167).

The fiducial-cuts suite (about 3 minutes) checks the cut policy: a K0L with
pT = 990 MeV decaying beyond the calorimeter inner radius into a photon pair is
passed to Geant4 with `pt_min_gev = 1` because its forward photon passes, and
the other photon is counted in `gen_n_dropped`/`gen_e_dropped`. In minimum bias
with `config_minbias.json` a large fraction of the generator particles must be
counted as dropped, with all cuts opened none. The energy sums must not depend
on the order of the particles, and a particle with inconsistent energy,
momentum and mass must stop the run also if a cut would drop it (issue #218).
With `dR_cut` set, photons just inside and exactly on the cut must be kept and
photons just outside dropped, in φ, η and across φ = π, also for a cut of 1e-10
(issue #223). Photons with a rounding-level negative mass must be simulated (issue
#349), a clearly negative mass and a 200 GeV pion with the mass of a muon must
stop the run (issue #224), and `node_m` must be the signed invariant mass (issue #225).

The tracker-backing suite (about 2 minutes) checks the paper-1 geometry of
`config_minbias.json`: no ID-support iron, and 39 backing volumes (9 barrel
layers, 30 endcap disks) of 4.25 mm G4_C in the exported GDML, with the same X0
per layer as 350 µm of iron, recorded in `RunInfo`. `config_default.json` must
keep the 350 µm iron backing and the ID-support iron. A geantino scan along the
same 2000 rays through the carbon and the iron backing must give the same
tracker X0 per |eta| bin within 2 %. Invalid `Layer_backing_*` values
(including an explicit `null`, issue #204, a thickness below 1 µm, issue #205,
and a `null` inside an array), and a 6 mm backing that pushes the detailed
services into the cable bundle, must stop the run with status 1. Each backing
key alone must change only itself; with the other key removed from the
configuration it must take its own default, 350 µm or G4_Fe, both in `RunInfo`
and in the 39 backing volumes of the exported GDML (issue #281:
`config_minbias.json` sets both keys, so the defaults were untested). 1 µm must
build, and `RunInfo` must record a
variation's material override and density scale. Without an inner detector and
with an imported GDML tracker `RunInfo` must record no backing, also when an
imported volume is named `Inner_trkPix_LV_iron` (issue #202).

The primary-deposit suite (about 1 minute) simulates 20 muons of 20 GeV at
|η| < 1 with sampling fractions 1. Each must deposit more than 1 GeV in cells
(`particle_dep_energy`, about 2 GeV for a minimum-ionising particle), mostly
as charged energy: a primary's own steps count (issue #7; before, only its
descendants' deposits did, and most muons stayed below 1 GeV).

The random-seed suite (about 1 minute) runs three neutrino-only events, so
that every written cell is electronic noise (topo-cluster seed threshold
3 sigma), with the seeds 101, 202 and 101 again. `RunInfo.root_random_seed`
must be set and follow the seed, the noise cells must differ between 101 and
202, and the two runs with 101 must give identical events (issue #31: before,
ROOT's `gRandom` was never seeded and every seed gave the same noise). The seeds
12158 and 16372, which shared a ROOT seed before issue #257, must give different
noise. The recorded ROOT seed must follow the documented mapping, which must be
one-to-one for run seeds 1 to 2³² − 1; seeds outside that range must give a
warning. The validator must reject a ROOT seed that does not belong to the run
seed, in any row, a seed or version that is not an integer, a field without a value
for every row, and a file with a `run_key` but no ROOT seed. It must accept files
with the older mapping and files from before issue #31.

The tracker-material suite (about 2 minutes) builds the detailed tracker of
`config_minbias.json` and reads the exported geometry JSON. Without coolant
(`"components": {"coolant": false}`) every cooling pipe keeps its bore, now
filled with the surrounding medium: the aluminium is unchanged and each pipe is
lighter by the coolant it held (issue #166: before, the bore was left out and
filled with aluminium, +51 % mass). The coolant must be liquid CO₂ (1.032 g/cm³,
X0 within 1 % of the PDG value), and overriding it with G4_WATER must change the
coolant volumes only. Two G4_C components with density scales
that round alike (1.06251 and 1.0625, 0.000149 and 0.0001, in both orders) must
each get their own density, and the same scale twice the same material (issue
#174: before, the second could reuse the first one's material). So must scales
within 1e-9 of each other (1.0625 and 1.0625000005, in both orders; issue #261:
before, they shared whichever material was built first). G4_Galactic scaled by
2 is accepted as one material for both components; G4_Galactic x0.5 and G4_C
x1e-30 fall below Geant4's minimum density of 1e-25 g/cm3 and must stop the run
with a message naming the component, material and minimum (#261: before,
Geant4 raised the density with a warning and a duplicate material was built).

The shard-merge suite (about 1 minute, needs `hadd`) simulates four photon
events from one HepMC file as one job and as shards (`first_event` 0 and 2) with
the same seed, a rerun of the first shard, and a shard with another tracker
density (issue #124). `run_key` must be equal in `RunInfo` and every event,
equal for the rerun (with another `Output_file_path`) and different for every
other job. `util/merge_outputs.py` must merge the two shards into the events of
the single job with `Materials` and `Volumes` once, and the result must
validate. Merging the other geometry, the rerun or the same file twice must be
rejected, and `util/validate_output.py` must reject the `hadd` of the two
shards (tables repeated) and of a shard with the other geometry. The merger
must also reject the first `hadd` as its only input and a file with fewer
`High_Tree` than `Low_Tree` entries, and name a missing geometry-fingerprint
field, and one that is invalid or differs in the second row of an input
(issue #295), and files with different `RunInfo` fields or field types (issue #257). Two shards with truth graph recording
on and off must merge and validate in either order (#331). Two jobs that stage
different events as `input.hmc` in their own directory must have different
`run_key` and merge, and a rerun of either must be rejected, also if its file has
more events, or text after the listing, behind those the job reads. `hepmc_events_md5` must be the MD5 of the
records read, and empty for a named pipe and a particle gun (issue #365).

The topo-noise suite (about 1 minute) simulates 30 events with four 10 GeV
photons each. Cells without any deposit in clusters around a shower hold only
noise; they must average 0σ with about half negative, and every cluster must
have a positive seed (issue #28: before, only cells with E/σ > 0 passed the
neighbour and perimeter thresholds, +0.8σ on average and none negative).
Clusters of pure noise are reported but not used, because they survive only
with a positive net energy; a synthetic event with a charged and a
neutral-only shower checks that both are selected and that a pure-noise
cluster does not change the statistic (issue #279: they were included, about
+0.37σ per cell).

The geometry-fingerprint suite (about 1 minute) imports a GDML tracker with
a box minus a box (G4SubtractionSolid) and a tetrahedral G4TessellatedSolid.
`RunInfo.geometry_fingerprint` (version 2) must be the same for the same
geometry and change when the cut moves by 0.1 µm or 1 µm or a mesh vertex by
0.1 µm; `geometry_fingerprint_v1` must reproduce the old algorithm, which
missed the 0.1 µm changes (issue #171).

The GDML-extraction suite (a second, standard library only) checks
`util/gdml_extract.py` on `fixtures/synthetic_tracker.gdml`: kept volumes keep
their contents and mothers, everything else (including unused solids and
materials) is dropped, every reference in the output is defined, `--drop`
removes a volume and what only it used, `--require` rejects a volume that is not
inside a kept one, the output is deterministic with a
valid provenance comment, and unknown, ambiguous or kept-and-dropped volumes
are rejected.

The CMS-dump suite (10 seconds, bash and the standard library, no CMSSW) runs
`util/cmssw/dump_cms_tracker.sh` with a stand-in for the CMS setup script and
`cmsRun`. The `--tracker-xml` directory must survive in every position relative
to the staging area, and failed, interrupted or incompletely published runs must
leave the earlier files byte for byte, or keep the staging directory with them if
they cannot be put back (issue #249). `--reuse-dump` must keep the
generation log and record and refuse a damaged record and a dump or XML that does
not match it, a failed checksum must stop the run before publication (issue
#231), a failed CMSSW setup or an inherited release path must not reach `cmsRun`
(issue #235), and only
documented scenarios and valid `--with-timing` requests are accepted (issue #236).

`util/geomodel/compare_gmgeantino.py` is not a suite but a cross-check with an
external program: it compares COCOA's scan of two small GDML files with GeoModel's
`gmgeantino` and with the expected path length
([docs/gmgeantino.md](../docs/gmgeantino.md), issue #325; half a minute). Without
`--gmgeantino` it needs only COCOA.

The tkLayout-material suite (a few seconds, needs PyROOT and numpy) checks
`util/tklayout/trace_regions.py` and `compare_material.py`
([docs/tklayout.md](../docs/tklayout.md), issue #140) on a synthetic tracker
GDML written by the test with the naming of tkLayout geometries exported from
CMSSW. Traced in the transverse plane, every x/X0 must equal a thickness over
the radiation length given in a synthetic `Materials` tree (not TGeo's), per
group (beam pipe, inner and outer tracker, tracker-level support), kind
(module, service, air) and tkLayout tracking-volume location. An outer module
whose sensor covers half of φ must start the outer tracking volume only for
rays through its sensor; with `--hit module` for every ray. Volumes outside
`Tracker` and the beam pipe must not be counted, the command line must write
the documented columns, and `compare_material.py` must form the matched
quantities.

The GDML-tracker suite (about 1.5 minutes, needs PyROOT) imports
`fixtures/synthetic_tracker.gdml`, a small GDML file with a lead shell inside a mother rotated by 180° about x and placed twice,
and a lead slab inside a mother rotated by 90° about z, and imports them with
`Tracker_gdml`. The tracker X0 of 2000 geantinos must agree with a TGeo ray
trace of the input file, both shell copies and the slab (at y = −600 mm) must
be hit, the imported names must carry the prefix and no pointer suffix (the
fingerprint must not change when every address in the file changes, including
an address inside a DD4hep-style solid name), COCOA
must build none of its tracker volumes, and `RunInfo` must record the file, its
MD5, the volumes and the prefix. With `Check_Geometry_overlap` the internal
check must find two overlapping boxes, and `RunInfo` must record the numbers of
checked and overlapping placements, which the validator compares with the configuration (issue #341).
Materials, an element, solids and volumes of the file whose names are those of
NIST or COCOA objects must keep the properties given in the file (Materials tree and X0 of a geantino
through the shell), while a NIST material that the file only refers to must be
shared with COCOA. Unresolved material, element, solid, volume and world
references, a truncated file, references to materials, elements and isotopes defined further
down, and entries that differ in properties but only in the `0x...` suffix of
their names (in both orders) must stop the run with status 1 and name the file (issue #233). A missing file, an empty volume list, an
unknown, ambiguous or world volume, an invalid prefix, a volume sticking out of
the tracker volume, and the keys of COCOA's tracker or a geometry variation
must stop the run with status 1. Imported names that look like COCOA's calorimeter cells or iron gap
(prefix `E` on a volume `CAL1_1_shell`, prefix `ABCironGap_`) must give
identical events and an identical geantino scan (issue #161); `run_key`, which
identifies the run's inputs, is left out of the event comparison. If
`geometry_examples/cmssw_CMSSW_16_1_4/cms_2018_tracker.gdml` exists
([docs/gdml_tracker.md](../docs/gdml_tracker.md)), the CMS scan config must
reproduce the CMS tracker X/X0 at six |η| values within 5 % and agree with
a ray trace of the exported GDML; otherwise that part is skipped. The
configuration suite accepts the CMS configs without the file if the only error
is the missing file.

The geantino-scan suite (about 2 minutes, needs PyROOT) runs both shipped
scan configs with 300 geantinos at random eta and phi. Each scan config must
build the same geometry (`RunInfo.geometry_fingerprint`) as its physics config,
the directions must cover the requested ranges, and X0 and lambda per scan layer
must agree with an independent TGeo ray trace through the exported GDML along
the recorded direction (a label shifted by 0.001 in eta fails this). Invalid
`/generator/geantino/eta|phi` ranges must stop the run with status 1, also with
a unit, a third value or text after the bounds (issue #199); an inline comment
is allowed. 100 rays within 4e-8 of eta = 1.5 must be stored with distinct
directions (double, issue #198), the calorimeter material must switch once
along them, and the two rays at the switch must replay from their stored
direction. A fixed ray must keep its X0 and lambda per layer with
`Calorimeter_time_cut_ns` or `Kill_particles_entering_calorimeter` set (issue
#200). `util/validate_output.py` must pass on both scans, accept a ray
without material, and report each missing column, invalid directions, a wrong
number of layers and negative or non-finite lengths (issue #363).

The truth-graph suite (about 2 minutes) writes p p -> pi+ pi0 K0S with
pi0 -> gamma gamma and a displaced K0S -> pi+ pi- twice: with the beams as
incoming particles without a production vertex, and with the beams leaving a
vertex at a smeared collision point, as Pythia writes them with beam spot, and
a third time with two status-2 protons entering that beam vertex (generator
history upstream of the beams). All three must give the same graph (beams as
roots, 9 nodes, 10 edges, no edge ending at a beam; issue #197), with a node for
every `particle_*` row and NaN `node_eta` for the beams. If a zero-flight photon
also leads from the status-2 protons around the beams to the collision, the
protons are two further roots with edges to its three products (issue #301: they
had none). The same must hold if a selected particle lies between a proton and
the beams, where ancestry must not be followed through a beam. The validator must reject an edge into a beam of status 4, into one of
status 2, and into a parentless particle with a production vertex, the last only
with `node_is_root`. A photon without
parents must be a node without edges. With `Save_truth_particle_graph` false
the `node_*` branches must be empty, `particle_truth_node_idx` -1 and the
`particle_*` rows unchanged.

The Dalitz-recipe suite (about 5 seconds) runs the `dalitz_candidates` code
block from `docs/output_schema.md` ("Common selections") on six hand-written
events with π⁰ decays (issue #217). A single Dalitz decay, one with the photon
outside the acceptance and two π⁰ with a Dalitz decay each must give one
candidate per decay, whose `particle_*` rows are the e⁺ and e⁻ of that decay. A
double Dalitz decay π⁰ → e⁺e⁻e⁺e⁻, with its leptons in two different orders,
must give no candidate and list the π⁰ as skipped. π⁰ → γγ must give neither.

The truth-record suite (about 3 minutes) shoots 10 GeV photons, protons and electrons
from hand-written HepMC events through the detailed tracker without the
ID-support iron. It checks that conversion legs leaving through the
|η| > `Max_eta_of_endcap_region` opening are not flagged as reaching the
calorimeter while endcap legs are, that no nuclear vertex without daughters is
recorded, that primary 10 GeV electrons inside the calorimeter acceptance reach
it with 0 < `particle_calo_e` <= `particle_e` while those beyond it do not, and
that `util/validate_output.py` passes (including the leg-link and
calorimeter-acceptance invariants).

The electron-gun suite (about 2 minutes, 16 jobs in parallel) runs
`macro/Pythia8/Electron_isotropic.in` in the geometry of `config_minbias.json`
(issue #345). In five |η| bins the mean `particle_calo_e / particle_e` of 4000
electrons must agree with the mean of exp(−X/X₀) of a geantino scan within 2 %
plus three times the statistical uncertainty. `particle_calo_px/py/pz` must be
on the mass shell, keep the direction of unscattered photons and follow the
bending of 10 GeV muons in the field volume. The validator must accept particles
parallel to the beam axis (pT = 0, η = ∞) and massless leptons, and reject a
scaled, reversed or zero momentum and a negative, zero or non-finite energy at
the calorimeter face, also for the electron with the largest energy loss.
Positrons requested at positive η
must all start there (issue #113). The unit tests `hepmc_pythia_eta_range` and
`hepmc_pythia_species_modes` check the gun for nine species and in three running
modes, including the explicit π⁺ π⁰ pair (`QuarkGluon 211111`).

The runtime suite retains logs and ROOT/JSON/GDML outputs in a printed scratch
directory. It checks B0–B4 and the no-services example, exact density scaling,
the rail plates of the pixel support tube (size, carbon, y = ±295 mm, moved with
the tube in B2 and B3),
B4's scaling volume by volume (every inner-detector volume ×1.10 except the beam
pipe and the silicon sensors) and its rejection without the detailed tracker,
geometry fingerprints and variation metadata, the endcap silicon in the exported
GDML (every placed disk G4_Si, 150 µm pixel and 320 µm strip, one disk at each
position declared in `DetectorGeometryDefinitions.hh` on each side, a backing
behind each with a positive gap; a thinner strip disk, a disk moved onto
another position and a sensor of another material must each be rejected naming
the disk, issue #190), output-path overrides, beamspot
smearing and repeatability, truth-output consistency, superclustering, high
granularity, ttbar and photon+jet smoke runs, and rejection of invalid or
overlapping variations. It uses reduced calorimeter segmentation and small
samples; it does not establish calibrated detector response or validate track
extrapolation. Each executable run has a 240-second timeout (1200 seconds
for the ttbar and photon+jet runs).

The viewer tests use only the Python standard library. They cover inline and
named GDML frame transforms in both viewers, expressions with a defined
constant (`2*pitch`), rotations in mrad, without unit (rad, as Geant4) and as
`pi/2` in both viewers (issue #175: read as 0, as degrees, or as 0), errors for
an unknown name or an unsupported unit, unresolved references, and safe
embedding of GDML text in the standalone HTML.

The input-check suite (about a minute, 84 cases in parallel) covers issues
#149-#152, #100, #114, #157, #267, #268, #309 and #317. An output that names an input or another output (`-o` equal to
`-c`, a relative alias of the macro, a symbolic link to the configuration, a
hard link to the `--input` file, the HepMC file opened by the macro, a geometry
JSON at the ROOT output or at the `-g` variation file) stops the run with
status 1, leaving the input's checksum unchanged; an old output is still
replaced. The tracking and PFlow tables are inputs too (issue #267: `-o` naming
one replaced it with a ROOT file): `-o` naming the efficiency or d0 table or an
alias of a PFlow template, and a geometry JSON at a table's path, are rejected
and all tables keep their checksums. These cases work on copies of the tables.
`-o '$VAR.root'` with `VAR` naming a read-only file, with `VAR` unset, and `-o
'~/out.root'` are rejected; the read-only file keeps its contents and mode and
nothing else is written (issue #268: ROOT expanded the name after the checks
and replaced the file). "/control/echo next # /run/beamOn 1" and a macro of only a comment
run no events and stop with status 1, with and without `--nevents`; an inline
comment after `/run/beamOn` is dropped, an echo mentioning
`/generator/hepmcAscii/open` is kept with `--input`, and `/run/beamOn 0` or
`--nevents 0` are setup-only runs without a ROOT file. `--nevents` 1e3, ten
and -1 and `--seed` 5.2 and 12abc are rejected. A repeated configuration key,
text after the closing brace and a second object or trailing text in a
variation file are rejected; comments and the shipped variations are accepted.
A second `/run/beamOn` with events is rejected (it replaced the first run's
output), `/run/beamOn 0` before and after the run is accepted; a
`Type_of_running` typo (with a suggestion) is rejected and a missing key runs
`Standard`; `Detector_Geantino` with a HepMC macro is rejected and two gun
events give non-zero scan rows. The generator is checked before the ROOT output
is opened (issue #317: a rejected run had already replaced an existing output):
with HepMC, Pythia8 and HepMC selected in a nested macro, an existing output
keeps its contents, and a new output path stays absent. Nested macros are
expanded before the run (issue #309, with #297 and #310: Geant4 ran them
internally, outside the checks and overrides). Their HepMC inputs, names with
blanks and the nested macro files are inputs of the path check. An open command
without a name, which reopens the reader's default file, is refused by the
reader itself. `macro_applied` lists the nested commands, so two runs whose
nested macro opens different files differ in `macro_applied` and `run_key`.
`--input` and `--nevents` apply to nested commands (a missing `--input` file
stops the run before any output; `--nevents 0` makes a nested run setup-only,
`--nevents 2` replaces its count), and `--input` without any open command is
rejected. Aliases, quoted file names, `/control/loop`, `/control/foreach`,
`/control/macroPath`, a per-event macro on `/run/beamOn`, a macro that executes
itself and a missing nested macro are rejected before anything is written.
Cases from the review of #309: the reader's default file `xxx.dat`, read by an
open command without a name or by a HepMC run without an open command, keeps
its checksum against `-o xxx.dat` and a geometry JSON at `xxx.dat`;
`/control/ifBatch`, `/control/doifBatch`, a command path with `//`
(`/control//execute`) and `/control/cd` are rejected with `--nevents 0` and no ROOT
file (the first three ran an event before); `--input` with an open command only after the
run, or without any HepMC run, is rejected; `--input` names with repeated
blanks, braces or quotes are rejected; a directory as nested macro is rejected,
an empty nested macro is valid.

The output-buffer suite (about 2 minutes) covers issues #8 and #26. Six events
alternate a pi+ (one track) and a photon (no track): every
`track_{x,y,z}_layer_*` branch has one entry per track row and is empty
without tracks (it repeated the previous event's coordinates). 200 events
with an electron and two photons, with superclustering and particle flow,
give one `supercluster_topos` row per supercluster (also with two clusters),
`supercluster_conv_track` either -1 or a track row (both occur), the same in a
second run with the same seed (it was uninitialised), and no validator
failure without the #8, #25 and #26 exemptions.
Every conversion partner must be the track of the other leg of the same
conversion, and the validator must report missing seed tracks, self-linked or
unrelated partners, a wrong `supercluster_N` and missing columns (issue #314).

The tracker-layout suite (a few minutes) checks `Tracker_layout` "lhc_like"
(`config/config_minbias_lhc_like.json`, docs/tracker_layouts.md): it builds
without overlaps, records `RunInfo.tracker_layout`, the module-mixture backing and
both mixtures, has a CMS-like X/X0 (0.33–0.42 at |eta| < 0.2, 1.3–2.3 at
1.4 < |eta| < 1.8) while the toy layout keeps its values on the same rays, B4
scales it by just under 1.10 (the beam pipe and the sensors stay nominal), and
invalid layout settings stop the run with status 1, also a layout together with
`Tracker_gdml` and a calorimeter too small for the added services. Both detector
sides and 2 < |eta| < 3 are checked, and the exported GDML must contain every
disk, service annulus, barrel cable cone and strip-module cylinder at its
documented position. B1-B3 must build, and the services can be switched off.

The track-perigee suite (about 1 minute, issue #363) compares `track_d0` (without
its sign), `track_z0` and `track_phi` of single particles with the analytic helix
from vertices in front of, behind and beside the beam axis. Values that are wrong
because of an open issue (#361, #362, #10) are listed in `KNOWN`: they are printed
and do not fail the suite, but the suite fails when one becomes right, so that the
entry is removed with the fix.

The cells-and-tracks suite (about 1 minute) covers issues #103, #101 and #88.
Twenty 50 GeV positrons and pi+ at 2.86 < |eta| < 3 must lose no deposit
(`RunInfo.n_calo_deposits_outside_cells` = 0; before, 246 deposits at the
|eta| = 3 edge were dropped). Sixty-four smeared 500 GeV mu+ and mu- tracks
(`PFlow_debug_E_p_template`) must bend according to the sign of their
measured q/p for either truth charge, also when smearing flipped it, and have
finite coordinates (before, all followed the truth charge, with a negative
momentum). Tracks above 50 TeV bend less than the smeared-d0 offset and are
not compared. Sixteen 60 MeV pions in a 0.1 T field, below the first edge of
the resolution tables, must be smeared (before, sigma was 0). The Phoenix
`TrackHelix` must keep `z0` and, for a vertex with x != y, put the fallback
perigee circle through the vertex.

The readout binning itself (`include/CaloBinning.hh`, issue #103) has a
header-only unit test: edges at |eta| = 3, acos rounding at the outer endcap
edge, phi = 0 and 2 pi, both sides of every internal edge for 1 to 256 bins,
and points outside the acceptance.

```bash
cmake -S COCOA -B "$BUILD" -DWITH_GEANT4_UIVIS=OFF -DCOCOA_BUILD_UNIT_TESTS=ON
cmake --build "$BUILD" --target test_calo_binning
ctest --test-dir "$BUILD" -R '^calo_binning$' --output-on-failure
```

`test_csv_reader` (same option, `ctest -R '^csv_reader$'`) checks the histograms
made from the calibration tables: every row of the shipped tracking tables
and PFlow templates (the first template row was skipped, issue #32), byte-order
mark, CRLF and blank lines, and the rejected forms: tracking tables without a
header, trailing commas, contents outside the float range, edges at or above
1e11 (issue #270), and templates with negative values, repeated or missing bins
or a lowest edge above 0.

`test_particle_flow` (same option, `ctest -R '^particle_flow$'`) checks the
particle-flow code on single tracks, cells and clusters (issue #32): the Gaussian
weight of a cell for tracks inside, on the edges and outside, also across
phi = 0 and ±pi, and that the weights add up to 1; the layer of highest energy
density; the matching threshold on both sides of each momentum edge; and one E/p
and layer per pion in the output of `PFlow_debug_E_p_template` for zero, one and
two pions in both orders.

The CMake package-path suite (about 1 minute, configure only, needs the
`GEANT4_DIR`, `ROOT_DIR` and `TBB_DIR` of `setup_cvmfs.sh`) makes the
Geant4, ROOT and TBB installations available under a second path and checks
that the environment alone gives `Geant4_DIR`, `ROOT_DIR` and `TBB_DIR`, that
`-D` paths are kept although the environment disagrees (also on reconfigure;
before #165 they were deleted), and that a path taken from the environment
follows it when it changes, with a warning to reconfigure with `--fresh`.

## Generator converter suite

From the repository root, with COCOA's dependencies available:

```bash
source setup_cvmfs.sh
BUILD=/path/to/cocoa-hepmc-tests   # any scratch directory outside the source tree
cmake -S COCOA -B "$BUILD" \
  -DWITH_GEANT4_UIVIS=OFF -DCOCOA_BUILD_HEPMC_TESTS=ON
cmake --build "$BUILD" \
  --target test_hepmc_conversion test_hepmc_pythia --parallel 4
ctest --test-dir "$BUILD" -R '^hepmc_' --output-on-failure
```

These tests invoke the production HepMC-to-Geant4 converter with generated
HepMC events and a small world, without transporting showers. Checks cover
equivalent MeV/GeV and mm/cm inputs, momentum cuts, position/time conversion,
ROOT truth-graph units, displaced ancestor placement, event-wide ancestor
deduplication, world checks and primary/truth ordering after vertex grouping.
Ancestor-search regressions also cover the inclusive radius boundary, a dead
end in the first parent branch, and incoming particles without production
vertices. Missing origins are rejected rather than interpreted as zero.
Issue #48 adds three cases. `endcap_boundary`: a K0L decaying at
(500, 0, ±4000) mm, beyond the endcap face at |z| = 1500 mm × sinh(1.5), is
passed to Geant4 at its origin; one decaying exactly at the face keeps its
photons. `late_multi_parent`: a vertex at r = 1600 mm with two incoming photons
(3 and 4 GeV) starts both, in either parent order. `shared_ancestry`: 40
repeated split/rejoin vertices (2^40 paths) are converted, with the truth
graph, in milliseconds; the ancestry, descendant and daughter searches used to
follow every path, so the case runs into the 30 s CTest timeout without the
fix.

Additional cases cover vertex-order-independent angular cuts, overlapping
ancestor/descendant selections, dynamical generator masses in MeV/GeV, and
ASCII input failures, event offsets and exhaustion, and truncated files: an
event that ends before its declared vertices or particles is rejected (HepMC2
alone would drop the missing particles, or hang), while a complete event
without the closing END_EVENT_LISTING line is accepted. `ascii_records`
checks that an event may contain only the records HepMC2 reads: at most one
each of N, U, C, H and F before the first vertex, in this order, then V and P.
Unsupported units (`U KEV MM`, `U MEV M`), a second U record, unknown lines and
comments are rejected with the file, event and line (issue #168: HepMC2 kept
reading, and a second `U GEV MM` multiplied the energies by 1000; issue #169:
an unknown line before the first vertex made it hang). The weight counts must
agree (issue #263: HepMC2 hung when they did not): an N record naming more or
fewer weights than the E record lists, an N record whose name count and quoted
names disagree, and an E record with a missing or an extra weight value are
rejected. Each weight must be a whole finite number (`foo`, `nan`, `2abc`, `inf`,
`1e999` and `0x1p3` are rejected; HepMC2 read `foo` and `nan` as 0 and `2abc` as
2) and each random state an integer. N records with two equal names (HepMC2 kept
one, losing a weight), text after the last name, an unclosed or unquoted name
are rejected, and so are counts of `LONG_MAX` (they overflowed the field
arithmetic) or beyond the range of `long` in the random-state, weight and name
fields. Named and unnamed weights, a name with a space, a negative weight in
scientific notation, random states and an empty `N 0` record are read with
their values. All four MeV/GeV and
mm/cm combinations give the same Geant4 primary, and a file from HepMC2's own
writer with all optional records reads unchanged. An E record joined with the
following U record (missing newline) is rejected; empty lines and lines of
blanks or tabs are ignored before and inside an event; and only a version line
as HepMC writes it (`HepMC::Version 2.06.11`) separates events, so that
`HepMC::VersionBogus` is an unexpected line (issue #265).
`unknown_species` checks that an ancestor unknown to Geant4 is replaced by its
decay products, the first in the chain that Geant4 can transport and decay, and
that an unknown final-state particle is an error, but nuclei are not;
`lost_particles` that particles without a start and invisible particles are
skipped and counted; `neutrino_ancestor` that a neutrino
selects the ancestor of a late decay (issue #61). `generator_weights` checks
weights, their names, event numbers and cross sections (issue #112).
Nonfinite x/y/z/ct values are checked for both source and ancestor vertices.
Pythia-specific cases exercise invalid settings, failed initialization,
failed pp generation and exhausted single-particle retries.
Further cases verify both beam arguments and collision energy through the
actual initialization command, missing/inverted generator ranges, cyclic
ancestry, excessive depth, valid merged DAGs, and helper recovery after errors.

## Conversion policies

- When `dR_cut > 0`, the reference is the finite, highest-pT particle with
  HepMC status 21--29. Equal-pT ties use the lower particle barcode. Reference
  discovery precedes selection and includes vertices with final-state children.
  An enabled cut without a suitable reference fails explicitly. This replaces
  the previous traversal-dependent reference choice.
- If both an ancestor and a descendant are selected, only the ancestor is
  emitted; Geant4 transports/decays that branch. Independent particles remain.
- The generated mass and three-momentum define the primary's dynamical state.
  Input energy must agree with `hypot(|p|, mass)` to a relative 1e-6 (Pythia's
  boosts miss it by up to about 1e-8). Below 1 keV an absolute 1e-9 MeV is allowed, but
  never more than 0.1 % (issue #224).
- A negative generated mass counts as 0 if `hypot(|p|, mass)` differs from |p|
  by less than that tolerance: HepMC derives a mass that was never set from the
  four-momentum, with a random sign for photons (issue #349). If the difference
  exceeds a relative 3e-8, E must also agree with `sqrt(|p|² - mass²)`, the
  energy such a mass stands for, to that precision: a 100 GeV photon with E = |p| and a mass of
  -100 MeV is rejected. Any other negative mass is rejected too.
- At a high boost the energy hardly depends on the mass. If the energy misses the
  generated mass by more than a relative 3e-8 but fits the nominal mass of the
  species, and the two masses differ by more than 1 %, the event is rejected, e.g. a
  200 GeV pion with the mass of a muon (issue #224). A mass confirmed by the energy
  is kept, whatever the species. The limit of an energy check: above about
  E = 4000 m the energy does not resolve the masses 0 and m; the generated mass is used, and
  Geant4 warns (`part0005`) if it differs from the nominal one.
  Nonfinite, negative-mass/energy or inconsistent states fail rather than being
  silently replaced with the nominal PDG mass. Generator masses are already
  converted to MeV with the rest of the event.
- Every HepMC vertex must have finite spatial coordinates and ct before cuts,
  ancestry selection or primary construction. Invalid values fail explicitly.
- Event ancestry must be acyclic and no path may contain more than 256
  particles. An iterative event-wide validation rejects invalid graphs before
  recursive truth processing. Public recursive helpers also guard their active
  paths and unwind safely after errors. Shared ancestors in a DAG are allowed.
- `/generator/pythia8/init BEAM TARGET ECM` applies the integer beam PDGs and
  finite positive energy in GeV, with centre-of-mass `Beams:frameType = 1`,
  before initialization. These arguments override previous `Beams:idA`,
  `Beams:idB` and `Beams:eCM` settings. The no-argument C++ initialization method
  retains the configured settings for internal single-particle generation.
- `/generator/pythia8/QuarkGluon` is required before generating events. The PDG
  code is generated as requested in every running mode, at the η drawn (issue
  #113). The
  `22122212` pp mode needs no single-particle ranges. Other modes require all
  four finite range bounds, with `0 < minEnergy <= maxEnergy` (GeV) and
  `minEta <= maxEta`. Equal bounds remain valid. Missing fields are explicit
  unset values and produce an error, rather than selecting implicit physics.
- Failed Pythia settings, initialization, generation or HepMC conversion stop
  the job with a diagnostic. A failed pp generation is never passed to the
  HepMC adapter. Single-particle generation retains its five-attempt limit;
  success on attempt five is accepted and exhaustion fails explicitly.
- ASCII input must provide every requested event, including any `first_event`
  offset. Missing/unreadable files, malformed events and premature exhaustion
  raise explicit errors. EOF does not write a successful empty event. Choose
  `--nevents`/`beamOn` to fit the available input; partial-input success is not
  supported. Skipped events are deleted after reading.

## Full-executable input checks

After building the main executable, run:

```bash
python COCOA/tests/test_hepmc_cli.py COCOA/build/COCOA [output_dir]
```

This runs a small valid ASCII sample and checks that missing, empty, malformed
and prematurely exhausted input each make the job exit with status 1 and a
`COCOA: fatal error:` diagnostic, rather than abort or crash. The message for a
malformed second event must give its line in the file, although the events were
read once before for `hepmc_events_md5` (issue #365).
It uses reduced calorimeter segmentation, at most two simultaneous jobs and
120-second per-job timeouts. Logs and results are retained in the printed
directory: `output_dir` if given, otherwise a new directory under `$TMPDIR`.
These checks are separate from the fast CTest converter suite and
require the full simulation runtime/physics data. The committed fixture has
one 10 GeV photon and one below-threshold photon at an explicit nonzero vertex.
The same script also runs a two-event minimum-bias smoke test and checks that
invalid Pythia settings, invalid initialization and generation without
initialization produce diagnosed failures rather than segmentation faults.
Additional executable checks reject cyclic ASCII ancestry, ASCII files that end
inside an event, and missing generator mode/ranges. The invalid-initialization case supplies the same invalid energy
in both the `read` setting and the authoritative `init` arguments.
Macro commands that Geant4 rejects (an unknown command, or `init` with a
non-numeric or missing argument after a valid initialization) must also stop
the run with status 1 instead of continuing with the previous setup.

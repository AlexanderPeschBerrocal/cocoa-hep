# COCOA output schema (version 2)

This document describes the truth-level content of the COCOA ROOT output and the
run-level metadata written alongside it. It is the reference for analysis code
reading COCOA files. Reconstruction-level tables (`cell_*`, `track_*`, `topo_*`,
jets, graph edges, particle flow, superclusters) are unchanged by schema version 2
and are only listed briefly.

## Conventions

- **File layout.** One ROOT file per run. It contains the event tree `Out_Tree`
  (`Low_Tree` and `High_Tree` when `Use_high_granularity` is on) and the run-level
  trees `RunInfo`, `Materials` and `Volumes`.
- **One entry per event.** `Out_Tree` has exactly one entry per simulated event,
  including events in which nothing was recorded. The number of entries is
  therefore the number of simulated events.
- **Tables.** A branch prefix defines a table, for example `particle_*`. All
  branches of a table are `std::vector`s with the same length in a given event;
  element *i* of every branch describes row *i* of that table.
- **Links.** A column named `<table>_<target>_idx` holds a row index into the
  table `<target>` *of the same event*. `-1` means "no such row". Geant4 track IDs
  are stored for information only (`*_g4_track_id`) and are never used as links.
- **Units.** Energies and momenta in MeV, lengths and positions in mm, angles in
  rad, material amounts in units of the radiation length X0 or the nuclear
  interaction length λ_I (dimensionless). Energies `e` are total energies.
- **Floating point.** Floats are stored as `float32`. `NaN` appears only where
  documented as "undefined".
- **Process codes.** Processes are stored as raw Geant4 process type and subtype
  integers. The most relevant ones are listed in [Process codes](#process-codes).
- **Tracker region.** "Inside the tracker" means inside the Geant4 region
  `TrackerRegion`, i.e. the inner-detector envelope `Inner_LV`: a cylinder with
  radius `Inner_calorimeter_layer` (1500 mm by default) and half-length
  `Inner_calorimeter_layer / tan(θ_min)`, where θ_min corresponds to
  `Max_eta_of_barrel_region` (3194 mm by default). Its outer surface is the front
  face of the calorimeter. The extent used in a run is stored in `RunInfo`.

## Event-level branches

| Branch | Type | Description |
|---|---|---|
| `event_id` | int | Geant4 event ID within the run (0, 1, ...). It starts at 0 in every job, also for a HepMC shard read from `first_event` on. |
| `run_seed` | int64 | Random seed of the run (`--seed`, or the time-based default). |
| `run_key` | int64 | Identity of the run's inputs, the same as `RunInfo.run_key`. Together with `event_id` it identifies an event across files: see [Event keys and merging files](#event-keys-and-merging-files). Missing in files made before issue #124. |
| `gen_n_final`, `gen_e_final` | int, float | Number and summed total energy (MeV) of the generator's final-state particles (HepMC status 1, neutrinos excluded) inside the acceptance \|η\| ≤ `eta_max`. 0 for particle-gun events. The energies are summed in double precision, in ascending order, and stored as float, so the sums do not depend on the order of the particles; a sum beyond the float range stops the run. A particle whose energy, momentum and generated mass do not agree stops the run with status 1, also if a cut would remove it (issue #218). |
| `gen_n_dropped`, `gen_e_dropped` | int, float | Of those, the ones removed by the other `Fiducial_cuts` (pT, energy, ΔR) before Geant4, and therefore not simulated. With `config_minbias.json` (`pt_min_gev = 0.5`, `eta_max = 3`) about 73 % of the particles and 38 % of their energy are dropped in minimum bias (`minimum_bias.in`, 40 events). Particles that pass the cuts but cannot be started are counted in `gen_n_lost`. |
| `gen_n_lost`, `gen_e_lost` | int, float | Of `gen_n_final`, the particles that pass all cuts but for which nothing is simulated (issue #61): produced outside the tracker region without an ancestor produced inside it (e.g. an orphan particle), started outside the world, with only a neutrino to start, or of an invisible species unknown to Geant4, e.g. a neutralino (see `particle_*`). Before, the first kind stopped the run and the others were not counted. The run totals are in `RunInfo`, and the log has a warning. |
| `gen_event_number` | int | Event number in the HepMC file, or Pythia's; -1 for particle-gun events. Unlike `event_id` it identifies the event in the input (issue #112). |
| `gen_weights` | vector\<double\> | Weights of the generator event, in the order of `RunInfo.gen_weight_names`; empty if the event has none. COCOA stores them but applies them nowhere: histograms of weighted samples must be filled with them. Not to be confused with the graph weights `*_weight` (issue #112). |
| `gen_cross_section_pb`, `gen_cross_section_error_pb` | double | Cross section in pb and its uncertainty as given with the event (HepMC2 C record, or Pythia's running estimate, for which the last event is the most precise); NaN if the event has none. |

`gen_event_number`, `gen_weights` and `gen_cross_section*` are written in every
`Type_of_running`, the other `gen_*` branches only in `Standard`.

## `particle_*`: Geant4 primary particles

One row per Geant4 primary track, i.e. per generator particle passed to Geant4
after the fiducial cuts (`Fiducial_cuts`). Only primaries appear in this table,
independent of any other configuration option.

The fiducial cuts are applied to the generator's stable final-state particles.
A particle that passes them but was produced outside the tracker region
(r > `tracker_region_r_max_mm` or |z| > `tracker_region_abs_z_max_mm`, i.e.
beyond the calorimeter inner radius or the endcap calorimeter face) is replaced
by its nearest ancestors produced inside it, one per parent branch of a vertex
with several parents, and those ancestors are passed to Geant4 whatever their
own pT, energy or η. Before issue #48 only the radius was tested, so daughters
of forward decays beyond the endcap face started inside the endcap calorimeter,
and only the first parent of such a vertex was kept. A row can therefore be below
the configured cuts: for example, a K⁰L with pT = 0.99 GeV decaying at r = 1.5 m
into a photon pair enters the table with `pt_min_gev = 1` if one of its photons
has pT > 1 GeV. Neutrinos are never passed to Geant4. `gen_n_dropped` and
`gen_e_dropped` record what the cuts removed.

A neutrino that passes the cuts does select the ancestor of a late decay. In
K⁺ → μ⁺ν beyond the calorimeter radius with a 63 MeV muon and a 1.9 GeV neutrino,
the K⁺ is simulated, because it crossed the detector, although the only counted
final-state particle, the muon, is in `gen_n_dropped`. The `gen_*` counters
describe visible final-state particles, not the rows of `particle_*`:
`gen_n_final - gen_n_dropped - gen_n_lost` is not the number of rows.

Geant4 cannot start every species (issue #61). If an ancestor chosen above is
unknown to it, e.g. a neutralino decaying at r = 2 m, its decay products are
started instead, where the generator produced them, also inside the calorimeter:
the first ones in the chain that Geant4 can transport and decay, otherwise the
final-state particles. The log names each such species once; the unknown particle
itself leaves no hits, but is in `node_*`. A final-state particle of an unknown species
that passes the cuts stops the run with status 1, unless it is one of these
invisible species: graviton (39), dark matter (51, 52, 53), sneutrinos (1000012,
1000014, 1000016), lightest neutralino (1000022), gravitino (1000039) and heavy
right-handed neutrinos (9900012, 9900014, 9900016), and their antiparticles.
Those are skipped, counted in `gen_n_lost` and `gen_e_lost`, kept in `node_*`, and
named once in the log. Before, all these particles were missing from the output
without a message. Nuclei are simulated (PDG ID 100ZZZAAAI); Geant4 has no
antinuclei heavier than the anti-alpha, so those stop the run.

| Branch | Type | Description |
|---|---|---|
| `particle_pdgid` | int | PDG ID. |
| `particle_q` | float | Charge in units of e. |
| `particle_g4_track_id` | int | Geant4 track ID (information only). |
| `particle_pt`, `particle_eta`, `particle_phi`, `particle_e` | float | Generator momentum at production: pT, η, φ, total energy. |
| `particle_prod_x`, `_y`, `_z` | float | Production vertex. |
| `particle_isIso` | int | 1 if the scalar pT sum of other charged primaries within ΔR < min(10 GeV / pT, 0.2) is below 6 % of the particle's pT; 0 for neutral particles. |
| `particle_truth_node_idx` | int | Row in `node_*` of this particle; -1 without truth graph (`Save_truth_particle_graph` false, or a particle-gun run). |
| `particle_track_idx` | int | Row in `track_*` of the emulated track; -1 if none. |
| `particle_eta_extrap_calo`, `particle_phi_extrap_calo` | float | η, φ of the highest-energy same-PDG descendant step in the calorimeter. |
| `particle_eta_extrap_its`, `particle_phi_extrap_its` | float | Same in the outermost inner-detector layer. |
| `particle_dep_energy` | float | Energy deposited in topo-clustered cells by the particle and its descendants (divided by the sampling fraction). Before issue #7 the particle's own steps were not counted, only its descendants' (a 20 GeV muon: 0.5 instead of 2.2 GeV; pions +1 %, electrons +0.2 %). |
| `particle_end_x`, `_y`, `_z` | float | Position where the track ended (end of its last step). |
| `particle_end_e` | float | Total energy at the start of the last step. For a photon this is the energy at its final interaction (e.g. the conversion). |
| `particle_end_px`, `_py`, `_pz` | float | Momentum at the start of the last step. |
| `particle_end_process_type`, `particle_end_process_subtype` | int | Process that ended the track. Transportation (1, 91) means the particle left the world. −1: stopped before its first step (`Kill_particles_entering_calorimeter`, a particle that starts in the calorimeter). |
| `particle_end_in_tracker` | int | 1 if the track ended inside the tracker region. |
| `particle_end_material_idx` | int | Row in `Materials` of the material where the track ended. |
| `particle_end_volume_idx` | int | Row in `Volumes` of the logical volume where the track ended. |
| `particle_track_length` | float | Total track length. |
| `particle_x0_tracker`, `particle_lambda_tracker` | float | Material traversed inside the tracker region along the true path, Σ step / X0 and Σ step / λ_I, up to the end of the track or its first exit from the region. A track that re-enters the region adds nothing. |
| `particle_n_scatters_tracker` | int | Number of Compton, Rayleigh and hadronic elastic interactions inside the tracker region, up to the first exit from the region. 0 for a photon means it travelled on a straight line until it ended or left the tracker. |
| `particle_calo_reached`, `particle_calo_e`, `particle_calo_x`, `_y`, `_z` | int, float | The primary at its first exit from the tracker region, with the same definition as the outgoing-particle `calo_*` columns: reached = 1 only if that step enters a calorimeter cell; then its total energy and position there (on the tracker-region boundary), otherwise 0 and NaN. `particle_e - particle_calo_e` is the particle's own energy loss in front of the calorimeter (bremsstrahlung, ionisation); radiated photons are separate tracks and not included. Primaries that end inside the tracker region before their first exit, or first leave it through the \|η\| > `calorimeter_max_abs_eta` opening have 0, and so do primaries that start outside the tracker region (decay products of a species unknown to Geant4, see above), even if they cross the tracker and enter the calorimeter again: they may have lost energy in the calorimeter before. The flag describes the first exit only: a primary that enters the calorimeter and comes back keeps 1 and its values, also if it then ends in the tracker (`particle_end_in_tracker` 1), so the end point does not give the flag (issue #216). The value depends on the material in front of the calorimeter: compare only samples with the same `geometry_fingerprint`. |
| `particle_calo_px`, `_py`, `_pz` | float | Momentum at the same point, i.e. the direction in which the primary enters the calorimeter; NaN if `particle_calo_reached` is 0. The magnetic field ends at r ≈ 1167 mm (standard tracker), inside the calorimeter radius. Missing in files made before issue #345. |

## `conv_vtx_*`: photon conversions

One row per γ → e⁺e⁻ conversion (EM subtype 14) whose interaction point lies
inside the tracker region and whose photon is either

- a Geant4 primary (always recorded), or
- a secondary photon with energy ≥ `Truth_record.Conversion_secondary_photon_e_min_mev`
  (recorded only if `Truth_record.Record_secondary_conversions` is true).

| Branch | Type | Description |
|---|---|---|
| `conv_vtx_x`, `_y`, `_z` | float | Conversion point. |
| `conv_vtx_in_*` | | Incoming photon, see [Incoming-particle columns](#incoming-particle-columns). |
| `conv_vtx_material_idx`, `conv_vtx_volume_idx` | int | Material and logical volume at the conversion point. |
| `conv_vtx_ep_idx`, `conv_vtx_em_idx` | int | Rows in `conv_el_*` of the e⁺ and the e⁻ (the most energetic leg of each charge). In a triplet conversion (γ e⁻ → e⁺ e⁻ e⁻) the recoil electron has its own `conv_el_*` row with `conv_el_vtx_idx` set but no link from the vertex; none occurred in 130 000 conversions with the default physics list. |

## `conv_el_*`: conversion legs

One row per e⁺ or e⁻ created by a conversion recorded in `conv_vtx_*`.

The calorimeter cell branch `cell_conv_el_idx` points into this table. Energy
deposited by a particle is attributed to the *outermost* recorded conversion
leg among its ancestors (the leg itself included), and `cell_conv_el_idx` is
the leg with the largest attributed energy in the cell, or −1 if no energy in
the cell comes from a recorded leg.

- The shower of a primary-photon leg is attributed to that leg as a whole,
  including the showers of recorded secondary conversions inside it. The energy
  attributed to it is the same as in schema 1 and does not depend on
  `Conversion_secondary_photon_e_min_mev`.
- Legs of a conversion inside the shower of another recorded leg receive no
  energy and are never the target of a cell.
- A secondary conversion outside the shower of any other recorded leg (e.g. a
  photon from a π⁰ produced in a hadronic interaction, or a bremsstrahlung
  photon of a primary electron) is attributed to its own legs. Where such a
  shower deposits more energy in a cell than a primary-photon leg, the cell
  points to the secondary leg.

To attribute a cell to the primary particle, use
`conv_vtx_in_ancestor_idx[conv_el_vtx_idx[cell_conv_el_idx]]`.

Columns: see [Outgoing-particle columns](#outgoing-particle-columns), with prefix `conv_el_`.

## `nucl_vtx_*`: nuclear interactions

One row per hadronic inelastic interaction, capture or fission (hadronic
subtypes 121, 131, 141) of a hadron (Geant4 particle type baryon, meson or
nucleus) inside the tracker region, where the hadron is either

- a Geant4 primary (always recorded), or
- a secondary hadron with kinetic energy ≥ `Truth_record.Nuclear_secondary_hadron_ekin_min_mev`
  (recorded only if `Truth_record.Record_secondary_nuclear_interactions` is true).

A step of the process that produces no secondaries is not recorded, so every
row has at least one daughter. Such steps almost always leave the hadron alive
and nearly unchanged; a primary absorbed without secondaries keeps its end
state in `particle_end_*`.

| Branch | Type | Description |
|---|---|---|
| `nucl_vtx_x`, `_y`, `_z` | float | Interaction point. |
| `nucl_vtx_in_*` | | Incoming hadron, see [Incoming-particle columns](#incoming-particle-columns). |
| `nucl_vtx_process_subtype` | int | Hadronic process subtype (121 inelastic, 131 capture, 141 fission). |
| `nucl_vtx_material_idx`, `nucl_vtx_volume_idx` | int | Material and logical volume at the interaction point. |
| `nucl_vtx_n_dau_total` | int | Number of secondaries produced by the interaction, before any storage threshold. |
| `nucl_vtx_n_dau_charged` | int | Number of charged secondaries among them. |

A hadron can survive an inelastic interaction in Geant4 and continue as the same
track. Every interaction inside the tracker region is a separate row, whereas
`particle_end_*` describes only where the track finally ended, which may be
outside the tracker region.

## `nucl_dau_*`: nuclear-interaction daughters

One row per secondary of a recorded nuclear interaction with kinetic energy ≥
`Truth_record.Nuclear_daughter_ekin_min_mev` (0 by default, i.e. all). Nuclear
fragments use the PDG nuclear code 100ZZZAAAI.

Columns: see [Outgoing-particle columns](#outgoing-particle-columns), with prefix `nucl_dau_`.

## Shared column layouts

### Incoming-particle columns

Used by `conv_vtx_*` and `nucl_vtx_*` with the prefix `<vtx>_in_`. They describe
the incoming particle immediately before the interaction.

| Suffix | Type | Description |
|---|---|---|
| `in_pdgid` | int | PDG ID (22 for conversions). |
| `in_e` | float | Total energy. |
| `in_px`, `in_py`, `in_pz` | float | Momentum. |
| `in_particle_idx` | int | Row in `particle_*` if the incoming particle is a primary, else -1. |
| `in_ancestor_idx` | int | Row in `particle_*` of the primary it descends from (itself if primary). |
| `in_creator_type`, `in_creator_subtype` | int | Process that created the incoming particle; -1 for primaries. Distinguishes e.g. bremsstrahlung, decay and hadronic photons. |
| `in_prod_x`, `in_prod_y`, `in_prod_z` | float | Production vertex of the incoming particle. |
| `in_x0`, `in_lambda` | float | Material traversed by the incoming particle inside the tracker region from its production up to the interaction (or up to its first exit from the region, if it re-entered before interacting), in X0 and λ_I. |
| `in_g4_track_id` | int | Geant4 track ID (information only; > 0, and for a primary its `particle_g4_track_id`). |

### Outgoing-particle columns

Used by `conv_el_*` and `nucl_dau_*`.

| Suffix | Type | Description |
|---|---|---|
| `vtx_idx` | int | Row in the parent vertex table (`conv_vtx_*` or `nucl_vtx_*`). |
| `pdgid` | int | PDG ID. |
| `q` | float | Charge in units of e. |
| `e` | float | Total energy at production. |
| `px`, `py`, `pz` | float | Momentum at production. |
| `g4_track_id` | int | Geant4 track ID (information only). |
| `calo_reached` | int | 1 if the particle, at its first exit from the tracker region, entered a calorimeter cell, i.e. reached the calorimeter front face. 0 if it ended inside the region or left it through the opening at \|η\| > `calorimeter_max_abs_eta` (or a crack) into the hall. |
| `calo_e` | float | Total energy when entering the calorimeter (recorded at the calorimeter front face); NaN if `calo_reached` is 0. With `Use_ID_support` true this is after the ≈2.5 X0 (barrel) of ID-support iron; `config_minbias.json` has it off (issue #82). |
| `calo_x`, `calo_y`, `calo_z` | float | Position when entering the calorimeter (on the tracker-region boundary); NaN if `calo_reached` is 0. |

## `node_*`: generator truth graph

Written when `Save_truth_particle_graph` is true; otherwise the branches are
present but empty and `particle_truth_node_idx` is -1. The graph is built for
events from the HepMC converter (Pythia8 or HepMC input); particle-gun events
have no graph, so their `particle_*` rows have no node. One row per generator
particle of interest: every particle passed to Geant4 (so every `particle_*` row
of a HepMC event has a node), the incoming beams as roots (HepMC status 4 or no parents, also
when the beam spot gives them a production vertex; generator history upstream of
a beam is not part of the graph and no edge ends at a beam, issue #197; a
parentless particle that also reaches the collision products on a path around
the beams is a root with edges to them, issue #301), and the ancestors that
flew a non-zero distance, charm and bottom hadrons, and top quarks and W bosons.
A node can have no edge, e.g. a particle without parents in a hand-written
HepMC event. Neutrinos can be nodes without a `particle_*` row.

| Branch | Type | Description |
|---|---|---|
| `node_idx` | int | Position of the node in the internal list of interesting particles; equals the row number (not a link). |
| `node_pdg_id` | int | PDG ID. |
| `node_pt`, `node_eta`, `node_phi` | float | Generator kinematics (MeV). η is NaN for particles along the beam axis. |
| `node_m` | float | Signed invariant mass of the generator four-momentum (MeV): √(E² − p²), and −√(p² − E²) if E < p. It is not the mass used in the simulation: see below. |
| `node_isfinal` | int | Generator status code. |
| `node_is_root` | int | 1 for a root of the graph: a beam (HepMC status 4) or a particle without parents in the generator record. No edge ends at it. Missing in files made before issue #301. |
| `node_final_state_idx` | int | Row in `particle_*` if the node was passed to Geant4, else -1. |
| `node_prodx`, `_prody`, `_prodz` | float | Production vertex; NaN if none (incoming beams). |
| `node_decx`, `_decy`, `_decz` | float | Decay vertex; NaN if none (final-state particles). |
| `node_edge_start`, `node_edge_end` | int | Parent → child edges between `node_*` rows. Each edge appears once. |

`node_m` is negative for spacelike four-momenta. That is physical for incoming or
exchanged partons, and rounding for photons and other light particles: E and p of a
100 GeV photon that differ by a relative 5·10⁻⁷, which COCOA accepts, give
`node_m` = ±100 MeV. Geant4 does not use this value. It gets the momentum and the
generated mass of the HepMC record (the last mass set by the generator; 0 for a
rounding-level negative one, issue #349), so such a photon is simulated with mass 0
and `particle_e` = |p|. Do not use `node_m` as the mass of a `particle_*` row
(issue #225).

## Reconstruction-level tables (unchanged)

`cell_*` (calorimeter cells; `cell_parent_idx` → `particle_*`, `cell_conv_el_idx` →
`conv_el_*`), `track_*` and `track_{x,y,z}_layer_<i>` (emulated tracks;
`track_parent_idx` → `particle_*`; `track_pdgid` is the PDG ID of that
particle, or 22 for the track of a conversion leg, see below), `topo_*`, `true_jet_*`, `topo_jet_*`,
graph-edge branches, and, if enabled, `pflow_*`, `pflow_jet_*` and `supercluster_*`.

Particle flow (key `Particle_flow` in the configuration) subtracts from the
clusters of a track the energy expected from
`pflow_configuration/pflow_mean_template.csv` and `pflow_std_template.csv`: mean and
width of E/p. Each row has the lower bin edges in pT (MeV), |η| and the layer of
highest energy density, and the value. A header line is optional; every
combination of the edges must appear once, and each column of edges must start at 0.
Before issue #32 the first row of these files, which have no header, was skipped:
for |η| < 0.5 and layer 0 every pT bin had the value of the next one, and above
30 GeV nothing was subtracted, so the energy was counted in the track and again as a
neutral object. `pflow_*` and `pflow_jet_*` of such events differ from earlier files.

`track_lhed` is the layer (0 to the number of ECAL layers; the last value stands for the
whole HCAL) in which the energy density of the matched cluster around the track rises
most. Each cell counts with the fraction of a Gaussian of width `Moliere_radius` around
the track that lies in the cell. Before issue #32 the distances to the cell edges had no
sign, so the cell containing the track got too little weight, down to 0 with the track at
its centre. A track is matched to the closest cluster if its distance is below the
`delta_Rprime_threshold` of the first edge of `momentum_delta_Rprime_threshold` (MeV)
that is not below its momentum, or the last threshold above all edges. The edges must
increase, with one more threshold than edges; otherwise COCOA stops when it reads the
configuration. Before issue #32
tracks below the first edge got the threshold of the second one (1.25 instead of 2.4 up
to 2 GeV). Both change `track_lhed`, `pflow_*` and `pflow_jet_*`. The shipped templates
were not derived again.

Topo-clusters follow a 4-2-0 scheme on |E|/σ (σ: `Noise_in_ECAL`/`Noise_in_HCAL`
of the cell's layer; thresholds `TopoClustering.sigma_threshold_for_seed_cells`,
`..._neighboring_cells`, `..._last_cells`). Neighbours and perimeter cells of
either sign are taken in, so cells without a deposit add zero noise on average
and `cell_e` can be negative. Seeds need E > 0 unless
`cluster_negative_energy_cells` is true. Clusters with net energy ≤ 0 are
removed. Before issue #28 the neighbour and perimeter thresholds were applied to
the signed E/σ (with the default `cluster_negative_energy_cells: false`): only
upward noise fluctuations were clustered, about +0.4σ per clustered cell, or
+50 to +80 GeV of noise per ttbar event (9–12 % of the clustered energy).

With `Do_superclustering` enabled, conversion legs are also passed to the track
emulation. Their tracks have `track_parent_idx ≥ len(particle_*)`; the leg's row
in `conv_el_*` is `track_parent_idx - len(particle_*)`.

## Single-particle gun (`/generator/pythia8/QuarkGluon`)

`/generator/select pythia8` with a PDG code in `/generator/pythia8/QuarkGluon`
generates one particle per event from the origin, with φ uniform in 2π, the
total energy (GeV) uniform in [`minEnergy`, `maxEnergy`] and η uniform in
[`minEta`, `maxEta`]. The η range is used with its sign; before issue #113
every species other than 11, 13, 22, 130 and 211 (e.g. all antiparticles and
the π⁰) was generated at −η half of the time. Special codes are
`22122212` for pp collisions, `2` and `21` for a uū or gluon pair, and
`211111` for a π⁺ and a π⁰ back to back in φ, each with the drawn energy and η.
The running modes `Detector_Response` and `TopoClustering_debug` used to
generate that pair instead of any species that is not in the list above; now
every mode generates the requested particle.

`macro/Pythia8/Electron_isotropic.in` shoots electrons (50 GeV, |η| < 2.5;
example values). Their relative energy at the calorimeter face,
`particle_calo_e / particle_e` for `particle_calo_reached` = 1, follows
exp(−X/X₀) of the material in front to leading order (`index 0` of a
[geantino scan](#geantino-material-scan-type_of_running-detector_geantino)).
With `Kill_particles_entering_calorimeter: true` the showers are not simulated,
which does not change these columns. The `Fiducial_cuts` also apply to the gun.

## Geantino material scan (`Type_of_running: Detector_Geantino`)

With `/generator/select particleGun` (`macro/Geant4Gun/geantino_scan.in`), each
event is one geantino from the origin. Another generator (HepMC, Pythia) stops
the run with status 1 when the run starts, before the ROOT output is opened
(issue #157: it wrote all-zero scan rows at η = φ = 0; issue #317: the check came
after an existing output had been replaced). Its direction is drawn uniformly in

```
/generator/geantino/eta -3 3                    # default -3 3; |eta| <= 10
/generator/geantino/phi 0 6.283185307179586     # rad, default 0 2*pi; |phi| <= 2*pi
```

using the run's random engine (reproducible with `--seed`). `phi 0 0` gives
the old fixed-azimuth scan. An invalid range (min > max, non-numeric, |eta| > 10, |phi| > 2π,
a malformed number such as `0.1.3`, or anything after the two bounds such as a unit `deg`, a third value or a `!`;
φ is always in rad) stops the run with status 1 (issues #199, #287); an inline
comment (`# ...`) after the bounds is allowed. The φ bound is exact:
`6.283185307179586`, the double nearest to 2π, is accepted, any larger value is
not (issue #287: up to 1e-9 rad more was accepted). The calorimeter transport cuts
(`Calorimeter_time_cut_ns`, `Kill_particles_entering_calorimeter`, the neutron
cut) do not apply to geantinos, so a scan always crosses the whole detector
(issue #200). `Out_Tree` then holds only:

| Branch | Type | Description |
|---|---|---|
| `geantino_init_eta`, `geantino_init_phi` | double | Direction of this event's geantino as sampled; replaying it with `eta x x` / `phi y y` gives the same path. Float before issue #198, which mapped distinct rays near a boundary to the same direction. |
| `geantino_radiation_length_layers`, `geantino_interaction_length_layers` | vector<float> | X/X0 and X/λ traversed, per layer: index 0 = every volume that is neither a calorimeter layer nor an iron gap (tracker, services, ID support, beam pipe), then the ECAL layers, the iron gap and the HCAL layers. |

Bin in `geantino_init_eta` to get φ-averaged maps. The tracker material is
strongly φ-dependent (cooling pipes, staves): at φ = 0 the tracker X0 at
|η| < 0.5 is 2.7× its φ average. The shipped scan configs
(`config_geantino_scan.json`, `config_geantino_scan_minbias_geometry.json`)
build the same geometry as `config_default.json` and `config_minbias.json`.
A cross-check of the scan with GeoModel's `gmgeantino` is described in
[gmgeantino.md](gmgeantino.md).

## Run-level trees

### `RunInfo` (one entry per run)

A file written by COCOA has one entry; a file merged with
`util/merge_outputs.py` has one per merged run, in the order of its events.

| Branch | Type | Description |
|---|---|---|
| `schema_version` | int | 2 for this document. |
| `cocoa_git_commit`, `cocoa_git_describe` | string | Commit of the COCOA build. |
| `cocoa_git_dirty` | int | 1 if tracked files had uncommitted changes at build time. |
| `geant4_version`, `root_version`, `pythia8_version` | string | Library versions. |
| `physics_list` | string | Geant4 physics list. |
| `command_line` | string | Full command line. |
| `config_path`, `config_json` | string | Path and verbatim content of the JSON config. |
| `macro_path`, `macro_text` | string | Path and verbatim content of the macro, byte for byte as read once before execution (also from a pipe such as `/dev/stdin`; before issue #180 the path was read again at the end, which lost piped macros and could record later edits). |
| `macro_applied` | string | Macro commands in the order they were applied, after the command-line overrides: the Pythia seed from `--seed`, the HepMC file from `--input` and the event count from `--nEvents`. Comments (from a word starting with `#`) and blank lines are dropped and words are separated by single blanks, as Geant4's macro reader does (issue #150). Nested macros are expanded: the commands of a `/control/execute` macro appear in its place, the `/control/execute` line itself does not (issue #309). |
| `output_path` | string | Output ROOT file as given. |
| `run_seed` | int64 | Random seed. |
| `run_key` | int64 | Identity of the run's inputs (issue #124): a 63-bit key from the MD5 of the configuration (parsed, without `Output_file_path`), the tracker geometry variation, the MD5 of an imported GDML tracker, the macro commands as applied (`macro_applied`: generator, input file, `first_event`, `beamOn`, the Pythia seed), `hepmc_events_md5` (HepMC input only, since issue #365), `calibration_md5` (since issue #102, so the same job has another key than before) and `run_seed`. A rerun of the same job has the same key, a job that differs in any of these a different one. See [Event keys and merging files](#event-keys-and-merging-files). |
| `hepmc_events_md5` | string | MD5 of the HepMC events this run reads: their records from the first `E` line to the end of the last event, each line ending in one newline, without blank lines, listing markers (`HepMC::...`) and carriage returns. It covers the events of this job only, not the whole file, so every shard of a file has its own. Empty for other generators and for HepMC input that is not a regular file (a pipe), which gives a warning in the log. Missing in files made before issue #365. |
| `root_random_seed` | uint32 | Seed of ROOT's `gRandom`, derived from `run_seed` (never 0) with the mapping of `root_random_seed_version`. `gRandom` drives the calorimeter noise, the sampling-fraction decision per step and track smearing and efficiency. Missing in files made before issue #31, where `gRandom` always started from ROOT's default seed (4357), so those quantities were the same random sequence in every job. Since #31 they differ from earlier files of the same `run_seed`. |
| `root_random_seed_version` | int | 2 since issue #257: run seeds 1 to 2³² − 1 have different ROOT seeds. Other run seeds (0, negative, 2³² and above) share them and give a warning in the log. Files with a `root_random_seed` but without this field have version 1, where two run seeds could give the same ROOT seed and so the same noise (e.g. 12158 and 16372). The mappings are in `include/Root_random_seed.hh` and, for both versions, in `util/validate_output.py`. The noise and smearing of a `run_seed` differ between the versions; to reproduce a version-1 file, use the COCOA commit in its `RunInfo`. |
| `n_events_requested` | int | `--nevents`; -1 if taken from the macro. (`--nevents 0` is a setup-only run that writes no ROOT file.) |
| `n_events_processed` | int | Number of events in this file. |
| `type_of_running` | string | `Type_of_running` from the config. |
| `geometry_fingerprint` | string | MD5 over all placed volumes (path, placement and solid parameters at full double precision, including the operands and operand transforms of Boolean solids and the vertices of tessellated solids; material name, density, state, temperature, pressure, mean excitation energy and element composition). Equal fingerprints mean identical geometries. Algorithm version `geometry_fingerprint_version`. |
| `geometry_fingerprint_version` | int | 2 since issue #171. Files without it have version 1, which wrote solid parameters at 6 significant digits and missed e.g. a Boolean cut or a mesh vertex moved by 0.1 µm. |
| `geometry_fingerprint_v1` | string | The fingerprint of the same geometry with the version-1 algorithm, to match files written before #171 (it equals their `geometry_fingerprint`). `util/compare_outputs.py` uses it automatically when one of the two files predates version 2. |
| `tracker_region_r_max_mm`, `tracker_region_abs_z_max_mm` | float | Extent of the tracker region. |
| `calorimeter_max_abs_eta` | float | Pseudorapidity reach of the calorimeter (`Max_eta_of_endcap_region`). |
| `truth_record_secondary_conversions`, `truth_record_conversion_secondary_photon_e_min_mev` | int, double | Effective conversion recording settings. |
| `truth_record_secondary_nuclear`, `truth_record_nuclear_secondary_hadron_ekin_min_mev`, `truth_record_nuclear_daughter_ekin_min_mev` | int, double, double | Effective nuclear-interaction recording settings. |
| `fiducial_pt_min_gev`, `fiducial_e_min_gev`, `fiducial_eta_max`, `fiducial_dr_cut` | double | Effective generator-level fiducial cuts, as applied. These, the truth-record thresholds and the calorimeter cuts below were float before issue #223, so that a tiny cut was recorded as 0 and a huge one as infinity. ΔR is computed in double precision too; a particle at exactly `dR_cut` is kept. |
| `magnetic_field_tesla` | float | Solenoid field. |
| `max_charged_track_length_in_field_mm` | double | `Geometry_definition.Max_charged_track_length_in_field_mm` (default 1000000, i.e. 1 km; 0 = no limit): a charged track is killed once its path inside the field volume exceeds this length. This stops low-momentum loopers, which otherwise circle for tens of kilometres in the vacuum of the tracker. Curling tracks that end physically (decay, capture, absorption) stay below a few hundred metres in minimum-bias events. The value used by the transport, in double precision (float before issue #194, which could record distinct limits as the same value and a tiny positive limit as 0). A configured number that is too small for a double (`1e-400`) stops the run, because it would be read as 0, i.e. as no limit (issue #289); this holds for every number in the configuration and in variation files. |
| `n_tracks_killed_field_length`, `killed_field_length_ekin_mev` | int64, double | Number of tracks killed by that limit in the run, and their summed kinetic energy at the kill (this and the other `killed_*_ekin_mev` were float before issue #222). |
| `n_tracks_killed_step_limit`, `killed_step_limit_ekin_mev` | int64, double | The same for the 100000-step limit, which applies to every track. |
| `calorimeter_cell_volumes` | int | `Geometry_definition.Calorimeter_cell_volumes`: 1 (default) if every calorimeter cell is its own placed volume, 0 for one volume per η ring. See [Calorimeter geometry and transport cuts](#calorimeter-geometry-and-transport-cuts). |
| `calorimeter_neutron_ekin_cut_mev`, `calorimeter_time_cut_ns`, `kill_particles_entering_calorimeter` | double, double, int | The calorimeter transport cuts (0 = off). |
| `n_tracks_killed_neutron_ekin`, `killed_neutron_ekin_ekin_mev` | int64, double | Neutrons killed outside the tracker region below `Calorimeter_neutron_ekin_cut_mev`, and their summed kinetic energy at the kill. |
| `n_tracks_killed_time`, `killed_time_ekin_mev` | int64, double | The same for tracks killed outside the tracker region after `Calorimeter_time_cut_ns`. |
| `n_tracks_killed_calorimeter_entry`, `killed_calorimeter_entry_ekin_mev` | int64, double | The same for particles killed on entering the calorimeter (`Kill_particles_entering_calorimeter`): the step crosses from outside into a calorimeter cell. |
| `n_tracks_killed_calorimeter_start`, `killed_calorimeter_start_ekin_mev` | int64, double | With the same option, particles that start inside a calorimeter cell and are stopped before their first step. Files without these fields count them, with their first step made, in `n_tracks_killed_calorimeter_entry` (issue #222). |
| `gen_weight_names` | string | Names of the values in `gen_weights` as a JSON list, e.g. `["nominal","scale_up"]`; `[]` without weights. HepMC2 names unnamed weights "0", "1", ... An event with other names than the first event stops the run (issue #112). |
| `n_generator_particles_lost`, `generator_particles_lost_e_mev` | int64, double | Sums of `gen_n_lost` and of the lost energies over the run (issue #61). |
| `n_calo_deposits_outside_cells`, `calo_deposits_outside_cells_mev` | int64, double | Energy deposits (Geant4 steps) in a calorimeter cell volume that map to no readout cell and are lost, and their energy after the sampling-fraction correction. Expected 0; before issue #103 steps starting on the \|η\| = 3 boundary of the endcap (and at η = +3 or φ = 2π exactly) were lost this way. Missing in older files. |
| `calibration_md5` | string | MD5 over the paths (as in `calibration_tables`) and the MD5 of all calibration tables, in that order, one `path=md5` line each. Equal for equal tables, wherever the job ran. COCOA reads the tables relative to the working directory, so an outdated copy there changes the results; before issue #102 the output did not show that. |
| `calibration_tables` | string | The tracking resolution and efficiency tables and the PFlow templates as read, as a JSON list of objects with `path` (relative to the working directory), `md5` and `text` (the full content; bytes that are not UTF-8 are replaced by U+FFFD). Written in every running mode, also where the tables are not applied: `Standard` tracks are not smeared (issue #29). |
| `calibration_paths` | string | Resolved absolute paths of the same tables, as a JSON list. Provenance only: `compare_outputs.py` and `merge_outputs.py` ignore it. |
| `use_inner_detector`, `use_detailed_tracker_material`, `use_id_support` | int | Geometry switches. |
| `layer_backing_material`, `layer_backing_thickness_mm` | string, float | Material actually placed behind every silicon layer and disk (after a variation's `material_override`/`density_scale`), and its thickness; empty and 0 when COCOA builds no backing (no inner detector, or a tracker imported with `Tracker_gdml`, whatever the imported volumes are called, issue #202). |
| `tracker_layout` | string | Layout of COCOA's own tracker, `toy` or `lhc_like` (`Geometry_definition.Tracker_layout`, [tracker_layouts.md](tracker_layouts.md)); empty with `Tracker_gdml`. |
| `tracker_gdml_file`, `tracker_gdml_md5`, `tracker_gdml_volumes`, `tracker_gdml_name_prefix` | string | Tracker imported from a GDML file (`Geometry_definition.Tracker_gdml`, [gdml_tracker.md](gdml_tracker.md)): resolved path, MD5 of the file, the placed volumes (comma-separated) and the name prefix; empty with COCOA's own tracker. |
| `tracker_gdml_placements_checked`, `tracker_gdml_placements_overlapping` | int | Overlap check inside the imported volumes (`Check_Geometry_overlap`): number of placements checked, each once per distinct mother volume, and how many of them overlap another placement or stick out of their mother. −1 if no check was made (option off, or COCOA's own tracker). Overlaps there do not stop the run, see [gdml_tracker.md](gdml_tracker.md). The validator compares them with the run's configuration. Missing in files from before issue #341. |
| `geometry_variation_name` | string | `name` of the tracker geometry variation; `nominal` if none is given. |
| `geometry_variation_source` | string | Where the variation was read from: the file given by `--geometry-variation` or `Tracker_geometry_variation`, or `<config path> (Tracker_geometry_variation)` for an inline object; empty if none is given. |
| `geometry_variation_json` | string | The variation as read, as compact JSON; empty if none is given. |
| `start_time_utc`, `end_time_utc`, `host` | string | Run timestamps (ISO 8601) and host name. |

### `Materials` (one entry per Geant4 material)

| Branch | Type | Description |
|---|---|---|
| `material_idx` | int | Index used by `*_material_idx` columns. |
| `name` | string | Material name. |
| `density_g_cm3` | float | Density. |
| `x0_mm`, `lambda_mm` | float | Radiation length and nuclear interaction length. |
| `z_eff`, `a_eff_g_mol` | float | Mass-fraction-weighted mean Z and A (the same definition as ROOT's `TGeoMixture`). |

### `Volumes` (one entry per logical volume)

| Branch | Type | Description |
|---|---|---|
| `volume_idx` | int | Index used by `*_volume_idx` columns. |
| `name` | string | Logical volume name. |
| `material_idx` | int | Row in `Materials`. |
| `in_tracker` | int | 1 if the volume belongs to the tracker region. |

## Event keys and merging files

`(run_key, event_id)` identifies an event across files (issue #124).
`(run_seed, event_id)`, documented as the key before, is not unique: shards of
one HepMC file run with the same seed (`first_event` 0 and 2, say) both number
their events from 0. `run_key` differs between them because their
`macro_applied` differs. Two files with the same `run_key` come from the same
inputs: reruns of one job, which contain the same events if the COCOA version is
the same. HepMC input enters with its path as given in the macro and with the
content of the events the job reads (`hepmc_events_md5`, issue #365), so jobs that
stage different files under one name have different keys. COCOA reads these events
once more at the start of the run for this, but not the rest of the file. HepMC
input from a pipe enters only by path. The calibration
tables and an imported GDML tracker enter by content. Nested macros
enter through their commands, which `macro_applied` lists (issue #309).

The `*_material_idx` and `*_volume_idx` columns index the `Materials` and
`Volumes` tables of their own file. ROOT's `hadd` concatenates these tables, so
in a file merged with `hadd` the indices no longer identify one row, and with
different geometries they point to different volumes.
`util/validate_output.py` fails on such a file. Merge files with

```bash
python3 util/merge_outputs.py merged.root shard_*.root
```

It merges only files with the same event trees, the same `RunInfo` fields (names and types) and the same geometry
(`geometry_fingerprint`, identical `Materials` and `Volumes`), all with
`run_key`. The names of the generator weights (`gen_weight_names`) must be the
same, in the same order, in all runs (issue #112). In each input, `material_idx` and `volume_idx` must number the
rows of their tables from zero without gaps or repeats. A plain `hadd`
therefore fails even as the only input. Where `High_Tree` is present, it
must have as many entries as `Low_Tree` because the rows correspond by
position. Every event must belong to a `RunInfo` row of its file, and
`(run_key, event_id)` must be unique across the inputs, so the same run given
twice is rejected. The output holds the events and `RunInfo` rows of all
inputs in the given order and `Materials` and `Volumes` once. Other `RunInfo`
differences (configuration, calibration tables, COCOA commit) are reported but do not stop the
merge. For each event, `util/validate_output.py` uses the generator, truth
graph setting and secondary photon conversion threshold of the `RunInfo`
row identified by its `run_key`.

Jobs with HepMC input have another `run_key` than before issue #365; the keys of
other jobs did not change. Files from before #365 identify HepMC input by path
only: two of them with the same `run_key` can hold different events if different
inputs were staged under one relative name, which their `particle_*` rows or
generator records show. The merger rejects such files, and it does not mix older
files with newer ones because their `RunInfo` fields differ. Rerun the jobs to merge
them; do not edit the keys. `compare_outputs.py` reports `run_key` as a difference
between files from before and after #365 with HepMC input; add `--ignore run_key`.

## Configuration keys

`Type_of_running` selects what is simulated and written: `Standard` (default
when the key is absent; the tables of this document), `Detector_Response`,
`Detector_Geantino` (material scan, below), `TopoClustering_debug`,
`PFlow_debug` or `PFlow_debug_E_p_template`. Any other value stops the run with
status 1 before an event is simulated (issue #114: an unknown value wrote only
`event_id` and `run_seed`, with status 0).

`PFlow_debug_E_p_template` writes the input of the particle-flow templates, one row per
charged pion with a usable track that deposited more than 20 % of its energy:
`pion_in_tracks_list` (row in `track_*`), `pion_pt`, `pion_eta`, `E_div_p_template`
(energy of the clusters within ΔR < 0.4 of the track, divided by its momentum) and
`LHED` (as `track_lhed`). Before issue #32 the last two were one number per event (type
`float`): the value of the last pion, with the E/p of the earlier pions partly added.

```jsonc
"Fiducial_cuts": {
    "pt_min_gev": 0.5,   // stable generator particles below this pT are not simulated
    "e_min_gev": 0.0,    // stable generator particles below this energy are not simulated
    "eta_max": 3.0,
    "dR_cut": -1
},
"Truth_record": {
    "Record_secondary_conversions": true,
    "Conversion_secondary_photon_e_min_mev": 100,
    "Record_secondary_nuclear_interactions": true,
    "Nuclear_secondary_hadron_ekin_min_mev": 300,
    "Nuclear_daughter_ekin_min_mev": 0
}
```

The values shown for `Truth_record` are the defaults used when the block is absent.

The fiducial cuts act on the generator's stable final-state particles, not on
the ancestors that replace particles produced outside the tracker region (see
`particle_*`). They remove a large part of a minimum-bias event: at
`pt_min_gev = 0.5`, 73 % of the final-state particles and 38 % of their energy
at |η| < 3, and about 85 % of the primary-photon conversions in the tracker
(1.7 instead of 10.8 per event at r ≤ 1100 mm; issue #47). Without the cut the
simulation takes about 2.2 times as long per event. The per-event `gen_*`
branches record the removed fraction.

### Tracker layout

`Geometry_definition.Tracker_layout` selects `toy` (default) or `lhc_like`, a
CMS/ATLAS-like tracker with services, realistic material composition and
endcap layout; see [tracker_layouts.md](tracker_layouts.md). `lhc_like` needs
`Use_detailed_tracker_material`, uses a tracker-module mixture as layer backing
(so `Layer_backing_material` is rejected) and defaults to 3.5 mm backing.

### Tracker iron and layer backing (issue #82)

```jsonc
"Geometry_definition": {
    "Use_ID_support": false,              // iron ID support between tracker and calorimeter
    "Layer_backing_material": "G4_C",     // NIST material behind every silicon layer and disk
    "Layer_backing_thickness_mm": 4.25    // [0.001, 9]; with the detailed tracker at most ≈ 4.68
}
```

Without the two backing keys every layer and disk has 350 µm of iron behind it
(0.020 X0) and the geometry is unchanged. Each key falls back on its own, so
omitting one keeps the other: `Layer_backing_material` alone keeps 350 µm,
`Layer_backing_thickness_mm` alone keeps iron (with `Tracker_layout`
`"lhc_like"`: the tracker-module mixture). An explicit `null` is an error,
not a way to omit a key (issue #204). Below 1 µm the inner and outer surfaces of
a backing are not distinct at Geant4 precision (issue #205). The paper-1 configuration
(`config_minbias.json`, and `config_geantino_scan_minbias_geometry.json` for its
material scan) uses no ID-support iron and 4.25 mm of carbon (`G4_C`, 2.0
g/cm³), which has the same X0 per layer as 350 µm of iron (4.25/213.49 vs
0.35/17.575 mm, −0.04 %). Carbon at 350 µm would remove two thirds of the
tracker X0. Volumes behind the backing (the detailed carbon supports, cooling
pipes and endcap carbon disks) move outwards by the extra thickness, and the
front-end board rings at the barrel ends widen by it so that they still reach
the services; the field volume and the ID-support positions do not change. The
backing volumes keep their names (`Inner_trkPix_LV_iron`, `Cone_Gap`), whatever
the material. Every volume the backing moves is checked for overlaps when the
geometry is built, independent of `Check_Geometry_overlap`. With the detailed
tracker the front-end boards behind the outermost strip layer reach the cable
bundle (r = 1010 mm) above about 4.68 mm, which stops the run with an overlap
error.

### Tracker from a GDML file (issue #121)

`Geometry_definition.Tracker_gdml` (`file`, `volumes`, `name_prefix`) replaces
COCOA's tracker with volumes read from a GDML file, e.g. the CMS Phase-1
tracker (`config_cms_tracker.json`). See [gdml_tracker.md](gdml_tracker.md).

### Calorimeter geometry and transport cuts

```jsonc
"Geometry_definition": {
    "Calorimeter_cell_volumes": true,            // false: one volume per eta ring (faster)
    "Calorimeter_neutron_ekin_cut_mev": 0,       // 0 = off; e.g. 1
    "Calorimeter_time_cut_ns": 0,                // 0 = off; e.g. 500
    "Kill_particles_entering_calorimeter": false // tracker-only samples
}
```

All four are speed options; the defaults keep the previous behaviour.

**Geometry.** The calorimeter cell of a deposit is computed from the step
position (`SteppingAction::CellIndex`); the volume only gives the layer. Each
cell is nevertheless a placed volume, a φ wedge whose η boundaries are planes
through the origin: about 10⁵ boolean solids in one mother volume. Half of all
steps in minimum bias are φ-cell boundary crossings, and building the
navigation voxels takes about a minute per job. With
`Calorimeter_cell_volumes: false` every layer is built from one full-φ volume
per η ring instead (barrel: a `G4Polycone` between the two projective cones of
the ring; endcap: a full-φ `G4Cons`). The material and the readout are the
same: the planar η boundaries of the wedges match the cones only in the middle
of a wedge, so the two geometries differ by at most a fraction 1 − cos(Δφ/2)
of a ring's height (10⁻⁴ for 256 φ cells), and a geantino scan gives the same
X0 and λ per layer. A 30-event minimum-bias job is about 3 times faster
(start-up 61 → 7 s, transport 1.8 times faster) and needs 0.6 instead of
2.7 GB.

The cell-level fluctuations change, however. COCOA emulates the sampling
fraction per Geant4 step: a deposit is kept with probability
`SamplingFraction_*` and scaled by its inverse. Without the φ boundaries there
are 22 % fewer steps, so the deposits are sampled more coarsely. In 600
minimum-bias events, compared with a run that differs only in the Geant4
random sequence, the summed ECAL, HCAL and topo-cluster energies and all
tracker observables agree within their uncertainties (< 1 %), but 1 % fewer
ECAL and 3.5 % fewer HCAL cells have a deposit, the median deposit per cell
is 3 % higher, and the topo-cluster energy spectrum differs (KS p = 0.004).
Neither geometry is more physical in this respect: the fluctuations follow the
Geant4 step boundaries in both. The exported geometry (JSON, GDML, `Volumes`,
`geometry_fingerprint`) contains the rings instead of the cells.

**Transport cuts.** Outside the tracker region (calorimeter, hall), neutrons
below `Calorimeter_neutron_ekin_cut_mev` and every particle after the global
time `Calorimeter_time_cut_ns` are killed. In minimum bias, neutrons take 65 %
of the tracking time, those below 1 MeV alone 40 %, while their energy mostly
arrives after hundreds of nanoseconds, outside the integration time of a real
calorimeter readout. With 1 MeV and 500 ns, transport is 2.1 times faster
(1.6 times on top of `Calorimeter_cell_volumes: false`).
The tracker truth (conversions, nuclear interactions, X0 traversed) and the
calorimeter-face columns are unchanged, but the calorimeter loses the late
part of hadronic showers: in 600 minimum-bias events 22 % fewer HCAL cells
have a deposit, and the HCAL energy is 1–5 % lower. Both cuts are off by
default. None of the calorimeter cuts applies to geantinos (issue #200).

`Kill_particles_entering_calorimeter: true` kills every particle when it enters
a calorimeter cell, after the truth record has stored the calorimeter-face
state (`particle_calo_*`, `conv_el_calo_*`, `nucl_dau_calo_*`). Such a primary
ends in the calorimeter volume it entered (`particle_end_in_tracker` 0,
`particle_end_*` at the calorimeter face, `particle_end_process_type` 1), and
`particle_eta/phi_extrap_calo` give its entry point. No electronic noise is
added, so the calorimeter tables are empty. A primary that
starts in a calorimeter cell is stopped before its first step: it
ends where it starts (`particle_end_process_type` −1, `particle_track_length`
0, `particle_calo_reached` 0), and `RunInfo` counts it separately in
`n_tracks_killed_calorimeter_start`, not as an entry (issue #222). Since issue
#48 generator particles produced beyond the tracker region are replaced by
their ancestors, so this happens only for a vertex on the calorimeter face
itself. This is
meant for samples used only for tracker
truth: together with `Calorimeter_cell_volumes: false`, a 30-event
minimum-bias job takes 7 instead of 137 s, mostly start-up.
Particles that would have scattered back from the calorimeter into the
tracker are missing.

The killed tracks are counted in `RunInfo` (`n_tracks_killed_*`).

Every key of the run configuration is checked against the keys COCOA reads
(`ConfigSchema` in `src/Config_reader_func.cc`). An unknown key, for example a
typo such as `pt_min` for `pt_min_gev`, stops the run with
`COCOA: fatal error: configuration ...: unknown key 'Fiducial_cuts.pt_min' (did you mean 'pt_min_gev'?)`
instead of silently falling back to the default. An explicit `null` anywhere in
the configuration, also in arrays and nested objects, is rejected with its path
(e.g. `'Geometry_definition.Layer_backing_material' is null; omit the key to use
its default`), since the reader cannot tell it from an omitted key (issue
#204). Every value is also checked for its type before it is used (true/false,
number, integer, string or a list of these; `ConfigTypes` in
`src/Config_reader_func.cc`), e.g. `'Fiducial_cuts.pt_min_gev' must be a number,
got an object` (issue #179: such a value aborted COCOA). Invalid JSON is reported the same way. The tracker geometry variation is validated by its own reader.

Some values are also checked against each other before the geometry is built,
with the key and what was expected in the message:

- `Jet_parameters.algorithm` must be `kt_algorithm`, `cambridge_algorithm` or
  `antikt_algorithm`, and `recombination_scheme` one of `E_scheme`,
  `pt_scheme`, `pt2_scheme`, `Et_scheme`, `Et2_scheme`, `BIpt_scheme`,
  `BIpt2_scheme`, `WTA_pt_scheme` or `WTA_modp_scheme` (issue #83: a misspelled
  name gave kt or the E scheme silently). `genkt_algorithm`,
  `ee_genkt_algorithm` (they need an exponent), `ee_kt_algorithm` (no radius)
  and `external_scheme` (needs a recombiner) are not supported; they used to
  fail at the first event. Without the keys, as in the test configurations
  without `Jet_parameters`, kt and the E scheme are used as before.
- `SamplingFraction_ECAL` and `SamplingFraction_HCAL` must be in [1e-9, 1].
  A deposit is kept with this probability and scaled by its inverse, so a
  fraction of 2 halved the signal and a fraction of 0 or below removed it
  (issue #126). The lower bound is just above the smallest random number drawn
  (2^-32 ≈ 2.3e-10), below which no deposit would ever be kept.
- `Detector_granularity.Number_of_pixels_*` and `Noise_in_*` need one entry per
  layer of `Width_of_ECAL_layers_in_X0` / `Width_of_HCAL_layers_in_Lambda_int`
  (at least one layer per system). With `Use_high_granularity`, the
  `High_Granularity_detector` lists need one list of sublayers per layer, with
  as many widths as pixel counts (issue #162: lists of different length read
  past the end of a vector or stopped with a bare `vector::_M_range_check`).
- `ECAL_material_mixing_in_volume_proportion` / `HCAL_...` need one proportion
  ≥ 0 per name in `Material_for_ECAL` / `Material_for_HCAL` and a positive
  sum (issue #162: `[4.6]` for `["Liquid_Argon", "G4_Pb"]` silently dropped
  the lead, 1.390 instead of 3.451 g/cm³). Only the ratios matter: `[1, 1]`
  and `[1e300, 1e300]` give the same mixture. A name may be listed only once
  per mixture. Every name that is not a Geant4 NIST material needs one
  `[Z, A in g/mole, density in g/cm³]` entry in
  `Characteristic_of_custom_material_for_*`, in the order of the names; a
  custom ECAL material used again for the HCAL needs none there. Z must be in
  [1, 92] (Geant4 has no bremsstrahlung data above, and transport can hang or
  abort), A positive and the density at least 1e-25 g/cm³, the minimum Geant4
  supports.

## Geometry export

With `Save_geometry_json` / `Save_geometry_gdml`, the geometry is written to
`Geometry_json_path` / `Geometry_gdml_path` if set, otherwise next to the output
ROOT file as `<output without .root>.geometry.json` / `.geometry.gdml`. The
output path includes a `--output` override. If neither path is available COCOA
stops with an error. An existing GDML file at the target path is replaced.

The geometry JSON (`format: cocoa_geometry_material_dump_v3`) lists every placed
volume with its global placement (object rotation, i.e. the rotation applied to
the volume) and its material, including `z_eff`, `a_eff_g_mol` and the element
composition.

## Process codes

| Type | Subtype | Process |
|---|---|---|
| 1 Transportation | 91 | left the world volume |
| 2 Electromagnetic | 11 | Rayleigh scattering |
| 2 Electromagnetic | 12 | photoelectric effect |
| 2 Electromagnetic | 13 | Compton scattering |
| 2 Electromagnetic | 14 | γ → e⁺e⁻ conversion |
| 2 Electromagnetic | 2, 3 | ionisation, bremsstrahlung |
| 4 Hadronic | 111 | hadronic elastic |
| 4 Hadronic | 121 | hadronic inelastic |
| 4 Hadronic | 131 | capture |
| 4 Hadronic | 141 | fission |
| 4 Hadronic | 151 | capture at rest |
| 6 Decay | 201 | decay |

## Common selections

- **Primary photons:** `particle_pdgid == 22`.
- **Primary photons that converted (anywhere):** additionally
  `particle_end_process_type == 2 && particle_end_process_subtype == 14`; the
  conversion point is `particle_end_{x,y,z}`, the photon energy there `particle_end_e`.
- **Conversions inside the tracker with their legs:** rows of `conv_vtx_*`; the
  photon is a primary if `conv_vtx_in_particle_idx >= 0`; the legs are
  `conv_el_*[conv_vtx_ep_idx]` and `conv_el_*[conv_vtx_em_idx]`.
- **Nuclear interactions of primary hadrons:** rows of `nucl_vtx_*` with
  `nucl_vtx_in_particle_idx >= 0`; their daughters are the `nucl_dau_*` rows with
  `nucl_dau_vtx_idx` equal to the vertex row.
- **Dalitz decays (π⁰/η → γe⁺e⁻) of generator particles:** there is no separate
  table; use the truth graph (`Save_truth_particle_graph` true, HepMC/Pythia
  input). A Dalitz candidate is a `node_*` row with `node_pdg_id` 111 (or 221)
  that has exactly one e⁺ (−11) and exactly one e⁻ (11) child through
  `node_edge_start → node_edge_end`. The decay vertex is `node_dec{x,y,z}` of the
  parent, and the legs' `particle_*` rows are their `node_final_state_idx` (−1 if
  a leg was not passed to Geant4). With `a` read by
  `uproot.open(path)["Out_Tree"].arrays(library="ak")`:

  ```python
  import collections
  import numpy as np


  def dalitz_candidates(a, ev):
      """Graph-level π⁰/η Dalitz candidates of event ev.

      Returns (candidates, skipped). Each candidate is (parent node, decay
      vertex, particle_* rows of the e+ and the e-). skipped lists parent nodes
      with e± children that are not exactly one e+e- pair, e.g. a double Dalitz
      decay π⁰ → e+e-e+e- or a pair with one leg outside the acceptance.
      """
      pdg = a["node_pdg_id"][ev]
      children = collections.defaultdict(list)
      for start, end in zip(a["node_edge_start"][ev], a["node_edge_end"][ev]):
          children[start].append(end)
      candidates, skipped = [], []
      for m in np.flatnonzero((pdg == 111) | (pdg == 221)):
          ep = [c for c in children[m] if pdg[c] == -11]
          em = [c for c in children[m] if pdg[c] == 11]
          if len(ep) == 1 and len(em) == 1:
              vertex = (a["node_decx"][ev][m], a["node_decy"][ev][m], a["node_decz"][ev][m])
              rows = [a["node_final_state_idx"][ev][c] for c in (ep[0], em[0])]
              candidates.append((m, vertex, rows))
          elif ep or em:
              skipped.append(m)
      return candidates, skipped
  ```

  `tests/test_dalitz_recipe.py` runs this code block on generated events.
  Measured in 14 TeV minimum bias (`config_minbias.json` with
  `pt_min_gev = 0`, issue #91), as yields of this selection: 0.31 π⁰ candidates
  per event without and 0.32 with beam spot; for all of them both legs are in
  `particle_*` and the links are consistent. (These numbers were measured with
  an earlier version that accepted any number of e⁺ and e⁻ children; double
  Dalitz decays have a branching ratio of 3.4 × 10⁻⁵, so the difference is
  negligible.) Things to know:
  - Select on the e⁺e⁻ pair, not on all three children: the graph holds only
    particles passed to Geant4 and their ancestors, so the photon child is
    missing when it is outside the generator acceptance (about 10 % of the
    decays).
  - A candidate is a graph-level selection, not proof of the exclusive decay
    γe⁺e⁻: the acceptance cuts can remove further leptons of the same decay, so
    a double Dalitz decay with one pair outside the acceptance looks like a
    single pair. Parents with more than one e⁺ or e⁻ child are returned in
    `skipped` rather than paired arbitrarily.
  - The parent is the nearest *recorded* ancestor, which need not be the meson
    that decayed. If a π⁰ decays within 1 nm of its own production point
    (cτ ≈ 25 nm, so a few per cent of slow π⁰), the graph omits it; for a π⁰
    from η → 3π⁰ the pair is then attributed to the η (`node_pdg_id` 221). If
    an η is produced and decays within 1 nm,
    the η is omitted and its pair hangs from the next ancestor, so the
    selection finds no candidate. For the actual decaying meson or an inclusive
    efficiency, compare with the full generator history.
  - The legs are soft (median pT ≈ 70–80 MeV). With `pt_min_gev = 0.5`, as in
    `config_minbias.json`, only about 1 % of the pairs keep both legs (#47); use
    `pt_min_gev = 0` for Dalitz studies.
  - Only decays done by the generator are covered. A π⁰ produced and decayed by
    Geant4 (e.g. in a hadronic interaction in the material) is not recorded.
  - An edge points to the nearest recorded ancestor. A particle whose generator
    parent flew less than 1 nm (e.g. leptons from short-lived resonances) hangs
    from the beam node, so not every prompt e± has a π⁰ parent (175 of 200
    prompt e± in the sample above did).
  - η → γe⁺e⁻ is rare (branching ratio 0.7 %, none in 400 events).

## Changes from schema version 1

| Version 1 | Version 2 |
|---|---|
| `primary_photon_*` (16 branches) | `particle_*` rows with `particle_pdgid == 22`; see the mapping below. |
| `nucl_int_*` (one row per daughter of a primary hadron) | `nucl_vtx_*` (one row per interaction) and `nucl_dau_*` (daughters). |
| `conv_el_primary_photon_idx` | `conv_vtx_in_particle_idx[conv_el_vtx_idx]` |
| `conv_el_prod_{x,y,z}` | `conv_vtx_{x,y,z}[conv_el_vtx_idx]` |
| `conv_el_*` only for primary photons | also secondary photons above threshold |
| `cell_conv_el_idx` only primary-photon legs | outermost recorded leg, which can also be a secondary-photon leg (see `conv_el_*`) |
| truth-graph edges with duplicates | each edge once |
| no run metadata | `RunInfo`, `Materials`, `Volumes`, `event_id`, `run_seed` |

Mapping of the former photon branches:

| `primary_photon_*` | Version 2 |
|---|---|
| `particle_idx` | the `particle_*` row itself |
| `track_id` | `particle_g4_track_id` |
| `energy`, `eta`, `phi`, `prod_{x,y,z}` | `particle_e`, `particle_eta`, `particle_phi`, `particle_prod_{x,y,z}` |
| `end_{x,y,z}`, `path_length` | `particle_end_{x,y,z}`, `particle_track_length` |
| `converted` | `particle_end_process_type == 2 && particle_end_process_subtype == 14` |
| `termination_process_type`, `_subtype` | `particle_end_process_type`, `_subtype` |
| `track_status` | dropped (always 2, "stop and kill", at the end of a track) |

## Validation tools

- `util/validate_output.py FILE.root [--tree TREE] [--strict]` checks a file
  against this document:
  - every table of the event tree (`particle`, `conv_*`, `nucl_*`, `node`,
    `cell`, `track` incl. `track_{x,y,z}_layer_<i>`, `topo`, `pflow`,
    `supercluster`, the jet tables) has equal lengths within the table, and
    every index branch is in range: links between truth tables, `cell_*` →
    `particle_*`/`conv_el_*`/`pflow_*`, `cell_topo_idx` (1-based topo label),
    `track_parent_idx` (→ `particle_*`, plus conversion legs; a particle may
    only point at its own track, and the track of a particle must be the one
    it points at; at most one track per particle or leg, a charged particle,
    and its PDG ID in `track_pdgid`), graph edges,
    `particle_to_node_idx` (graph nodes: cells, then tracks), jet constituents,
    supercluster members (`supercluster_N` of them, a seed track, and as partner
    only the other leg of the same conversion), and `*_material_idx`/`*_volume_idx` → `Materials`/`Volumes`;
    the material of a vertex or end state is its volume's material
    (`Volumes.material_idx`), truth vertices lie in tracker volumes and
    `particle_end_in_tracker` agrees with `Volumes.in_tracker`; nuclear
    subtypes are 121, 131 or 141; incoming Geant4 track IDs are positive and
    a primary's equals its `particle_g4_track_id`; no truth-graph edge ends
    at a root: `node_isfinal` 4, no production vertex, or `node_is_root` 1;
    both columns of every edge pair (and `particle_to_node_idx`/`_weight`)
    are present or both absent; `track_{x,y,z}_layer_<i>` exists for every
    calorimeter layer of the tree; `node_idx` is the row number; `cell_layer` is
    below the configured number of layers (sublayers in `High_Tree`, read from
    `RunInfo.config_json`);
  - a missing table or column that a check needs is a failure that names it;
    only the checks that need it are skipped, also for a column whose number of
    rows differs from the rest of its table, and for a link (a column of row
    numbers) that is not stored as integers, also without any entry, or a column
    with another nesting (e.g. one value per event). `supercluster_*` must exist if the
    run has `Do_superclustering`. `particle_calo_*`, `gen_*` and
    `run_key` may be absent (older files), but not in part;
  - the run-level trees, and `run_seed` of every event against `RunInfo`;
    every `RunInfo` field has a value in every row; `root_random_seed` is the one
    that belongs to `run_seed`, and exists in every file with a `run_key`;
    `calibration_*` all or none (files from before #102), with the MD5 values
    that belong to the recorded tables; `hepmc_events_md5`, if present (files
    since #365), is 32 hex digits or empty, and empty for generators other than
    `hepmcAscii`;
    `geometry_fingerprint` always, `geometry_fingerprint_version` and `_v1`
    both or neither (files from before #171), and both if there is a `run_key`;
    the version is 2 and the digests have 32 hex digits in every row; in a file with several `RunInfo` rows (merged), the same three values in
    all rows, every event's `run_key` in a row, `event_id` 0..n-1 within each
    run and unique `(run_key, event_id)`; a file merged with `hadd` fails
    because its `Materials` and `Volumes` are repeated;
  - whether a truth graph is expected follows from the run (`config_json`,
    and the last `/generator/select` in `macro_applied`): without
    `Save_truth_particle_graph` all `node_*` are empty and every
    `particle_truth_node_idx` is -1, whatever the generator; with it and HepMC
    or Pythia input `node_*` exists and every particle has a node, also in an
    event whose graph is missing; particle-gun runs are exempt. `config_json` is
    read as COCOA reads it (comments and trailing commas allowed); if it is
    missing or cannot be read, that is a failure;
  - the tables and columns that the run's `Type_of_running` writes (issue #363:
    the truth tables were required in every mode). For `Detector_Geantino`: |η| ≤ 10
    and |φ| ≤ 2π, one value per calorimeter layer plus two in both length columns,
    all finite and ≥ 0. A ray through a gap can have no material at all;
  - tracks with `track_in_acceptance` 1 are possible in the configured detector
    (issue #363): finite perigee parameters; projections on the calorimeter
    layers (radii from `config_json` and `Materials`), all in the barrel or all in
    one endcap, on a line that leaves the tracker region there; and, for tracks
    without smearing (`Standard`), `track_qoverp` equal to q/p of the particle or
    conversion leg and |`track_d0`| not larger than the distance of the production
    vertex from the beam axis. `RunInfo.magnetic_field_tesla` is the configured field. Other tracks can have placeholders
    (−10⁷ for the perigee, −10⁶ for a projection) and are not checked. Tracks of
    multiply charged particles (#362) and tracks that curl up in front of the
    calorimeter (#10) are known defects, checked separately from the others.
    The sign and the value of `track_z0` are not checked (#361);
  - physics consistency of the truth record, e.g. leg energies sum to the
    photon energy, the legs of a conversion are e⁺e⁻ or (triplet) e⁺e⁻e⁻, the
    conversion point of a primary photon equals its `particle_end_*`, an
    unscattered photon reaches the calorimeter with its production energy,
    calorimeter-face points lie on the finite tracker-region cylinder (barrel
    with |z| ≤ z_max, or endcap with r ≤ r_max) and within the calorimeter
    acceptance, finite kinematics with `particle_pt` ≥ 0.
  
  Checks that fail because of a defect with an open issue (`KNOWN_DEFECTS`) are
  reported as `KNOWN (#issue)` and do not change the exit status unless
  `--strict` is given. The default tree is `Out_Tree`, or `Low_Tree` for high
  granularity; `--tree High_Tree` checks the high-granularity tree, which has
  only `cell_*`, `track_*` and graph branches of its own, against the tables of
  `Low_Tree`. If the row counts of the other tree are missing or for another
  number of events, that is a failure and only the links to it are skipped.
- `util/compare_outputs.py REFERENCE.root CANDIDATE.root [--ignore NAME ...]`
  compares two files made with the same configuration and seed (`--ignore`
  names event-tree branches or `RunInfo` fields that are not compared):
  - common branches event by event, including their type; a branch of the
    reference missing in the candidate is a difference, a new branch is
    reported;
  - truth-graph edges per event as multisets, after checking the endpoints and
    that every further `node_edge_*` column, also one that only one file has,
    has one value per edge (NaN equals NaN);
  - `Materials` and `Volumes` completely, and `RunInfo` except for provenance
    (host, times, paths, git commit, command line) and the output paths in the
    configuration. The configuration is read as COCOA reads it (comments are
    allowed and do not count, `true` is not 1); a `config_json` that is not a
    JSON object is a difference that names the row and the file.
  
  Against a schema-1 reference it also checks the former `primary_photon_*`
  and `conv_el_*` branches against their schema-2 replacements. It checks that
  a cell with a schema-1 `cell_conv_el_idx` keeps it or now points to a
  secondary-photon leg, and that a newly attributed cell points to a
  secondary-photon leg. The links this mapping uses (`primary_photon_particle_idx`,
  `conv_el_vtx_idx`, `conv_vtx_in_particle_idx`, `cell_conv_el_idx`) are
  checked per event first; an out-of-range or negative link (other than the
  allowed −1), or one not stored as integers, is reported as `invalid link: …`,
  a column with another number of rows than its table as `row count: …`, one
  without one value per row as `shape: …`, and the checks that need it are
  skipped. Every `primary_photon_particle_idx` must point to a photon (`particle_pdgid` 22). It compares edges as sets,
  because schema 1 stored duplicates. This needs `node_idx`: with
  `--ignore node_idx` only the endpoints are checked, and the comparison is
  reported as skipped. Events in which schema 1 linked a node outside the
  particle table are skipped in the check of `node_final_state_idx`.
  The branches schema 2 changed or removed on purpose are handled by this mapping; `--ignore` also skips the mapping checks that
  need an ignored branch, and a link that only such checks use.

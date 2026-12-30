#ifndef __CONFIG_READER_VAR_H__
#define __CONFIG_READER_VAR_H__

#include <string>
#include <utility>
#include <vector>
#include "G4NistManager.hh"
#include "TrackerGeometryVariation.hh"

struct Geometry_definition
{
    int kMaxPixel;
    int kNLayers;
    // int Low_kNLayers;
    std::vector<std::vector<long double>> layer_noise_ECAL;
    std::vector<std::vector<long double>> layer_noise_HCAL;
    std::vector<long double> layer_noise;

    std::vector<std::vector<long double>> layer_deta_ECAL;
    std::vector<std::vector<long double>> layer_deta_HCAL;
    std::vector<long double> layer_deta_flatten;

    std::vector<std::vector<long double>> layer_dphi_ECAL;
    std::vector<std::vector<long double>> layer_dphi_HCAL;
    std::vector<long double> layer_dphi_flatten;

    std::vector<std::vector<long double>> layer_inn_radius_ECAL;
    std::vector<std::vector<long double>> layer_inn_radius_HCAL;
    std::vector<long double> layer_inn_radius_flatten;

    std::vector<std::vector<long double>> layer_mid_radius_ECAL;
    std::vector<std::vector<long double>> layer_mid_radius_HCAL;
    std::vector<long double> layer_mid_radius_flatten;

    std::vector<std::vector<long double>> layer_out_radius_ECAL;
    std::vector<std::vector<long double>> layer_out_radius_HCAL;
    std::vector<long double> layer_out_radius_flatten;

    std::vector<std::vector<int>> number_of_pixels_ECAL;
    std::vector<std::vector<int>> number_of_pixels_HCAL;
    std::vector<int> number_of_pixels_flatten;

    std::vector<std::vector<long double>> resolution_width_of_ECAL_layers_in_X0;
    std::vector<std::vector<long double>> resolution_width_of_HCAL_layers_in_Lambda_int;
};
struct Graph_construction
{
    std::vector<int>   max_samelayer_edges;  // how many nearest neighbors to create for cells in each layer
    std::vector<float> max_dr;               // dr range wherein we consider neighbors (same layer)
    std::vector<int>   max_interlayer_edges; // how many edges a cell can have to cells in other layers
    int                max_layer_sep;        // max number of layers that interlayer edges can span
    std::vector<int>   max_celltrack_edges;  // how many nearest cells in each layer to connect to a track
    std::vector<float> max_celltrack_dr;     // dr range wherein we consider track-cell connections, per layer
};
struct Topological_clustering_var
{
    float sigma_threshold_for_seed_cells;
    float sigma_threshold_for_neighboring_cells;
    float sigma_threshold_for_last_cells;
    float cluster_negative_energy_cells;
    float local_max_seed_energy;
};
struct Particle_flow_alg_var
{
    float S_discriminant_threshold;
    float E_div_p_threshold;
    std::vector<float> delta_Rprime_threshold;
    std::vector<float> momentum_delta_Rprime_threshold;
    float factor_sigma_E_div_p_template;
    float Moliere_radius;
};
struct Jet_parameters
{
    std::string algorithm;
    std::string recombination_scheme;
    long double radius;
    long double ptmin;
};
struct Fiducial_cuts
{
    double pt_min;  // keep particles above this [GeV]
    double e_min;   // keep particles above this total energy [GeV]
    double eta_max; // keep particles below this
    double dR_cut;  // remove particles at truth level separated farther than dR_cut from the primary particle (used to generate single-jet data)
};
// What is written to the truth tables conv_vtx_*/conv_el_* and
// nucl_vtx_*/nucl_dau_* (see docs/output_schema.md). Energies in MeV.
struct Truth_record_var
{
    bool   record_secondary_conversions          = true;
    double conversion_secondary_photon_e_min     = 100.; // total energy of a non-primary photon
    bool   record_secondary_nuclear_interactions = true;
    double nuclear_secondary_hadron_ekin_min     = 300.; // kinetic energy of a non-primary hadron
    double nuclear_daughter_ekin_min             = 0.;   // kinetic energy of a stored daughter
};
// Tracker read from a GDML file in place of COCOA's own tracker
// (Geometry_definition.Tracker_gdml, docs/gdml_tracker.md).
struct Tracker_gdml_var
{
    std::string file;                  // resolved path; empty: COCOA's own tracker
    std::vector<std::string> volumes;  // logical volumes to place (names without 0x suffix)
    std::string name_prefix;           // prepended to every imported name
    std::string md5;                   // checksum of the file as read
    bool Enabled() const { return !file.empty(); }
};

class Config_reader_var
{
private:
    Config_reader_var();

public:
    static Config_reader_var &GetInstance()
    {
        static Config_reader_var config;
        return config;
    };
    std::string Output_file_path;

    std::string Geometry_json_path;
    std::string Geometry_gdml_path;

    std::string Macro_file_path;
    std::string Type_of_running;
    bool Save_truth_particle_graph;

    bool Save_geometry_json;
    bool Save_geometry_gdml;

    bool Use_high_granularity;
    bool Skip_unuseable_tracks;
    bool check_geometry_overlap;
    bool check_geometry_overlap_only;
    bool use_inner_detector;
    bool use_ID_support;
    bool use_detailed_tracker_material;
    TrackerGeometryVariation tracker_variation;
    Tracker_gdml_var tracker_gdml;

    long double r_inn_calo;
    long double Layer_gap;
    long double fieldValue;
    double max_charged_track_length_in_field; // 0: no limit
    // Calorimeter geometry and transport (docs/output_schema.md, Configuration keys).
    bool calorimeter_cell_volumes;            // one placed volume per cell (default) or per eta ring
    double calorimeter_neutron_ekin_cut;      // outside the tracker region; 0: off
    double calorimeter_time_cut;              // outside the tracker region; 0: off
    bool kill_particles_entering_calorimeter;
    // Backing behind every silicon layer and disk (issue #82). Empty material:
    // the nominal iron; thickness < 0: the nominal 350 um. With tracker_layout
    // "lhc_like" the material stays empty and is the tracker-module mixture.
    std::string layer_backing_material;
    double layer_backing_thickness;
    // Layout of COCOA's own tracker: "toy" (default) or "lhc_like".
    std::string tracker_layout;
    bool LhcLikeTracker() const { return tracker_layout == "lhc_like"; }
    long double max_eta_barrel;
    long double max_eta_endcap;
    long double max_phi;
    float       samplingFraction_ECAL;
    float       samplingFraction_HCAL;
    G4Material *Material_ECAL;
    G4Material *Material_HCAL;
    Geometry_definition low_resolution;
    Geometry_definition high_resolution;
    Graph_construction graph_construction;
    Topological_clustering_var topological_clustering;
    bool doPFlow;
    Particle_flow_alg_var particle_flow;
    Jet_parameters jet_parameter;
    Fiducial_cuts fiducial_cuts;
    Truth_record_var truth_record;

    // Run provenance, written to the RunInfo tree.
    std::string config_path;
    std::string config_json_text;
    std::string command_line;
    std::string macro_path_used;
    std::string macro_text;   // the macro as read, byte for byte (RunInfo.macro_text)
    // Macro commands as applied, after the --seed, --input and --nEvents overrides.
    std::string macro_applied;
    long long   run_seed = 0;
    // Identity of the run's inputs (RunInfo.run_key, Out_Tree.run_key), set when
    // the run starts; (run_key, event_id) identifies an event (issue #124).
    long long   run_key = -1;
    // MD5 of the HepMC events of the run (issue #365); empty for other
    // generators and for input that cannot be read twice.
    std::string hepmc_events_md5;
    // Outputs of the job (role, path), checked by COCOAMain before the run. The
    // HepMC reader refuses to open one of them as input (issue #309).
    std::vector<std::pair<std::string, std::string>> job_outputs;
    unsigned int root_random_seed = 0; // seed of ROOT's gRandom, derived from run_seed (issue #31)
    int         n_events_requested = -1;

    bool doSuperclustering;

    bool run_hadron_test;
    bool run_piZero_test;
    bool run_jets_test;
    
};

#endif // __CONFIG_READER_VAR_H__

#include "Config_reader_var.hh"


Config_reader_var::Config_reader_var()  :

    doPFlow( false ),
    run_hadron_test( false ),
    run_piZero_test( false ),
    run_jets_test( false )
    
{
    Output_file_path = "PFlowNtupleFile_QCD.root";

    Geometry_json_path = "";
    Geometry_gdml_path = "";

    Type_of_running  = "Standard";

    Save_geometry_json = false;
    Save_geometry_gdml = false;

    Save_truth_particle_graph = false;
    Use_high_granularity = false;
    use_inner_detector = true;
    use_ID_support = true;
    use_detailed_tracker_material = false;
    r_inn_calo = 1500;
    max_eta_barrel = 1.5;
    Layer_gap = 8;
    fieldValue = 0.0;
    max_charged_track_length_in_field = 1.0e6;
    calorimeter_cell_volumes = true;
    calorimeter_neutron_ekin_cut = 0.0;
    calorimeter_time_cut = 0.0;
    kill_particles_entering_calorimeter = false;
    layer_backing_material = "";
    layer_backing_thickness = -1.0;
    tracker_layout = "toy";
    Material_ECAL = NULL;
    Material_HCAL = NULL;
}

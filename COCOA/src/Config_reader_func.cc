#include "G4NistManager.hh"
#include "Config_reader_func.hh"
#include "Json_numbers.hh"
#include "G4PhysicalConstants.hh"
#include "Jet_Builder_func.hh"

#include "TMD5.h"

#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <algorithm>
#include <cctype>
#include <cmath>
#include <map>
#include <set>
#include <vector>

namespace
{
// Keys accepted in each object of the run configuration, by JSON path. Every
// key read below must be listed here; an unknown key (e.g. a typo) is a fatal
// error instead of silently falling back to a default. Objects not listed
// (Geometry_definition.Tracker_geometry_variation) are validated by their
// own reader.
const std::map<std::string, std::set<std::string>> &ConfigSchema()
{
    static const std::set<std::string> granularity = {
        "Number_of_pixels_ECAL", "Number_of_pixels_HCAL",
        "Width_of_ECAL_layers_in_X0", "Width_of_HCAL_layers_in_Lambda_int"};
    static const std::map<std::string, std::set<std::string>> schema = {
        {"", {"Output_file_path", "Save_geometry_json", "Geometry_json_path", "Save_geometry_gdml",
              "Geometry_gdml_path", "Type_of_running", "Macro_file_path", "Save_truth_particle_graph",
              "Use_high_granularity", "Skip_unuseable_tracks", "Do_superclustering", "Geometry_definition",
              "Graph_construction", "TopoClustering", "Particle_flow", "Jet_parameters", "Fiducial_cuts",
              "Truth_record", "run_hadron_test", "run_piZero_test", "run_jets_test"}},
        {"Geometry_definition",
         {"Inner_calorimeter_layer", "Layer_gap", "Magnetic_field", "Max_charged_track_length_in_field_mm", "Max_eta_of_barrel_region",
          "Calorimeter_cell_volumes", "Calorimeter_neutron_ekin_cut_mev", "Calorimeter_time_cut_ns",
          "Kill_particles_entering_calorimeter",
          "Max_eta_of_endcap_region", "Check_Geometry_overlap", "Check_Geometry_overlap_only",
          "Use_inner_detector", "Use_ID_support", "Use_detailed_tracker_material", "Tracker_geometry_variation",
          "Layer_backing_material", "Layer_backing_thickness_mm", "Tracker_layout", "Tracker_gdml",
          "Detector_granularity", "High_Granularity_detector", "SamplingFraction_ECAL", "SamplingFraction_HCAL",
          "Noise_in_ECAL", "Noise_in_HCAL", "Material_for_ECAL", "Material_for_HCAL",
          "Characteristic_of_custom_material_for_ECAL", "Characteristic_of_custom_material_for_HCAL",
          "ECAL_material_mixing_in_volume_proportion", "HCAL_material_mixing_in_volume_proportion"}},
        {"Geometry_definition.Tracker_gdml", {"file", "volumes", "name_prefix"}},
        {"Geometry_definition.Detector_granularity", granularity},
        {"Geometry_definition.High_Granularity_detector", granularity},
        {"Graph_construction", {"max_samelayer_edges", "max_dr", "max_interlayer_edges", "max_layer_sep",
                                "max_celltrack_edges", "max_celltrack_dr"}},
        {"TopoClustering", {"sigma_threshold_for_seed_cells", "sigma_threshold_for_neighboring_cells",
                            "sigma_threshold_for_last_cells", "cluster_negative_energy_cells",
                            "local_max_seed_energy"}},
        {"Particle_flow", {"S_discriminant_threshold", "E_div_p_threshold", "factor_sigma_E_div_p_template",
                           "Moliere_radius", "delta_Rprime_threshold", "momentum_delta_Rprime_threshold"}},
        {"Jet_parameters", {"algorithm", "recombination_scheme", "ptmin", "radius"}},
        {"Fiducial_cuts", {"pt_min_gev", "e_min_gev", "eta_max", "dR_cut"}},
        {"Truth_record", {"Record_secondary_conversions", "Conversion_secondary_photon_e_min_mev",
                          "Record_secondary_nuclear_interactions", "Nuclear_secondary_hadron_ekin_min_mev",
                          "Nuclear_daughter_ekin_min_mev"}},
    };
    return schema;
}

// Expected JSON type of every value the reader converts, by full key path
// (issue #179). Checked before any conversion, so that a value of the wrong
// type stops the run with its key path instead of a JsonCpp exception
// (SIGABRT). Sections (objects) are checked by CheckConfigKeys; keys whose
// value has several allowed forms are checked where they are read.
enum class Kind { Bool, Number, Integer, Unsigned, String, NumberList, IntegerList, UnsignedList, StringList,
                  NumberListList, UnsignedListList, Free };

const std::map<std::string, Kind> &ConfigTypes()
{
    using K = Kind;
    static const std::map<std::string, Kind> types = {
        {"Output_file_path", K::String}, {"Save_geometry_json", K::Bool}, {"Geometry_json_path", K::String},
        {"Save_geometry_gdml", K::Bool}, {"Geometry_gdml_path", K::String}, {"Type_of_running", K::String},
        {"Macro_file_path", K::String}, {"Save_truth_particle_graph", K::Bool}, {"Use_high_granularity", K::Bool},
        {"Skip_unuseable_tracks", K::Bool}, {"Do_superclustering", K::Bool}, {"run_hadron_test", K::Bool},
        {"run_piZero_test", K::Bool}, {"run_jets_test", K::Bool},
        {"Geometry_definition.Inner_calorimeter_layer", K::Number}, {"Geometry_definition.Layer_gap", K::Number},
        {"Geometry_definition.Magnetic_field", K::Number},
        {"Geometry_definition.Max_charged_track_length_in_field_mm", K::Number},
        {"Geometry_definition.Max_eta_of_barrel_region", K::Number},
        {"Geometry_definition.Max_eta_of_endcap_region", K::Number},
        {"Geometry_definition.Calorimeter_cell_volumes", K::Bool},
        {"Geometry_definition.Calorimeter_neutron_ekin_cut_mev", K::Number},
        {"Geometry_definition.Calorimeter_time_cut_ns", K::Number},
        {"Geometry_definition.Kill_particles_entering_calorimeter", K::Bool},
        {"Geometry_definition.Check_Geometry_overlap", K::Bool},
        {"Geometry_definition.Check_Geometry_overlap_only", K::Bool},
        {"Geometry_definition.Use_inner_detector", K::Bool}, {"Geometry_definition.Use_ID_support", K::Bool},
        {"Geometry_definition.Use_detailed_tracker_material", K::Bool},
        {"Geometry_definition.Tracker_geometry_variation", K::Free},   // file name or inline object
        {"Geometry_definition.Layer_backing_material", K::String},
        {"Geometry_definition.Layer_backing_thickness_mm", K::Number},
        {"Geometry_definition.Tracker_layout", K::String},
        {"Geometry_definition.SamplingFraction_ECAL", K::Number}, {"Geometry_definition.SamplingFraction_HCAL", K::Number},
        {"Geometry_definition.Noise_in_ECAL", K::NumberList}, {"Geometry_definition.Noise_in_HCAL", K::NumberList},
        {"Geometry_definition.Material_for_ECAL", K::StringList}, {"Geometry_definition.Material_for_HCAL", K::StringList},
        {"Geometry_definition.Characteristic_of_custom_material_for_ECAL", K::NumberListList},
        {"Geometry_definition.Characteristic_of_custom_material_for_HCAL", K::NumberListList},
        {"Geometry_definition.ECAL_material_mixing_in_volume_proportion", K::NumberList},
        {"Geometry_definition.HCAL_material_mixing_in_volume_proportion", K::NumberList},
        {"Geometry_definition.Tracker_gdml.file", K::String},
        {"Geometry_definition.Tracker_gdml.volumes", K::StringList},
        {"Geometry_definition.Tracker_gdml.name_prefix", K::String},
        {"Geometry_definition.Detector_granularity.Number_of_pixels_ECAL", K::UnsignedList},
        {"Geometry_definition.Detector_granularity.Number_of_pixels_HCAL", K::UnsignedList},
        {"Geometry_definition.Detector_granularity.Width_of_ECAL_layers_in_X0", K::NumberList},
        {"Geometry_definition.Detector_granularity.Width_of_HCAL_layers_in_Lambda_int", K::NumberList},
        {"Geometry_definition.High_Granularity_detector.Number_of_pixels_ECAL", K::UnsignedListList},
        {"Geometry_definition.High_Granularity_detector.Number_of_pixels_HCAL", K::UnsignedListList},
        {"Geometry_definition.High_Granularity_detector.Width_of_ECAL_layers_in_X0", K::NumberListList},
        {"Geometry_definition.High_Granularity_detector.Width_of_HCAL_layers_in_Lambda_int", K::NumberListList},
        {"Graph_construction.max_samelayer_edges", K::IntegerList}, {"Graph_construction.max_dr", K::NumberList},
        {"Graph_construction.max_interlayer_edges", K::IntegerList}, {"Graph_construction.max_layer_sep", K::Integer},
        {"Graph_construction.max_celltrack_edges", K::IntegerList}, {"Graph_construction.max_celltrack_dr", K::NumberList},
        {"TopoClustering.sigma_threshold_for_seed_cells", K::Number},
        {"TopoClustering.sigma_threshold_for_neighboring_cells", K::Number},
        {"TopoClustering.sigma_threshold_for_last_cells", K::Number},
        {"TopoClustering.cluster_negative_energy_cells", K::Bool}, {"TopoClustering.local_max_seed_energy", K::Number},
        {"Particle_flow.S_discriminant_threshold", K::Number}, {"Particle_flow.E_div_p_threshold", K::Number},
        {"Particle_flow.factor_sigma_E_div_p_template", K::Number}, {"Particle_flow.Moliere_radius", K::Number},
        {"Particle_flow.delta_Rprime_threshold", K::NumberList},
        {"Particle_flow.momentum_delta_Rprime_threshold", K::NumberList},
        {"Jet_parameters.algorithm", K::String}, {"Jet_parameters.recombination_scheme", K::String},
        {"Jet_parameters.ptmin", K::Number}, {"Jet_parameters.radius", K::Number},
        {"Fiducial_cuts.pt_min_gev", K::Number}, {"Fiducial_cuts.e_min_gev", K::Number},
        {"Fiducial_cuts.eta_max", K::Number}, {"Fiducial_cuts.dR_cut", K::Number},
        {"Truth_record.Record_secondary_conversions", K::Bool},
        {"Truth_record.Conversion_secondary_photon_e_min_mev", K::Number},
        {"Truth_record.Record_secondary_nuclear_interactions", K::Bool},
        {"Truth_record.Nuclear_secondary_hadron_ekin_min_mev", K::Number},
        {"Truth_record.Nuclear_daughter_ekin_min_mev", K::Number},
    };
    return types;
}

const char *KindName(Kind kind)
{
    switch (kind)
    {
    case Kind::Bool: return "true or false";
    case Kind::Number: return "a number";
    case Kind::Integer: return "an integer";
    case Kind::Unsigned: return "a non-negative integer";
    case Kind::String: return "a string";
    case Kind::NumberList: return "a list of numbers";
    case Kind::IntegerList: return "a list of integers";
    case Kind::UnsignedList: return "a list of non-negative integers";
    case Kind::StringList: return "a list of strings";
    case Kind::NumberListList: return "a list of lists of numbers";
    case Kind::UnsignedListList: return "a list of lists of non-negative integers";
    case Kind::Free: return "any value";
    }
    return "?";
}

bool HasKind(const Json::Value &value, Kind kind)
{
    auto all = [&](const Json::Value &list, bool (*element)(const Json::Value &)) {
        if (!list.isArray())
            return false;
        for (const Json::Value &item : list)
            if (!element(item))
                return false;
        return true;
    };
    static auto number = [](const Json::Value &v) { return v.isNumeric(); };
    static auto integer = [](const Json::Value &v) { return v.isInt(); };
    static auto non_negative = [](const Json::Value &v) { return v.isUInt(); };
    static auto string = [](const Json::Value &v) { return v.isString(); };
    switch (kind)
    {
    case Kind::Bool: return value.isBool();
    case Kind::Number: return value.isNumeric();
    case Kind::Integer: return value.isInt();
    case Kind::Unsigned: return value.isUInt();
    case Kind::String: return value.isString();
    case Kind::NumberList: return all(value, number);
    case Kind::IntegerList: return all(value, integer);
    case Kind::UnsignedList: return all(value, non_negative);
    case Kind::StringList: return all(value, string);
    case Kind::NumberListList:
        return value.isArray() && std::all_of(value.begin(), value.end(), [&](const Json::Value &v) { return all(v, number); });
    case Kind::UnsignedListList:
        return value.isArray() && std::all_of(value.begin(), value.end(), [&](const Json::Value &v) { return all(v, non_negative); });
    case Kind::Free: return true;
    }
    return false;
}

std::string JsonTypeName(const Json::Value &value)
{
    if (value.isBool()) return "true/false";
    if (value.isIntegral()) return "an integer";
    if (value.isNumeric()) return "a number";
    if (value.isString()) return "a string";
    if (value.isArray()) return "a list";
    if (value.isObject()) return "an object";
    return "null";
}

// Every present value against ConfigTypes (keys are checked by CheckConfigKeys).
void CheckConfigTypes(const Json::Value &object, const std::string &path, std::vector<std::string> &errors)
{
    const auto &types = ConfigTypes();
    for (const std::string &key : object.getMemberNames())
    {
        const std::string full = path.empty() ? key : path + "." + key;
        const Json::Value &value = object[key];
        if (value.isNull())
            continue;   // reported by CheckNoNulls
        const auto expected = types.find(full);
        if (expected != types.end())
        {
            if (!HasKind(value, expected->second))
                errors.push_back("'" + full + "' must be " + KindName(expected->second) + ", got " + JsonTypeName(value));
        }
        else if (value.isObject() && ConfigSchema().count(full))
            CheckConfigTypes(value, full, errors);
    }
}

size_t EditDistance(const std::string &a, const std::string &b)
{
    std::vector<size_t> row(b.size() + 1);
    for (size_t j = 0; j <= b.size(); ++j)
        row[j] = j;
    for (size_t i = 1; i <= a.size(); ++i)
    {
        size_t diagonal = row[0];
        row[0] = i;
        for (size_t j = 1; j <= b.size(); ++j)
        {
            const size_t above = row[j];
            row[j] = std::min({row[j] + 1, row[j - 1] + 1, diagonal + (a[i - 1] != b[j - 1])});
            diagonal = above;
        }
    }
    return row[b.size()];
}

// A known key that is a prefix of, or close to, the unknown one.
std::string Suggestion(const std::string &key, const std::set<std::string> &allowed)
{
    std::string best;
    size_t best_distance = 4;
    for (const std::string &candidate : allowed)
    {
        if (candidate.rfind(key, 0) == 0 || key.rfind(candidate, 0) == 0)
            return candidate;
        const size_t distance = EditDistance(key, candidate);
        if (distance < best_distance)
        {
            best_distance = distance;
            best = candidate;
        }
    }
    return best;
}

void CheckConfigKeys(const Json::Value &object, const std::string &path, std::vector<std::string> &errors)
{
    const auto &schema = ConfigSchema();
    const std::set<std::string> &allowed = schema.at(path);
    for (const std::string &key : object.getMemberNames())
    {
        const std::string full = path.empty() ? key : path + "." + key;
        if (!allowed.count(key))
        {
            const std::string hint = Suggestion(key, allowed);
            errors.push_back("unknown key '" + full + "'" + (hint.empty() ? "" : " (did you mean '" + hint + "'?)"));
            continue;
        }
        if (schema.count(full))
        {
            if (object[key].isObject())
                CheckConfigKeys(object[key], full, errors);
            else
                errors.push_back("'" + full + "' must be an object");
        }
    }
}

// An explicit null anywhere in the configuration (also inside arrays and the
// objects the key schema does not descend into). The reader cannot tell it
// from an omitted key and silently used the default, e.g. iron for
// "Layer_backing_material": null in a carbon-backed geometry (issue #204).
void CheckNoNulls(const Json::Value &value, const std::string &path, std::vector<std::string> &errors)
{
    if (value.isNull())
        errors.push_back("'" + path + "' is null; omit the key to use its default");
    else if (value.isObject())
        for (const std::string &key : value.getMemberNames())
            CheckNoNulls(value[key], path.empty() ? key : path + "." + key, errors);
    else if (value.isArray())
        for (Json::ArrayIndex i = 0; i < value.size(); ++i)
            CheckNoNulls(value[i], path + "[" + std::to_string(i) + "]", errors);
}

[[noreturn]] void ConfigFatal(const std::string &path, const std::string &message)
{
    std::cerr << "COCOA: fatal error: configuration " << path << ": " << message << std::endl;
    std::exit(EXIT_FAILURE);
}
} // namespace

Config_reader_func::Config_reader_func(std::string path, Config_reader_var &config_var, bool read_tracker_variation)
{

    std::ifstream config_doc(path, std::ifstream::binary);
    if (!config_doc)
    {
        std::cerr << "Cannot open configuration file " << path << std::endl;
        std::exit(1);
    }
    std::stringstream config_text;
    config_text << config_doc.rdbuf();
    config_var.config_path = path;
    config_var.config_json_text = config_text.str();

    config_text.clear();
    config_text.seekg(0);
    // Comments stay allowed (the shipped configurations use them). A repeated
    // key or anything after the top-level object is an error: the default
    // reader kept one of two values and ignored trailing text, so neither
    // could be detected afterwards (issue #152).
    Json::CharReaderBuilder builder;
    builder["allowComments"] = true;
    builder["rejectDupKeys"] = true;
    builder["failIfExtra"] = true;
    std::string parse_errors;
    if (!Json::parseFromStream(builder, config_text, &configs, &parse_errors))
        ConfigFatal(path, "invalid JSON: " + parse_errors);
    if (!configs.isObject())
        ConfigFatal(path, "the top level must be a JSON object");

    // Before anything is read: operator[] below inserts missing members.
    std::vector<std::string> key_errors;
    CheckConfigKeys(configs, "", key_errors);
    CheckNoNulls(configs, "", key_errors);
    CheckConfigTypes(configs, "", key_errors);
    CheckNumberUnderflow(configs, "", config_var.config_json_text, key_errors);
    if (!key_errors.empty())
    {
        std::string message;
        for (const std::string &error : key_errors)
            message += "\n  " + error;
        ConfigFatal(path, std::to_string(key_errors.size()) + " invalid key(s):" + message);
    }

    config_var.Output_file_path = configs["Output_file_path"].asString();

    config_var.Save_geometry_json = configs.get("Save_geometry_json", false).asBool();
    config_var.Geometry_json_path = configs.get("Geometry_json_path", "").asString();

    config_var.Save_geometry_gdml = configs.get("Save_geometry_gdml", false).asBool();
    config_var.Geometry_gdml_path = configs.get("Geometry_gdml_path", "").asString();

    // Only the modes the event and run actions implement (issue #114): an
    // unknown value ran the events and wrote only event_id and run_seed, a
    // PFlow-like typo part of a debug pipeline. Without the key: Standard.
    config_var.Type_of_running = configs.get("Type_of_running", "Standard").asString();
    {
        static const std::set<std::string> modes = {"Standard", "Detector_Response", "Detector_Geantino",
                                                    "TopoClustering_debug", "PFlow_debug", "PFlow_debug_E_p_template"};
        if (!modes.count(config_var.Type_of_running))
        {
            std::string list;
            for (const auto &mode : modes)
                list += (list.empty() ? "" : ", ") + mode;
            const std::string hint = Suggestion(config_var.Type_of_running, modes);
            ConfigFatal(path, "Type_of_running '" + config_var.Type_of_running + "' is not a supported mode" +
                        (hint.empty() ? "" : " (did you mean '" + hint + "'?)") + "; supported: " + list);
        }
    }
    config_var.Macro_file_path = configs["Macro_file_path"].asString();
    config_var.Save_truth_particle_graph = configs["Save_truth_particle_graph"].asBool();
    config_var.Use_high_granularity = configs["Use_high_granularity"].asBool();
    config_var.Skip_unuseable_tracks = configs["Skip_unuseable_tracks"].asBool();
    config_var.doSuperclustering = configs.get( "Do_superclustering", false ).asBool();

    config_var.r_inn_calo = configs["Geometry_definition"]["Inner_calorimeter_layer"].asDouble();
    config_var.Layer_gap = configs["Geometry_definition"]["Layer_gap"].asDouble();
    config_var.fieldValue = configs["Geometry_definition"]["Magnetic_field"].asDouble() * tesla;
    {
        // Charged tracks are killed after this path length inside the field
        // volume (loopers, issue #90); 0 disables the limit. Default 1 km:
        // in minimum bias, curling tracks that end physically stay below a
        // few hundred metres, vacuum loopers reach ~90 km.
        const Json::Value &limit = configs["Geometry_definition"]["Max_charged_track_length_in_field_mm"];
        if ( !limit.isNull() && ( !limit.isNumeric() || limit.asDouble() < 0 ) )
            ConfigFatal( path, "Geometry_definition.Max_charged_track_length_in_field_mm must be a number >= 0 (0 disables the limit)" );
        config_var.max_charged_track_length_in_field = ( limit.isNull() ? 1.0e6 : limit.asDouble() ) * mm;
    }
    {
        // Calorimeter geometry and transport cuts (docs/output_schema.md).
        const Json::Value &geometry = configs["Geometry_definition"];
        auto boolean = [&]( const char *key, bool fallback ) {
            const Json::Value &value = geometry[key];
            if ( value.isNull() )
                return fallback;
            if ( !value.isBool() )
                ConfigFatal( path, std::string( "Geometry_definition." ) + key + " must be true or false" );
            return value.asBool();
        };
        auto cut = [&]( const char *key ) {
            const Json::Value &value = geometry[key];
            if ( !value.isNull() && ( !value.isNumeric() || value.asDouble() < 0 ) )
                ConfigFatal( path, std::string( "Geometry_definition." ) + key + " must be a number >= 0 (0 disables the cut)" );
            return value.isNull() ? 0.0 : value.asDouble();
        };
        config_var.calorimeter_cell_volumes = boolean( "Calorimeter_cell_volumes", true );
        config_var.calorimeter_neutron_ekin_cut = cut( "Calorimeter_neutron_ekin_cut_mev" ) * MeV;
        config_var.calorimeter_time_cut = cut( "Calorimeter_time_cut_ns" ) * ns;
        config_var.kill_particles_entering_calorimeter = boolean( "Kill_particles_entering_calorimeter", false );
    }
    config_var.max_eta_barrel = configs["Geometry_definition"]["Max_eta_of_barrel_region"].asDouble();
    config_var.max_eta_endcap = configs["Geometry_definition"]["Max_eta_of_endcap_region"].asDouble();
    config_var.max_phi = 2. * M_PI * rad;
    config_var.check_geometry_overlap = configs["Geometry_definition"]["Check_Geometry_overlap"].asBool();
    config_var.check_geometry_overlap_only = configs["Geometry_definition"].get( "Check_Geometry_overlap_only", false ).asBool();
    if ( config_var.check_geometry_overlap_only )
	config_var.check_geometry_overlap = true;
    config_var.use_inner_detector = configs["Geometry_definition"].get( "Use_inner_detector", true ).asBool();
    config_var.use_ID_support = configs["Geometry_definition"].get( "Use_ID_support", true ).asBool();
    config_var.use_detailed_tracker_material = configs["Geometry_definition"].get( "Use_detailed_tracker_material", false ).asBool();
    {
        // Backing behind every silicon layer and disk (issue #82); without the
        // keys the nominal 350 um of iron.
        const Json::Value &geometry = configs["Geometry_definition"];
        const Json::Value &material = geometry["Layer_backing_material"];
        if ( !material.isNull() ) {
            if ( !material.isString() || material.asString().empty() ||
                 !G4NistManager::Instance()->FindOrBuildMaterial( material.asString() ) )
                ConfigFatal( path, "Geometry_definition.Layer_backing_material must be a Geant4 NIST material name, e.g. \"G4_C\"" );
            config_var.layer_backing_material = material.asString();
        }
        const Json::Value &thickness = geometry["Layer_backing_thickness_mm"];
        if ( !thickness.isNull() ) {
            // Generic bound. With the detailed tracker material the front-end
            // boards behind the outermost strip layer reach the cable bundle
            // (r = 1010 mm) above about 4.68 mm; volumes moved by the backing
            // are always overlap-checked, so such a geometry stops the run.
            // Lower bound: 1 um keeps the inner and outer surfaces of every
            // backing distinct at Geant4 precision (surface tolerance 1e-9 mm);
            // a thinner value made G4Tubs abort (issue #205).
            if ( !thickness.isNumeric() || !( thickness.asDouble() >= 0.001 ) || thickness.asDouble() > 9.0 )
                ConfigFatal( path, "Geometry_definition.Layer_backing_thickness_mm must be a number in [0.001, 9]" );
            config_var.layer_backing_thickness = thickness.asDouble() * mm;
        }
    }

    {
        // Layout of COCOA's own tracker (docs/tracker_layouts.md): "toy", the
        // original simplified tracker (default), or "lhc_like", which adds
        // CMS/ATLAS-like services and material composition and a CMS/ATLAS-like
        // endcap while keeping continuous cylinders and disks.
        const Json::Value &geometry = configs["Geometry_definition"];
        const Json::Value &layout = geometry["Tracker_layout"];
        if ( !layout.isNull() ) {
            const std::string value = layout.asString();
            if ( value != "toy" && value != "lhc_like" )
                ConfigFatal( path, "Geometry_definition.Tracker_layout must be \"toy\" or \"lhc_like\"" );
            config_var.tracker_layout = value;
        }
        if ( config_var.tracker_layout == "lhc_like" ) {
            if ( !geometry["Tracker_gdml"].isNull() )
                ConfigFatal( path, "Geometry_definition.Tracker_layout configures COCOA's tracker, which Tracker_gdml replaces; remove the key" );
            if ( !config_var.use_inner_detector || !config_var.use_detailed_tracker_material )
                ConfigFatal( path, "Geometry_definition.Tracker_layout \"lhc_like\" needs Use_inner_detector and "
                             "Use_detailed_tracker_material to be true" );
            if ( !config_var.layer_backing_material.empty() )
                ConfigFatal( path, "Geometry_definition.Layer_backing_material cannot be combined with Tracker_layout \"lhc_like\", "
                             "whose layer backing is the tracker-module mixture; remove the key (Layer_backing_thickness_mm "
                             "sets its thickness)" );
            if ( !( config_var.layer_backing_thickness > 0 ) )
                config_var.layer_backing_thickness = 3.5 * mm;   // lhc_like default
        }
    }

    {
        // Tracker read from a GDML file in place of COCOA's own tracker
        // (docs/gdml_tracker.md). COCOA then builds none of its tracker
        // components, so the keys that configure them must not ask for any.
        const Json::Value &geometry = configs["Geometry_definition"];
        const Json::Value &gdml = geometry["Tracker_gdml"];
        if ( !gdml.isNull() ) {
            const std::string key = "Geometry_definition.Tracker_gdml";
            const Json::Value &file = gdml["file"];
            if ( !file.isString() || file.asString().empty() )
                ConfigFatal( path, key + ".file must be the path of a GDML file" );
            Tracker_gdml_var &spec = config_var.tracker_gdml;
            spec.file = Resolve_relative_path( file.asString(), path );
            if ( !std::ifstream( spec.file ) || std::filesystem::is_directory( spec.file ) )
                ConfigFatal( path, key + ".file: cannot read '" + spec.file + "'" );

            const Json::Value &volumes = gdml["volumes"];
            if ( !volumes.isArray() || volumes.empty() )
                ConfigFatal( path, key + ".volumes must be a non-empty list of logical volume names, e.g. [\"Tracker\"]" );
            for ( const Json::Value &volume : volumes ) {
                if ( !volume.isString() || volume.asString().empty() )
                    ConfigFatal( path, key + ".volumes must contain only non-empty strings" );
                if ( std::find( spec.volumes.begin(), spec.volumes.end(), volume.asString() ) != spec.volumes.end() )
                    ConfigFatal( path, key + ".volumes lists '" + volume.asString() + "' twice" );
                spec.volumes.push_back( volume.asString() );
            }

            // The prefix keeps imported names apart from COCOA's in the
            // output (Volumes tree, geometry exports). Transport does not
            // depend on names: calorimeter cells, the iron gap and the
            // outermost tracker layer are recognised by identity (VolumeRoles,
            // issue #161).
            const Json::Value &prefix = gdml["name_prefix"];
            if ( !prefix.isNull() && !prefix.isString() )
                ConfigFatal( path, key + ".name_prefix must be a string" );
            spec.name_prefix = prefix.isNull() ? "GDML_" : prefix.asString();
            const bool valid_prefix = !spec.name_prefix.empty() && std::isalpha( static_cast<unsigned char>( spec.name_prefix[0] ) ) &&
                std::all_of( spec.name_prefix.begin(), spec.name_prefix.end(),
                             []( unsigned char c ) { return std::isalnum( c ) || c == '_'; } );
            const std::string head = spec.name_prefix.substr( 0, 4 );
            if ( !valid_prefix || head == "ECAL" || head == "HCAL" || spec.name_prefix.rfind( "Inner", 0 ) == 0 ||
                 spec.name_prefix.find( "outermostInner" ) != std::string::npos )
                ConfigFatal( path, key + ".name_prefix must be a letter followed by letters, digits or '_', "
                             "and must not start with ECAL, HCAL or Inner (e.g. \"CMS_\")" );

            for ( const char *conflicting : { "Use_inner_detector", "Use_ID_support", "Use_detailed_tracker_material" } )
                if ( geometry[conflicting].asBool() )
                    ConfigFatal( path, std::string( "Geometry_definition." ) + conflicting +
                                 " is true, but Tracker_gdml replaces COCOA's tracker; remove the key or set it to false" );
            for ( const char *conflicting : { "Layer_backing_material", "Layer_backing_thickness_mm" } )
                if ( !geometry[conflicting].isNull() )
                    ConfigFatal( path, std::string( "Geometry_definition." ) + conflicting +
                                 " configures COCOA's tracker, which Tracker_gdml replaces; remove the key" );
            const Json::Value &variation = geometry["Tracker_geometry_variation"];
            if ( !variation.isNull() && !( variation.isString() && variation.asString().empty() ) )
                ConfigFatal( path, "Geometry_definition.Tracker_geometry_variation cannot be combined with Tracker_gdml "
                             "(variations modify COCOA's tracker)" );
            config_var.use_inner_detector = false;
            config_var.use_ID_support = false;
            config_var.use_detailed_tracker_material = false;

            TMD5 *checksum = TMD5::FileChecksum( spec.file.c_str() );
            if ( !checksum )
                ConfigFatal( path, key + ".file: cannot read '" + spec.file + "'" );
            spec.md5 = checksum->AsString();
            delete checksum;
        }
    }

    // Optional controlled deviation of the tracker material from the nominal
    // geometry: a path to a variation file, or an inline JSON object.
    const Json::Value &variation = configs["Geometry_definition"]["Tracker_geometry_variation"];
    try {
        if ( !read_tracker_variation )
            ;   // replaced by --geometry-variation
        else if ( variation.isString() && !variation.asString().empty() )
            config_var.tracker_variation = TrackerGeometryVariation::FromFile( Resolve_relative_path( variation.asString(), path ) );
        else if ( variation.isObject() )
            config_var.tracker_variation = TrackerGeometryVariation::FromJson( variation, path + " (Tracker_geometry_variation)" );
        else if ( !variation.isNull() && !( variation.isString() && variation.asString().empty() ) )
            throw std::runtime_error( "Geometry_definition.Tracker_geometry_variation must be a file path or an object" );
    } catch ( const std::exception &error ) {
        std::cerr << "ERROR: " << error.what() << std::endl;
        std::exit( EXIT_FAILURE );
    }

    Json::Value &layervals = configs["Graph_construction"]["max_samelayer_edges"];
    Fill_1D_vector(layervals, config_var.graph_construction.max_samelayer_edges);
                 layervals = configs["Graph_construction"]["max_dr"];
    Fill_1D_vector(layervals, config_var.graph_construction.max_dr);
                 layervals = configs["Graph_construction"]["max_interlayer_edges"];
    Fill_1D_vector(layervals, config_var.graph_construction.max_interlayer_edges);
    config_var.graph_construction.max_layer_sep = configs["Graph_construction"]["max_layer_sep"].asInt();
                 layervals = configs["Graph_construction"]["max_celltrack_edges"];
    Fill_1D_vector(layervals, config_var.graph_construction.max_celltrack_edges);
                 layervals = configs["Graph_construction"]["max_celltrack_dr"];
    Fill_1D_vector(layervals, config_var.graph_construction.max_celltrack_dr);

    config_var.topological_clustering.sigma_threshold_for_seed_cells = configs["TopoClustering"]["sigma_threshold_for_seed_cells"].asFloat();
    config_var.topological_clustering.sigma_threshold_for_neighboring_cells = configs["TopoClustering"]["sigma_threshold_for_neighboring_cells"].asFloat();
    config_var.topological_clustering.sigma_threshold_for_last_cells = configs["TopoClustering"]["sigma_threshold_for_last_cells"].asFloat();
    config_var.topological_clustering.cluster_negative_energy_cells = configs["TopoClustering"]["cluster_negative_energy_cells"].asBool();
    config_var.topological_clustering.local_max_seed_energy = configs["TopoClustering"]["local_max_seed_energy"].asFloat();
    
    config_var.particle_flow.S_discriminant_threshold = configs["Particle_flow"].get( "S_discriminant_threshold", -1.0 ).asFloat();
    config_var.particle_flow.E_div_p_threshold = configs["Particle_flow"].get( "E_div_p_threshold", 0.1 ).asFloat();
    config_var.particle_flow.factor_sigma_E_div_p_template = configs["Particle_flow"].get( "factor_sigma_E_div_p_template", 1.25 ).asFloat();
    config_var.particle_flow.Moliere_radius = configs["Particle_flow"].get( "Moliere_radius", 0.035 ).asFloat();
    
    {
        // Jet definition (issue #83): an unknown name used to fall back to
        // kt_algorithm / E_scheme silently, and the generalised, e+e- and
        // external modes failed at the first event. Without the key the
        // previous defaults apply (configurations without Jet_parameters).
        auto jet_name = [&]( const char *key, const char *fallback, const auto &names ) {
            const Json::Value &value = configs["Jet_parameters"][key];
            const std::string name = value.isNull() ? fallback : value.asString();
            if ( names.count( name ) == 0 ) {
                std::string allowed;
                for ( const auto &entry : names )
                    allowed += ( allowed.empty() ? "" : ", " ) + entry.first;
                ConfigFatal( path, std::string( "Jet_parameters." ) + key + " '" + name +
                                       "' is not supported; allowed: " + allowed );
            }
            return name;
        };
        config_var.jet_parameter.algorithm = jet_name( "algorithm", "kt_algorithm", Jet_Builder_func::algorithms() );
        config_var.jet_parameter.recombination_scheme =
            jet_name( "recombination_scheme", "E_scheme", Jet_Builder_func::recombination_schemes() );
    }
    config_var.jet_parameter.ptmin = configs["Jet_parameters"]["ptmin"].asDouble();
    config_var.jet_parameter.radius = configs["Jet_parameters"]["radius"].asDouble();

    config_var.fiducial_cuts.pt_min = configs["Fiducial_cuts"].get( "pt_min_gev", 1.0 ).asDouble();
    config_var.fiducial_cuts.e_min = configs["Fiducial_cuts"].get( "e_min_gev", 0.0 ).asDouble();
    config_var.fiducial_cuts.eta_max = configs["Fiducial_cuts"].get( "eta_max", 3.0 ).asDouble();
    config_var.fiducial_cuts.dR_cut = configs["Fiducial_cuts"].get( "dR_cut", -1.0 ).asDouble();

    const Json::Value &truth_record = configs["Truth_record"];
    Truth_record_var &truth = config_var.truth_record;
    truth.record_secondary_conversions = truth_record.get( "Record_secondary_conversions", truth.record_secondary_conversions ).asBool();
    truth.conversion_secondary_photon_e_min = truth_record.get( "Conversion_secondary_photon_e_min_mev", truth.conversion_secondary_photon_e_min ).asDouble();
    truth.record_secondary_nuclear_interactions = truth_record.get( "Record_secondary_nuclear_interactions", truth.record_secondary_nuclear_interactions ).asBool();
    truth.nuclear_secondary_hadron_ekin_min = truth_record.get( "Nuclear_secondary_hadron_ekin_min_mev", truth.nuclear_secondary_hadron_ekin_min ).asDouble();
    truth.nuclear_daughter_ekin_min = truth_record.get( "Nuclear_daughter_ekin_min_mev", truth.nuclear_daughter_ekin_min ).asDouble();

    if (config_var.Type_of_running != "Standard")
    {
        std::cout<<config_var.Type_of_running<<std::endl;
        config_var.Use_high_granularity = false;
    }

    // ==============================================================
    // *Materials
    // ==============================================================
    Check_calorimeter_lists(path, config_var.Use_high_granularity);
    config_var.Material_ECAL = Material_build(path, "ECAL");
    config_var.Material_HCAL = Material_build(path, "HCAL");

    //* Fill low resolution
    Json::Value &characters = configs["Geometry_definition"]["Detector_granularity"]["Number_of_pixels_ECAL"];
    Fill_1D_vector(characters, config_var.low_resolution.number_of_pixels_ECAL); // Low_number_of_pixels_ECAL
    characters = configs["Geometry_definition"]["Detector_granularity"]["Number_of_pixels_HCAL"];
    Fill_1D_vector(characters, config_var.low_resolution.number_of_pixels_HCAL); //Low_resolution_number_of_pixels_HCAL
    characters = configs["Geometry_definition"]["Detector_granularity"]["Width_of_ECAL_layers_in_X0"];
    Fill_1D_vector(characters, config_var.low_resolution.resolution_width_of_ECAL_layers_in_X0); //Low_resolution_width_of_ECAL_layers_in_X0
    characters = configs["Geometry_definition"]["Detector_granularity"]["Width_of_HCAL_layers_in_Lambda_int"];
    for ( const char *key : { "SamplingFraction_ECAL", "SamplingFraction_HCAL" } ) {
        // Each deposit is kept with this probability and scaled by its inverse:
        // above 1 the signal was scaled down, at or below 0 it vanished
        // (issue #126). The smallest random number TRandom3 draws is 2^-32
        // (2.3e-10); a fraction below it would never keep a deposit.
        const double fraction = configs["Geometry_definition"].get( key, 0.02 ).asDouble();
        if ( !( fraction >= 1e-9 && fraction <= 1 ) )
            ConfigFatal( path, std::string( "Geometry_definition." ) + key + " must be a number in [1e-9, 1]" );
    }
    config_var.samplingFraction_ECAL = configs["Geometry_definition"].get("SamplingFraction_ECAL", 0.02 ).asFloat();
    config_var.samplingFraction_HCAL = configs["Geometry_definition"].get("SamplingFraction_HCAL", 0.02 ).asFloat();
    Fill_1D_vector(characters, config_var.low_resolution.resolution_width_of_HCAL_layers_in_Lambda_int); //Low_resolution_width_of_HCAL_layers_in_Lambda_int
    characters = configs["Geometry_definition"]["Noise_in_ECAL"];
    Fill_1D_vector(characters, config_var.low_resolution.layer_noise_ECAL); //Low_layer_noise_ECAL
    characters = configs["Geometry_definition"]["Noise_in_HCAL"];
    Fill_1D_vector(characters, config_var.low_resolution.layer_noise_HCAL); //Low_layer_noise_HCAL
    
    if ( configs["Particle_flow"].isObject() ) {
	config_var.doPFlow = true;
	characters = configs["Particle_flow"]["delta_Rprime_threshold"];
	Fill_1D_vector(characters, config_var.particle_flow.delta_Rprime_threshold);
	characters = configs["Particle_flow"]["momentum_delta_Rprime_threshold"];
	Fill_1D_vector(characters, config_var.particle_flow.momentum_delta_Rprime_threshold);
	// The track-cluster matching takes the threshold of the first edge that is
	// not below the track momentum, and the last threshold above all edges.
	const std::vector<float> &edges = config_var.particle_flow.momentum_delta_Rprime_threshold;
	const size_t n_thresholds = config_var.particle_flow.delta_Rprime_threshold.size();
	if ( n_thresholds != edges.size() + 1 )
	    ConfigFatal( path, "Particle_flow.delta_Rprime_threshold has " + std::to_string( n_thresholds ) + " entries, expected " +
	                 std::to_string( edges.size() + 1 ) + " (one more than Particle_flow.momentum_delta_Rprime_threshold)" );
	for ( size_t i = 1; i < edges.size(); ++i )
	    if ( !( edges[i] > edges[i - 1] ) )
		ConfigFatal( path, "Particle_flow.momentum_delta_Rprime_threshold must be strictly increasing" );
    } else {
	config_var.doPFlow = false;
	config_var.particle_flow.delta_Rprime_threshold = { 2.4, 1.25, 0.8 };
	config_var.particle_flow.momentum_delta_Rprime_threshold = { 2000, 5000 };
    }
    
    config_var.low_resolution.layer_inn_radius_ECAL = config_var.low_resolution.resolution_width_of_ECAL_layers_in_X0;
    config_var.low_resolution.layer_mid_radius_ECAL = config_var.low_resolution.layer_inn_radius_ECAL;
    config_var.low_resolution.layer_out_radius_ECAL = config_var.low_resolution.layer_mid_radius_ECAL;
    config_var.low_resolution.layer_deta_ECAL = config_var.low_resolution.layer_out_radius_ECAL;
    config_var.low_resolution.layer_dphi_ECAL = config_var.low_resolution.layer_deta_ECAL;
    config_var.low_resolution.layer_inn_radius_HCAL = config_var.low_resolution.resolution_width_of_HCAL_layers_in_Lambda_int;
    config_var.low_resolution.layer_mid_radius_HCAL = config_var.low_resolution.layer_inn_radius_HCAL;
    config_var.low_resolution.layer_out_radius_HCAL = config_var.low_resolution.layer_mid_radius_HCAL;
    config_var.low_resolution.layer_deta_HCAL = config_var.low_resolution.layer_out_radius_HCAL;
    config_var.low_resolution.layer_dphi_HCAL = config_var.low_resolution.layer_deta_HCAL;
    
    int kNLayers = 0;
    int nLow_Layers = config_var.low_resolution.resolution_width_of_ECAL_layers_in_X0.size();
    kNLayers += nLow_Layers;
    long double r_inn = config_var.r_inn_calo;
    for (int ilow_layer = 0; ilow_layer < nLow_Layers; ilow_layer++)
    {
        config_var.low_resolution.layer_noise.push_back(config_var.low_resolution.layer_noise_ECAL.at(ilow_layer).at(0));
        config_var.low_resolution.layer_deta_ECAL.at(ilow_layer).at(0) = 2 * config_var.max_eta_endcap / config_var.low_resolution.number_of_pixels_ECAL.at(ilow_layer).at(0); // Low_number_of_pixels_ECAL.at(ilow_layer);
        config_var.low_resolution.layer_dphi_ECAL.at(ilow_layer).at(0) = config_var.max_phi / config_var.low_resolution.number_of_pixels_ECAL.at(ilow_layer).at(0);
        config_var.low_resolution.number_of_pixels_flatten.push_back(config_var.low_resolution.number_of_pixels_ECAL.at(ilow_layer).at(0));
        config_var.low_resolution.layer_deta_flatten.push_back(config_var.low_resolution.layer_deta_ECAL.at(ilow_layer).at(0));
        config_var.low_resolution.layer_dphi_flatten.push_back(config_var.low_resolution.layer_dphi_ECAL.at(ilow_layer).at(0));
        long double r_out = r_inn + config_var.low_resolution.resolution_width_of_ECAL_layers_in_X0.at(ilow_layer).at(0) * config_var.Material_ECAL->GetRadlen();
        config_var.low_resolution.layer_inn_radius_ECAL.at(ilow_layer).at(0) = r_inn;
        config_var.low_resolution.layer_mid_radius_ECAL.at(ilow_layer).at(0) = r_out - 0.5 * (r_out - r_inn);
        config_var.low_resolution.layer_out_radius_ECAL.at(ilow_layer).at(0) = r_out;
        config_var.low_resolution.layer_inn_radius_flatten.push_back(config_var.low_resolution.layer_inn_radius_ECAL.at(ilow_layer).at(0));
        config_var.low_resolution.layer_mid_radius_flatten.push_back(config_var.low_resolution.layer_mid_radius_ECAL.at(ilow_layer).at(0));
        config_var.low_resolution.layer_out_radius_flatten.push_back(config_var.low_resolution.layer_out_radius_ECAL.at(ilow_layer).at(0));
        r_inn = r_out;
    }
    r_inn = r_inn + config_var.Layer_gap;
    nLow_Layers = config_var.low_resolution.resolution_width_of_HCAL_layers_in_Lambda_int.size();
    kNLayers += nLow_Layers;
    for (int ilow_layer = 0; ilow_layer < nLow_Layers; ilow_layer++)
    {
        config_var.low_resolution.layer_noise.push_back(config_var.low_resolution.layer_noise_HCAL.at(ilow_layer).at(0));
        config_var.low_resolution.layer_deta_HCAL.at(ilow_layer).at(0) = 2 * config_var.max_eta_endcap / config_var.low_resolution.number_of_pixels_HCAL.at(ilow_layer).at(0);
        config_var.low_resolution.layer_dphi_HCAL.at(ilow_layer).at(0) = config_var.max_phi / config_var.low_resolution.number_of_pixels_HCAL.at(ilow_layer).at(0);
        config_var.low_resolution.number_of_pixels_flatten.push_back(config_var.low_resolution.number_of_pixels_HCAL.at(ilow_layer).at(0));
        config_var.low_resolution.layer_dphi_flatten.push_back(config_var.low_resolution.layer_dphi_HCAL.at(ilow_layer).at(0));
        config_var.low_resolution.layer_deta_flatten.push_back(config_var.low_resolution.layer_deta_HCAL.at(ilow_layer).at(0));
        long double r_out = r_inn + config_var.low_resolution.resolution_width_of_HCAL_layers_in_Lambda_int.at(ilow_layer).at(0) * config_var.Material_HCAL->GetNuclearInterLength();
        config_var.low_resolution.layer_inn_radius_HCAL.at(ilow_layer).at(0) = r_inn;
        config_var.low_resolution.layer_mid_radius_HCAL.at(ilow_layer).at(0) = r_out - 0.5 * (r_out - r_inn);
        config_var.low_resolution.layer_out_radius_HCAL.at(ilow_layer).at(0) = r_out;
        config_var.low_resolution.layer_inn_radius_flatten.push_back(config_var.low_resolution.layer_inn_radius_HCAL.at(ilow_layer).at(0));
        config_var.low_resolution.layer_mid_radius_flatten.push_back(config_var.low_resolution.layer_mid_radius_HCAL.at(ilow_layer).at(0));
        config_var.low_resolution.layer_out_radius_flatten.push_back(config_var.low_resolution.layer_out_radius_HCAL.at(ilow_layer).at(0));
        r_inn = r_out;
    }
    //* Fill low resolution end
    config_var.low_resolution.kNLayers = kNLayers;
    if (config_var.Use_high_granularity)
    {
        kNLayers = 0;
        //* Fill high resolution
        characters = configs["Geometry_definition"]["High_Granularity_detector"]["Number_of_pixels_ECAL"];
        Fill_2D_vector(characters, config_var.high_resolution.number_of_pixels_ECAL);
        characters = configs["Geometry_definition"]["High_Granularity_detector"]["Number_of_pixels_HCAL"];
        Fill_2D_vector(characters, config_var.high_resolution.number_of_pixels_HCAL);
        characters = configs["Geometry_definition"]["High_Granularity_detector"]["Width_of_ECAL_layers_in_X0"];
        Fill_2D_vector(characters, config_var.high_resolution.resolution_width_of_ECAL_layers_in_X0);
        characters = configs["Geometry_definition"]["High_Granularity_detector"]["Width_of_HCAL_layers_in_Lambda_int"];
        Fill_2D_vector(characters, config_var.high_resolution.resolution_width_of_HCAL_layers_in_Lambda_int);
        //* Fill high resolution end
        nLow_Layers = config_var.high_resolution.number_of_pixels_ECAL.size();
        config_var.high_resolution.layer_inn_radius_ECAL = config_var.high_resolution.resolution_width_of_ECAL_layers_in_X0;
        config_var.high_resolution.layer_mid_radius_ECAL = config_var.high_resolution.layer_inn_radius_ECAL;
        config_var.high_resolution.layer_out_radius_ECAL = config_var.high_resolution.layer_mid_radius_ECAL;
        config_var.high_resolution.layer_deta_ECAL = config_var.high_resolution.layer_out_radius_ECAL;
        config_var.high_resolution.layer_dphi_ECAL = config_var.high_resolution.layer_deta_ECAL;
        config_var.high_resolution.layer_inn_radius_HCAL = config_var.high_resolution.resolution_width_of_HCAL_layers_in_Lambda_int;
        config_var.high_resolution.layer_mid_radius_HCAL = config_var.high_resolution.layer_inn_radius_HCAL;
        config_var.high_resolution.layer_out_radius_HCAL = config_var.high_resolution.layer_mid_radius_HCAL;
        config_var.high_resolution.layer_deta_HCAL = config_var.high_resolution.layer_out_radius_HCAL;
        config_var.high_resolution.layer_dphi_HCAL = config_var.high_resolution.layer_deta_HCAL;
        r_inn = config_var.r_inn_calo;
        for (int ilow_layer = 0; ilow_layer < nLow_Layers; ilow_layer++)
        {

            int nHigh_Layers = config_var.high_resolution.number_of_pixels_ECAL.at(ilow_layer).size();
            kNLayers += nHigh_Layers;
            for (int ihigh_layer = 0; ihigh_layer < nHigh_Layers; ihigh_layer++)
            {
                config_var.high_resolution.layer_deta_ECAL.at(ilow_layer).at(ihigh_layer) = 2 * config_var.max_eta_endcap / config_var.high_resolution.number_of_pixels_ECAL.at(ilow_layer).at(ihigh_layer);
                config_var.high_resolution.layer_dphi_ECAL.at(ilow_layer).at(ihigh_layer) = config_var.max_phi / config_var.high_resolution.number_of_pixels_ECAL.at(ilow_layer).at(ihigh_layer);
                config_var.high_resolution.number_of_pixels_flatten.push_back(config_var.high_resolution.number_of_pixels_ECAL.at(ilow_layer).at(ihigh_layer));
                config_var.high_resolution.layer_dphi_flatten.push_back(config_var.high_resolution.layer_dphi_ECAL.at(ilow_layer).at(ihigh_layer));
                config_var.high_resolution.layer_deta_flatten.push_back(config_var.high_resolution.layer_deta_ECAL.at(ilow_layer).at(ihigh_layer));
                long double r_out = r_inn + config_var.high_resolution.resolution_width_of_ECAL_layers_in_X0.at(ilow_layer).at(ihigh_layer) * config_var.Material_ECAL->GetRadlen();
                config_var.high_resolution.layer_inn_radius_ECAL.at(ilow_layer).at(ihigh_layer) = r_inn;
                config_var.high_resolution.layer_mid_radius_ECAL.at(ilow_layer).at(ihigh_layer) = r_out - 0.5 * (r_out - r_inn);
                config_var.high_resolution.layer_out_radius_ECAL.at(ilow_layer).at(ihigh_layer) = r_out;
                config_var.high_resolution.layer_inn_radius_flatten.push_back(config_var.high_resolution.layer_inn_radius_ECAL.at(ilow_layer).at(ihigh_layer));
                config_var.high_resolution.layer_mid_radius_flatten.push_back(config_var.high_resolution.layer_mid_radius_ECAL.at(ilow_layer).at(ihigh_layer));
                config_var.high_resolution.layer_out_radius_flatten.push_back(config_var.high_resolution.layer_out_radius_ECAL.at(ilow_layer).at(ihigh_layer));
                r_inn = r_out;
            }
        }
        r_inn = r_inn + config_var.Layer_gap;
        nLow_Layers = config_var.high_resolution.number_of_pixels_HCAL.size();
        for (int ilow_layer = 0; ilow_layer < nLow_Layers; ilow_layer++)
        {
            int nHigh_Layers = config_var.high_resolution.number_of_pixels_HCAL.at(ilow_layer).size();
            kNLayers += nHigh_Layers;
            for (int ihigh_layer = 0; ihigh_layer < nHigh_Layers; ihigh_layer++)
            {
                config_var.high_resolution.layer_deta_HCAL.at(ilow_layer).at(ihigh_layer) = 2 * config_var.max_eta_endcap / config_var.high_resolution.number_of_pixels_HCAL.at(ilow_layer).at(ihigh_layer);
                config_var.high_resolution.layer_dphi_HCAL.at(ilow_layer).at(ihigh_layer) = config_var.max_phi / config_var.high_resolution.number_of_pixels_HCAL.at(ilow_layer).at(ihigh_layer);
                long double r_out = r_inn + config_var.high_resolution.resolution_width_of_HCAL_layers_in_Lambda_int.at(ilow_layer).at(ihigh_layer) * config_var.Material_HCAL->GetNuclearInterLength(); // Material_H->GetRadlen();
                config_var.high_resolution.number_of_pixels_flatten.push_back(config_var.high_resolution.number_of_pixels_HCAL.at(ilow_layer).at(ihigh_layer));
                config_var.high_resolution.layer_dphi_flatten.push_back(config_var.high_resolution.layer_dphi_HCAL.at(ilow_layer).at(ihigh_layer));
                config_var.high_resolution.layer_deta_flatten.push_back(config_var.high_resolution.layer_deta_HCAL.at(ilow_layer).at(ihigh_layer));
                config_var.high_resolution.layer_inn_radius_HCAL.at(ilow_layer).at(ihigh_layer) = r_inn;
                config_var.high_resolution.layer_mid_radius_HCAL.at(ilow_layer).at(ihigh_layer) = r_out - 0.5 * (r_out - r_inn);
                config_var.high_resolution.layer_out_radius_HCAL.at(ilow_layer).at(ihigh_layer) = r_out;
                config_var.high_resolution.layer_inn_radius_flatten.push_back(config_var.high_resolution.layer_inn_radius_HCAL.at(ilow_layer).at(ihigh_layer));
                config_var.high_resolution.layer_mid_radius_flatten.push_back(config_var.high_resolution.layer_mid_radius_HCAL.at(ilow_layer).at(ihigh_layer));
                config_var.high_resolution.layer_out_radius_flatten.push_back(config_var.high_resolution.layer_out_radius_HCAL.at(ilow_layer).at(ihigh_layer));
                r_inn = r_out;
            }
        }
    }
    
    config_var.high_resolution.kNLayers = kNLayers;

    config_var.run_hadron_test = configs.get( "run_hadron_test", false ).asBool();
    config_var.run_piZero_test = configs.get( "run_piZero_test", false ).asBool();
    config_var.run_jets_test   = configs.get( "run_jets_test", false ).asBool();
    size_t n_tests = 0;
    for ( bool test : { config_var.run_hadron_test,
		        config_var.run_piZero_test,
		config_var.run_jets_test } ) {
	if ( test)
	    ++n_tests;
    }
    if ( n_tests > 1 )
	G4cerr << "Warning: chose more than one test to perform, but tests are meant to be mutually exclusive." << G4endl;
    
}

// Per-layer lists of the calorimeter (issue #162): lists of different length
// made the layer loops read past the end of a vector or throw
// std::out_of_range.
void Config_reader_func::Check_calorimeter_lists(const std::string &path, bool high_granularity)
{
    const Json::Value &geometry = configs["Geometry_definition"];
    auto size_error = [&]( const std::string &key, size_t expected, size_t actual, const std::string &reference ) {
        ConfigFatal( path, key + " has " + std::to_string( actual ) + " entries, expected " +
                               std::to_string( expected ) + " (" + reference + ")" );
    };
    struct System {
        const char *name, *pixels, *widths;
    };
    for ( const System &system : { System{ "ECAL", "Number_of_pixels_ECAL", "Width_of_ECAL_layers_in_X0" },
                                   System{ "HCAL", "Number_of_pixels_HCAL", "Width_of_HCAL_layers_in_Lambda_int" } } ) {
        // Low granularity: one entry per layer in each list.
        const std::string granularity = "Geometry_definition.Detector_granularity.";
        const std::string widths_key = granularity + system.widths;
        const Json::Value &widths = geometry["Detector_granularity"][system.widths];
        const size_t n_layers = widths.size();
        if ( n_layers == 0 )
            ConfigFatal( path, widths_key + " must list at least one " + system.name + " layer" );
        const std::string reference = "one per layer of " + widths_key;
        const size_t n_pixels = geometry["Detector_granularity"][system.pixels].size();
        if ( n_pixels != n_layers )
            size_error( granularity + system.pixels, n_layers, n_pixels, reference );
        const std::string noise_key = std::string( "Noise_in_" ) + system.name;
        const size_t n_noise = geometry[noise_key].size();
        if ( n_noise != n_layers )
            size_error( "Geometry_definition." + noise_key, n_layers, n_noise, reference );

        // High granularity: one list of sublayers per layer, pixels and widths
        // of the same shape.
        if ( !high_granularity )
            continue;
        const std::string high = "Geometry_definition.High_Granularity_detector.";
        const Json::Value &high_pixels = geometry["High_Granularity_detector"][system.pixels];
        const Json::Value &high_widths = geometry["High_Granularity_detector"][system.widths];
        if ( high_pixels.size() != n_layers )
            size_error( high + system.pixels, n_layers, high_pixels.size(), reference );
        if ( high_widths.size() != n_layers )
            size_error( high + system.widths, n_layers, high_widths.size(), reference );
        for ( Json::ArrayIndex layer = 0; layer < n_layers; ++layer ) {
            const std::string index = "[" + std::to_string( layer ) + "]";
            if ( high_pixels[layer].size() == 0 )
                ConfigFatal( path, high + system.pixels + index + " must list at least one sublayer" );
            if ( high_widths[layer].size() != high_pixels[layer].size() )
                size_error( high + system.widths + index, high_pixels[layer].size(), high_widths[layer].size(),
                            "one per sublayer of " + high + system.pixels + index );
        }
    }
}

// Mixture of the ECAL or HCAL absorber and active material (issue #162).
// Checks and construction share one loop, so that the custom-property row
// checked for a name is the one it is built with. A name that is neither a
// Geant4 NIST material nor already defined (a custom ECAL material used again
// for the HCAL) takes the next row of Characteristic_of_custom_material_for_*.
G4Material *Config_reader_func::Material_build(const std::string &path, const std::string &name)
{
    const Json::Value &geometry = configs["Geometry_definition"];
    const std::string materials_key = "Geometry_definition.Material_for_" + name;
    const std::string mixing_key = "Geometry_definition." + name + "_material_mixing_in_volume_proportion";
    const std::string custom_key = "Geometry_definition.Characteristic_of_custom_material_for_" + name;
    const Json::Value &names = geometry["Material_for_" + name];
    const Json::Value &mixing = geometry[name + "_material_mixing_in_volume_proportion"];
    const Json::Value &custom = geometry["Characteristic_of_custom_material_for_" + name];
    auto size_error = [&]( const std::string &key, size_t expected, size_t actual, const std::string &reference ) {
        ConfigFatal( path, key + " has " + std::to_string( actual ) + " entries, expected " +
                               std::to_string( expected ) + " (" + reference + ")" );
    };

    if ( names.size() == 0 )
        ConfigFatal( path, materials_key + " must list at least one material" );
    if ( mixing.size() != names.size() )
        size_error( mixing_key, names.size(), mixing.size(), "one per material of " + materials_key );
    double largest = 0;
    for ( const Json::Value &proportion : mixing ) {
        if ( !std::isfinite( proportion.asDouble() ) || proportion.asDouble() < 0 )
            ConfigFatal( path, mixing_key + " must hold numbers >= 0" );
        largest = std::max( largest, proportion.asDouble() );
    }
    if ( !( largest > 0 ) )
        ConfigFatal( path, mixing_key + " must have a positive sum" );

    G4NistManager *nist = G4NistManager::Instance();
    std::set<std::string> seen;
    std::vector<G4Material *> materials;
    Json::ArrayIndex n_custom = 0;
    // Built in list order, which fixes the Geant4 material indices.
    for ( const Json::Value &entry : names ) {
        const std::string material = entry.asString();
        if ( !seen.insert( material ).second )
            ConfigFatal( path, materials_key + " lists '" + material + "' more than once; give it one entry with the summed proportion" );
        G4Material *built = nist->FindOrBuildMaterial( material );
        if ( !built ) {
            const Json::ArrayIndex row = n_custom++;
            if ( row >= custom.size() )
                continue; // reported below with the full count
            const Json::Value &properties = custom[row];
            const bool complete = properties.size() == 3;
            const double z = complete ? properties[0].asDouble() : 0;
            const double a = complete ? properties[1].asDouble() * g / mole : 0;
            const double density = complete ? properties[2].asDouble() * g / cm3 : 0;
            // Above uranium the Geant4 bremsstrahlung model has no data (em0044)
            // and transport can hang; above 104 Geant4 aborts (mat060). A density
            // below universe_mean_density is raised to it with only a warning.
            if ( !( z >= 1 && z <= 92 ) || !( a > 0 ) || !std::isfinite( a ) ||
                 !( density >= universe_mean_density ) || !std::isfinite( density ) )
                ConfigFatal( path, custom_key + "[" + std::to_string( row ) + "] ('" + material +
                                       "') must be [Z in [1, 92], A > 0 (g/mole), density >= 1e-25 (g/cm3)]" );
            built = new G4Material( material, z, a, density );
        }
        materials.push_back( built );
    }
    if ( custom.size() != n_custom )
        size_error( custom_key, n_custom, custom.size(),
                    "one [Z, A, density] per material of " + materials_key +
                        " that is not a Geant4 NIST material or already defined for the ECAL" );

    // Only the ratios of the proportions matter. Scaling them so that the
    // largest is in [0.5, 1) keeps the products finite; a power of two leaves
    // the result unchanged to the last bit.
    int exponent = 0;
    std::frexp( largest, &exponent );
    std::vector<double> mass;
    long double total_mass = 0;
    long double total_volume = 0;
    for ( Json::ArrayIndex i = 0; i < mixing.size(); ++i ) {
        const double volume = std::ldexp( mixing[i].asDouble(), -exponent );
        mass.push_back( materials[i]->GetDensity() * volume );
        total_mass += mass.back();
        total_volume += volume;
    }
    const double density = total_mass / total_volume;
    if ( !std::isfinite( density ) || !( density > 0 ) )
        ConfigFatal( path, mixing_key + " and the densities of " + materials_key + " give no finite density" );
    G4Material *mixture = new G4Material( "Material_" + name, density, materials.size() );
    for ( size_t i = 0; i < materials.size(); ++i ) {
        const long double fraction = mass[i] / total_mass * 100 * perCent;
        mixture->AddMaterial( materials[i], fraction );
    }
    if ( !std::isfinite( mixture->GetRadlen() ) || !std::isfinite( mixture->GetNuclearInterLength() ) )
        ConfigFatal( path, mixing_key + " and " + materials_key + " give no finite radiation or interaction length" );
    return mixture;
}
void Config_reader_func::Fill_1D_vector(const Json::Value &Json_list, std::vector<std::vector<long double>> &vec)
{
    vec.clear();
    for (unsigned int i = 0; i < Json_list.size(); i++)
    {
        std::vector<long double> vec_elem;
        vec_elem.push_back(Json_list[i].asDouble());
        vec.push_back(vec_elem);
    }
}
void Config_reader_func::Fill_1D_vector(const Json::Value &Json_list, std::vector<float> &vec)
{
    vec.clear();
    for (unsigned int i = 0; i < Json_list.size(); i++)
    {
        vec.push_back(Json_list[i].asDouble());
    }
}
void Config_reader_func::Fill_1D_vector(const Json::Value &Json_list, std::vector<int> &vec)
{
    vec.clear();
    for (unsigned int i = 0; i < Json_list.size(); i++)
    {
        vec.push_back(Json_list[i].asInt());
    }
}
void Config_reader_func::Fill_1D_vector(const Json::Value &Json_list, std::vector<std::vector<int>> &vec)
{
    vec.clear();
    for (unsigned int i = 0; i < Json_list.size(); i++)
    {
        std::vector<int> vec_elem;
        vec_elem.push_back(Json_list[i].asUInt());
        vec.push_back(vec_elem);
    }
}
void Config_reader_func::Fill_1D_vector(const Json::Value &Json_list, std::vector<std::string> &vec)
{
    vec.clear();
    for (unsigned int i = 0; i < Json_list.size(); i++)
    {
        vec.push_back(Json_list[i].asString());
    }
}
void Config_reader_func::Fill_2D_vector(const Json::Value &Json_list, std::vector<std::vector<int>> &vec)
{
    vec.clear();
    for (unsigned int i = 0; i < Json_list.size(); i++)
    {
        std::vector<int> vec_elem;
        vec_elem.clear();
        for (unsigned int j = 0; j < Json_list[i].size(); j++)
        {
            vec_elem.push_back(Json_list[i][j].asUInt());
        }
        vec.push_back(vec_elem);
    }
}
void Config_reader_func::Fill_2D_vector(const Json::Value &Json_list, std::vector<std::vector<long double>> &vec)
{
    vec.clear();
    for (unsigned int i = 0; i < Json_list.size(); i++)
    {
        std::vector<long double> vec_elem;
        vec_elem.clear();
        for (unsigned int j = 0; j < Json_list[i].size(); j++)
        {
            vec_elem.push_back(Json_list[i][j].asDouble());
        }
        vec.push_back(vec_elem);
    }
}

std::string Resolve_relative_path(const std::string &file, const std::string &config_path)
{
    // Absolute paths and paths that exist relative to the working directory
    // are used as given; otherwise try relative to the configuration file.
    namespace fs = std::filesystem;
    const fs::path candidate(file);
    if ( candidate.is_absolute() || fs::exists( candidate ) )
        return file;
    const fs::path next_to_config = fs::path( config_path ).parent_path() / candidate;
    if ( fs::exists( next_to_config ) )
        return next_to_config.string();
    return file;
}

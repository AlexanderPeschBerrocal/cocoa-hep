#include "Run_metadata.hh"
#include "CSVReader.hh"
#include "Root_random_seed.hh"
#include "VolumeRoles.hh"

#include "CocoaVersion.hh" // generated at build time, see cmake/CocoaGitVersion.cmake
#include "GdmlTrackerImport.hh"
#include "Config_reader_var.hh"
#include "Track_limits.hh"
#include "GeometryMaterialWriter.hh"
#include "Truth_record_data.hh"
#include "TruthRecordGraph.hh"

#include "G4BooleanSolid.hh"
#include "G4DisplacedSolid.hh"
#include "G4Element.hh"
#include "G4IonisParamMat.hh"
#include "G4LogicalVolume.hh"
#include "G4LogicalVolumeStore.hh"
#include "G4Material.hh"
#include "G4Navigator.hh"
#include "G4SystemOfUnits.hh"
#include "G4TessellatedSolid.hh"
#include "G4VFacet.hh"
#include "G4TransportationManager.hh"
#include "G4Tubs.hh"
#include "G4VPhysicalVolume.hh"
#include "G4VSolid.hh"
#include "G4Version.hh"

#include "Pythia8/Pythia.h"

#include "TMD5.h"
#include <json/json.h>
#include "TROOT.h"
#include "TTree.h"

#include <unistd.h>

#include <cstdio>
#include <ctime>
#include <fstream>
#include <sstream>
#include <string>
#include <unordered_map>

namespace
{
std::string g_start_time_utc;

std::string NowUtc()
{
    const std::time_t now = std::time(nullptr);
    char buffer[32];
    std::strftime(buffer, sizeof(buffer), "%Y-%m-%dT%H:%M:%SZ", std::gmtime(&now));
    return buffer;
}

std::string HostName()
{
    char buffer[256] = {0};
    if (gethostname(buffer, sizeof(buffer) - 1) != 0)
        return "unknown";
    return buffer;
}

// MD5 over every placed volume: path, copy number, placement, solid parameters
// and material properties (not only the name). Identical geometries give
// identical fingerprints, different ones different fingerprints.
//
// Version 2 (issue #171) writes the solids' StreamInfo at 17 significant
// digits and, explicitly at round-trip precision, the operands and operand
// transforms of Boolean solids and every facet vertex of tessellated solids.
// Version 1 wrote StreamInfo at 6 digits, so a Boolean cut moved by 0.1 um or a
// moved mesh vertex kept the fingerprint. Version 1 is still computed
// (RunInfo.geometry_fingerprint_v1) to match files written before.
class GeometryFingerprint
{
public:
    static constexpr int kVersion = 2;
    explicit GeometryFingerprint(int version = kVersion) : m_version(version) {}

    std::string Compute(const G4VPhysicalVolume *world)
    {
        Add(world, "");
        m_md5.Final();
        return m_md5.AsString();
    }

private:
    void Add(const G4VPhysicalVolume *pv, const std::string &parent_path)
    {
        const G4LogicalVolume *lv = pv->GetLogicalVolume();
        const std::string path = parent_path + "/" + pv->GetName() + "#" + std::to_string(pv->GetCopyNo());
        const G4ThreeVector t = pv->GetTranslation();
        const G4RotationMatrix r = pv->GetObjectRotationValue();

        // Full double precision: equal fingerprints must mean equal inputs.
        char placement[512];
        std::snprintf(placement, sizeof(placement),
                      "|%.17g %.17g %.17g|%.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g|",
                      t.x(), t.y(), t.z(), r.xx(), r.xy(), r.xz(), r.yx(), r.yy(), r.yz(), r.zx(), r.zy(), r.zz());

        std::string record = path + placement + lv->GetName() + "|" +
                             MaterialDescription(lv->GetMaterial()) + "|" +
                             SolidDescription(lv->GetSolid()) + "\n";
        m_md5.Update(reinterpret_cast<const UChar_t *>(record.data()), record.size());

        for (size_t i = 0; i < lv->GetNoDaughters(); ++i)
            Add(lv->GetDaughter(i), path);
    }

    const std::string &SolidDescription(G4VSolid *solid)
    {
        auto cached = m_solids.find(solid);
        if (cached != m_solids.end())
            return cached->second;
        std::ostringstream description;
        description.precision(m_version >= 2 ? 17 : 6);
        solid->StreamInfo(description);
        if (m_version >= 2)
            ExactSolid(solid, description);
        return m_solids.emplace(solid, description.str()).first->second;
    }

    // Parameters StreamInfo does not give at round-trip precision.
    static void ExactSolid(const G4VSolid *solid, std::ostringstream &out)
    {
        char number[32];
        auto put = [&](double value) {
            std::snprintf(number, sizeof(number), " %.17g", value);
            out << number;
        };
        if (const auto *displaced = dynamic_cast<const G4DisplacedSolid *>(solid))
        {
            const G4ThreeVector t = displaced->GetObjectTranslation();
            const G4RotationMatrix r = displaced->GetObjectRotation();
            out << "\n[displaced";
            for (double v : {t.x(), t.y(), t.z(), r.xx(), r.xy(), r.xz(), r.yx(), r.yy(), r.yz(), r.zx(), r.zy(), r.zz()})
                put(v);
            ExactSolid(displaced->GetConstituentMovedSolid(), out);
            out << "]";
        }
        else if (const auto *boolean = dynamic_cast<const G4BooleanSolid *>(solid))
        {
            out << "\n[" << boolean->GetEntityType() << " " << boolean->GetName();
            ExactSolid(boolean->GetConstituentSolid(0), out);
            ExactSolid(boolean->GetConstituentSolid(1), out);
            out << "]";
        }
        else if (const auto *mesh = dynamic_cast<const G4TessellatedSolid *>(solid))
        {
            out << "\n[tessellated " << mesh->GetNumberOfFacets();
            for (G4int i = 0; i < mesh->GetNumberOfFacets(); ++i)
            {
                const G4VFacet *facet = mesh->GetFacet(i);
                out << " f" << facet->GetNumberOfVertices();
                for (G4int j = 0; j < facet->GetNumberOfVertices(); ++j)
                {
                    const G4ThreeVector v = facet->GetVertex(j);
                    for (double c : {v.x(), v.y(), v.z()})
                        put(c);
                }
            }
            out << "]";
        }
        else
        {
            out << "\n[" << solid->GetEntityType() << " " << solid->GetName() << "]";
        }
    }

    // The name alone is not enough: materials with different properties can
    // share a name (density-scaled materials, whose names round the scale
    // factor, or a material changed in the code without renaming it). Include
    // what enters the physics tables: density, state, temperature, pressure,
    // mean excitation energy and the element composition.
    const std::string &MaterialDescription(const G4Material *material)
    {
        static const std::string none;
        if (!material)
            return none;
        auto cached = m_materials.find(material);
        if (cached != m_materials.end())
            return cached->second;
        std::ostringstream description;
        description.precision(17);
        description << material->GetName() << " rho=" << material->GetDensity()
                    << " state=" << static_cast<int>(material->GetState())
                    << " T=" << material->GetTemperature() << " P=" << material->GetPressure()
                    << " I=" << material->GetIonisation()->GetMeanExcitationEnergy();
        const G4ElementVector *elements = material->GetElementVector();
        const G4double *mass_fractions = material->GetFractionVector();
        for (size_t i = 0; i < material->GetNumberOfElements(); ++i)
        {
            const G4Element *element = (*elements)[i];
            description << " " << element->GetName() << ":Z=" << element->GetZ()
                        << ",A=" << element->GetA() << ",w=" << mass_fractions[i];
        }
        return m_materials.emplace(material, description.str()).first->second;
    }

    int m_version;
    TMD5 m_md5;
    std::unordered_map<const G4VSolid *, std::string> m_solids;
    std::unordered_map<const G4Material *, std::string> m_materials;
};
} // namespace

long long Run_metadata::RunKey()
{
    const Config_reader_var &config = Config_reader_var::GetInstance();
    TMD5 md5;
    // Every field with its name and length, so that no two different inputs
    // give the same byte stream.
    auto add = [&md5](const std::string &name, const std::string &value) {
        const std::string record = name + "=" + std::to_string(value.size()) + ":" + value + "\n";
        md5.Update(reinterpret_cast<const UChar_t *>(record.data()), record.size());
    };
    // The configuration without Output_file_path, which does not change the
    // events: jobs that differ only in where they write are the same run.
    // Canonical JSON (comments dropped, members sorted) as read by jsoncpp.
    std::string configuration = config.config_json_text;
    {
        Json::CharReaderBuilder reader;
        reader["allowComments"] = true;
        Json::Value root;
        std::string errors;
        std::istringstream stream(config.config_json_text);
        if (Json::parseFromStream(reader, stream, &root, &errors) && root.isObject())
        {
            root.removeMember("Output_file_path");
            Json::StreamWriterBuilder writer;
            writer["indentation"] = "";
            writer["commentStyle"] = "None";
            writer["precision"] = 17;
            configuration = Json::writeString(writer, root);
        }
    }
    add("config", configuration);
    add("geometry_variation_json", config.tracker_variation.json);
    add("tracker_gdml_md5", config.tracker_gdml.md5);
    add("macro_applied", config.macro_applied);
    // The events read, not only the file name in macro_applied (issue #365).
    // Left out if there are none, so other jobs keep their keys.
    if (!config.hepmc_events_md5.empty())
        add("hepmc_events_md5", config.hepmc_events_md5);
    // Content, not only the path relative to the working directory (issue #102).
    add("calibration_md5", CSVReader::GetInstance().TablesMD5());
    add("run_seed", std::to_string(config.run_seed));
    UChar_t digest[16];
    md5.Final(digest);
    unsigned long long key = 0;
    for (int i = 0; i < 8; ++i)
        key = (key << 8) | digest[i];
    return static_cast<long long>(key & 0x7fffffffffffffffULL);
}

void Run_metadata::BeginRun()
{
    Track_limits::Get().Reset();
    TruthRecordGraph::GetInstance().run_summary = {};
    g_start_time_utc = NowUtc();
    Config_reader_var::GetInstance().run_key = RunKey();
}

void Run_metadata::Write(int n_events_processed)
{
    Config_reader_var &config = Config_reader_var::GetInstance();
    Truth_record_data &truth = Truth_record_data::GetInstance();

    // ---- RunInfo ----------------------------------------------------------
    int schema_version = kSchemaVersion;
    std::string git_commit = COCOA_GIT_COMMIT;
    std::string git_describe = COCOA_GIT_DESCRIBE;
    int git_dirty = COCOA_GIT_DIRTY;
    std::string geant4_version = G4Version;
    std::string root_version = gROOT->GetVersion();
    char pythia_buffer[16];
    std::snprintf(pythia_buffer, sizeof(pythia_buffer), "%.3f", static_cast<double>(PYTHIA_VERSION));
    std::string pythia8_version = pythia_buffer;
    std::string physics_list = "FTFP_BERT";
    std::string command_line = config.command_line;
    std::string config_path = config.config_path;
    std::string config_json = config.config_json_text;
    std::string macro_path = config.macro_path_used;
    std::string macro_text = config.macro_text;   // read once before execution (#180)
    std::string macro_applied = config.macro_applied;
    std::string output_path = config.Output_file_path;
    Long64_t run_seed = config.run_seed;
    Long64_t run_key = config.run_key;
    std::string hepmc_events_md5 = config.hepmc_events_md5;
    UInt_t root_random_seed = config.root_random_seed;
    int root_random_seed_version = RootRandomSeed::kVersion;
    int n_events_requested = config.n_events_requested;
    int n_processed = n_events_processed;
    std::string type_of_running = config.Type_of_running;

    const G4VPhysicalVolume *world = G4TransportationManager::GetTransportationManager()
                                         ->GetNavigatorForTracking()
                                         ->GetWorldVolume();
    std::string geometry_fingerprint = world ? GeometryFingerprint().Compute(world) : "";
    int geometry_fingerprint_version = GeometryFingerprint::kVersion;
    std::string geometry_fingerprint_v1 = world ? GeometryFingerprint(1).Compute(world) : "";

    float tracker_r_max = 0.f;
    float tracker_abs_z_max = 0.f;
    float calorimeter_max_abs_eta = static_cast<float>(config.max_eta_endcap);
    if (const G4LogicalVolume *inner = VolumeRoles::TrackerRegion())
    {
        if (const auto *tubs = dynamic_cast<const G4Tubs *>(inner->GetSolid()))
        {
            tracker_r_max = tubs->GetOuterRadius() / mm;
            tracker_abs_z_max = tubs->GetZHalfLength() / mm;
        }
    }

    const Truth_record_var &record = config.truth_record;
    int truth_secondary_conversions = record.record_secondary_conversions;
    // The thresholds are double throughout, as applied: a float would record a
    // tiny positive cut as 0, which means "off", and a huge one as infinity (#223).
    double truth_conversion_e_min = record.conversion_secondary_photon_e_min;
    int truth_secondary_nuclear = record.record_secondary_nuclear_interactions;
    double truth_nuclear_hadron_ekin_min = record.nuclear_secondary_hadron_ekin_min;
    double truth_nuclear_daughter_ekin_min = record.nuclear_daughter_ekin_min;

    double fiducial_pt_min = config.fiducial_cuts.pt_min;
    double fiducial_e_min = config.fiducial_cuts.e_min;
    double fiducial_eta_max = config.fiducial_cuts.eta_max;
    double fiducial_dr_cut = config.fiducial_cuts.dR_cut;
    float magnetic_field = config.fieldValue / tesla;
    const Track_limits &limits = Track_limits::Get();
    // Double, as used by the transport: as float, distinct limits were recorded
    // as the same value and a tiny positive limit as 0, the "disabled" value (#194).
    double max_charged_track_length_in_field = config.max_charged_track_length_in_field / mm;
    Long64_t n_field_length_kills = limits.field_length_kills;
    double field_length_kill_ekin = limits.field_length_kill_ekin;
    Long64_t n_step_limit_kills = limits.step_limit_kills;
    double step_limit_kill_ekin = limits.step_limit_kill_ekin;
    int calorimeter_cell_volumes = config.calorimeter_cell_volumes;
    double calorimeter_neutron_ekin_cut = config.calorimeter_neutron_ekin_cut / MeV;
    double calorimeter_time_cut = config.calorimeter_time_cut / ns;
    int kill_particles_entering_calorimeter = config.kill_particles_entering_calorimeter;
    Long64_t n_neutron_ekin_kills = limits.neutron_ekin_kills;
    double neutron_ekin_kill_ekin = limits.neutron_ekin_kill_ekin;
    Long64_t n_time_kills = limits.time_kills;
    double time_kill_ekin = limits.time_kill_ekin;
    Long64_t n_calorimeter_entry_kills = limits.calorimeter_entry_kills;
    double calorimeter_entry_kill_ekin = limits.calorimeter_entry_kill_ekin;
    Long64_t n_calorimeter_start_kills = limits.calorimeter_start_kills;
    double calorimeter_start_kill_ekin = limits.calorimeter_start_kill_ekin;
    Long64_t n_calo_deposits_outside_cells = limits.calo_deposits_outside_cells;
    double calo_deposits_outside_cells_mev = limits.calo_deposits_outside_cells_mev;
    // Generator weights (issue #112) and particles without a Geant4 start (#61).
    const TruthRecordGraph::RunSummary &generator = TruthRecordGraph::GetInstance().run_summary;
    std::string gen_weight_names;
    {
        Json::Value names(Json::arrayValue);
        for (const std::string &name : generator.weight_names)
            names.append(name);
        Json::StreamWriterBuilder writer;
        writer["indentation"] = "";
        gen_weight_names = Json::writeString(writer, names);
    }
    Long64_t n_generator_particles_lost = generator.n_lost;
    double generator_particles_lost_e = generator.e_lost;
    if (generator.n_lost > 0)
    {
        std::ostringstream message;   // std::cout keeps the format of other output
        message << generator.n_lost << " generator particles (" << generator.e_lost
                << " MeV) passed the cuts but were not simulated: no origin in the tracker region, or a"
                << " start outside the world (gen_n_lost)";
        std::cout << "COCOA: warning: " << message.str() << std::endl;
    }
    // Tracking and PFlow tables, as read (issue #102). The paths of the job are
    // separate, so that the other two fields are equal for equal tables.
    std::string calibration_md5 = CSVReader::GetInstance().TablesMD5();
    std::string calibration_tables, calibration_paths;
    {
        Json::Value tables(Json::arrayValue), paths(Json::arrayValue);
        for (const CSVReader::Table &table : CSVReader::GetInstance().Tables())
        {
            Json::Value entry;
            entry["path"] = table.path;
            entry["md5"] = table.md5;
            entry["text"] = table.text;
            tables.append(entry);
            paths.append(table.resolved_path);
        }
        Json::StreamWriterBuilder writer;
        writer["indentation"] = "";
        calibration_tables = Json::writeString(writer, tables);
        calibration_paths = Json::writeString(writer, paths);
    }
    int use_inner_detector = config.use_inner_detector;
    int use_detailed_tracker_material = config.use_detailed_tracker_material;
    int use_id_support = config.use_ID_support;
    // Effective layer backing (issue #82): the material actually placed (after
    // a variation's material_override / density_scale) and its thickness.
    std::string layer_backing_material;
    // The volumes COCOA registered when it built the backing, not a volume
    // found by name: an imported GDML volume can have the same name (#202).
    if (const G4LogicalVolume *backing = VolumeRoles::LayerBacking())
        layer_backing_material = backing->GetMaterial()->GetName();
    // No backing volume (Use_inner_detector false): material empty, thickness 0.
    float layer_backing_thickness = layer_backing_material.empty() ? 0.f
        : config.layer_backing_thickness > 0 ? config.layer_backing_thickness / mm : 0.35f;
    // Tracker read from a GDML file (empty file: COCOA's own tracker).
    std::string tracker_layout = config.tracker_gdml.Enabled() ? "" : config.tracker_layout;
    std::string tracker_gdml_file = config.tracker_gdml.file;
    std::string tracker_gdml_md5 = config.tracker_gdml.md5;
    std::string tracker_gdml_name_prefix = config.tracker_gdml.name_prefix;
    int tracker_gdml_placements_checked = GdmlTrackerImport::InternalOverlaps().checked;
    int tracker_gdml_placements_overlapping = GdmlTrackerImport::InternalOverlaps().overlapping;
    std::string tracker_gdml_volumes;
    for (const std::string &volume : config.tracker_gdml.volumes)
        tracker_gdml_volumes += (tracker_gdml_volumes.empty() ? "" : ",") + volume;
    std::string geometry_variation_name = config.tracker_variation.name;
    std::string geometry_variation_source = config.tracker_variation.source;
    std::string geometry_variation_json = config.tracker_variation.json;

    std::string start_time = g_start_time_utc;
    std::string end_time = NowUtc();
    std::string host = HostName();

    TTree run_info("RunInfo", "COCOA run metadata (docs/output_schema.md)");
    run_info.Branch("schema_version", &schema_version, "schema_version/I");
    run_info.Branch("cocoa_git_commit", &git_commit);
    run_info.Branch("cocoa_git_describe", &git_describe);
    run_info.Branch("cocoa_git_dirty", &git_dirty, "cocoa_git_dirty/I");
    run_info.Branch("geant4_version", &geant4_version);
    run_info.Branch("root_version", &root_version);
    run_info.Branch("pythia8_version", &pythia8_version);
    run_info.Branch("physics_list", &physics_list);
    run_info.Branch("command_line", &command_line);
    run_info.Branch("config_path", &config_path);
    run_info.Branch("config_json", &config_json);
    run_info.Branch("macro_path", &macro_path);
    run_info.Branch("macro_text", &macro_text);
    run_info.Branch("macro_applied", &macro_applied);
    run_info.Branch("output_path", &output_path);
    run_info.Branch("run_seed", &run_seed, "run_seed/L");
    run_info.Branch("run_key", &run_key, "run_key/L");
    run_info.Branch("hepmc_events_md5", &hepmc_events_md5);
    run_info.Branch("root_random_seed", &root_random_seed, "root_random_seed/i");
    run_info.Branch("root_random_seed_version", &root_random_seed_version, "root_random_seed_version/I");
    run_info.Branch("n_events_requested", &n_events_requested, "n_events_requested/I");
    run_info.Branch("n_events_processed", &n_processed, "n_events_processed/I");
    run_info.Branch("type_of_running", &type_of_running);
    run_info.Branch("geometry_fingerprint", &geometry_fingerprint);
    run_info.Branch("geometry_fingerprint_version", &geometry_fingerprint_version, "geometry_fingerprint_version/I");
    run_info.Branch("geometry_fingerprint_v1", &geometry_fingerprint_v1);
    run_info.Branch("tracker_region_r_max_mm", &tracker_r_max, "tracker_region_r_max_mm/F");
    run_info.Branch("tracker_region_abs_z_max_mm", &tracker_abs_z_max, "tracker_region_abs_z_max_mm/F");
    run_info.Branch("calorimeter_max_abs_eta", &calorimeter_max_abs_eta, "calorimeter_max_abs_eta/F");
    run_info.Branch("truth_record_secondary_conversions", &truth_secondary_conversions, "truth_record_secondary_conversions/I");
    run_info.Branch("truth_record_conversion_secondary_photon_e_min_mev", &truth_conversion_e_min, "truth_record_conversion_secondary_photon_e_min_mev/D");
    run_info.Branch("truth_record_secondary_nuclear", &truth_secondary_nuclear, "truth_record_secondary_nuclear/I");
    run_info.Branch("truth_record_nuclear_secondary_hadron_ekin_min_mev", &truth_nuclear_hadron_ekin_min, "truth_record_nuclear_secondary_hadron_ekin_min_mev/D");
    run_info.Branch("truth_record_nuclear_daughter_ekin_min_mev", &truth_nuclear_daughter_ekin_min, "truth_record_nuclear_daughter_ekin_min_mev/D");
    run_info.Branch("fiducial_pt_min_gev", &fiducial_pt_min, "fiducial_pt_min_gev/D");
    run_info.Branch("fiducial_e_min_gev", &fiducial_e_min, "fiducial_e_min_gev/D");
    run_info.Branch("fiducial_eta_max", &fiducial_eta_max, "fiducial_eta_max/D");
    run_info.Branch("fiducial_dr_cut", &fiducial_dr_cut, "fiducial_dr_cut/D");
    run_info.Branch("magnetic_field_tesla", &magnetic_field, "magnetic_field_tesla/F");
    run_info.Branch("max_charged_track_length_in_field_mm", &max_charged_track_length_in_field, "max_charged_track_length_in_field_mm/D");
    run_info.Branch("n_tracks_killed_field_length", &n_field_length_kills, "n_tracks_killed_field_length/L");
    run_info.Branch("killed_field_length_ekin_mev", &field_length_kill_ekin, "killed_field_length_ekin_mev/D");
    run_info.Branch("n_tracks_killed_step_limit", &n_step_limit_kills, "n_tracks_killed_step_limit/L");
    run_info.Branch("killed_step_limit_ekin_mev", &step_limit_kill_ekin, "killed_step_limit_ekin_mev/D");
    run_info.Branch("calorimeter_cell_volumes", &calorimeter_cell_volumes, "calorimeter_cell_volumes/I");
    run_info.Branch("calorimeter_neutron_ekin_cut_mev", &calorimeter_neutron_ekin_cut, "calorimeter_neutron_ekin_cut_mev/D");
    run_info.Branch("calorimeter_time_cut_ns", &calorimeter_time_cut, "calorimeter_time_cut_ns/D");
    run_info.Branch("kill_particles_entering_calorimeter", &kill_particles_entering_calorimeter, "kill_particles_entering_calorimeter/I");
    run_info.Branch("n_tracks_killed_neutron_ekin", &n_neutron_ekin_kills, "n_tracks_killed_neutron_ekin/L");
    run_info.Branch("killed_neutron_ekin_ekin_mev", &neutron_ekin_kill_ekin, "killed_neutron_ekin_ekin_mev/D");
    run_info.Branch("n_tracks_killed_time", &n_time_kills, "n_tracks_killed_time/L");
    run_info.Branch("killed_time_ekin_mev", &time_kill_ekin, "killed_time_ekin_mev/D");
    run_info.Branch("n_tracks_killed_calorimeter_entry", &n_calorimeter_entry_kills, "n_tracks_killed_calorimeter_entry/L");
    run_info.Branch("killed_calorimeter_entry_ekin_mev", &calorimeter_entry_kill_ekin, "killed_calorimeter_entry_ekin_mev/D");
    run_info.Branch("n_tracks_killed_calorimeter_start", &n_calorimeter_start_kills, "n_tracks_killed_calorimeter_start/L");
    run_info.Branch("killed_calorimeter_start_ekin_mev", &calorimeter_start_kill_ekin, "killed_calorimeter_start_ekin_mev/D");
    run_info.Branch("n_calo_deposits_outside_cells", &n_calo_deposits_outside_cells, "n_calo_deposits_outside_cells/L");
    run_info.Branch("calo_deposits_outside_cells_mev", &calo_deposits_outside_cells_mev, "calo_deposits_outside_cells_mev/D");
    run_info.Branch("gen_weight_names", &gen_weight_names);
    run_info.Branch("n_generator_particles_lost", &n_generator_particles_lost, "n_generator_particles_lost/L");
    run_info.Branch("generator_particles_lost_e_mev", &generator_particles_lost_e, "generator_particles_lost_e_mev/D");
    run_info.Branch("calibration_md5", &calibration_md5);
    run_info.Branch("calibration_tables", &calibration_tables);
    run_info.Branch("calibration_paths", &calibration_paths);
    run_info.Branch("use_inner_detector", &use_inner_detector, "use_inner_detector/I");
    run_info.Branch("use_detailed_tracker_material", &use_detailed_tracker_material, "use_detailed_tracker_material/I");
    run_info.Branch("use_id_support", &use_id_support, "use_id_support/I");
    run_info.Branch("layer_backing_material", &layer_backing_material);
    run_info.Branch("layer_backing_thickness_mm", &layer_backing_thickness, "layer_backing_thickness_mm/F");
    run_info.Branch("tracker_layout", &tracker_layout);
    run_info.Branch("tracker_gdml_file", &tracker_gdml_file);
    run_info.Branch("tracker_gdml_md5", &tracker_gdml_md5);
    run_info.Branch("tracker_gdml_volumes", &tracker_gdml_volumes);
    run_info.Branch("tracker_gdml_name_prefix", &tracker_gdml_name_prefix);
    run_info.Branch("tracker_gdml_placements_checked", &tracker_gdml_placements_checked, "tracker_gdml_placements_checked/I");
    run_info.Branch("tracker_gdml_placements_overlapping", &tracker_gdml_placements_overlapping, "tracker_gdml_placements_overlapping/I");
    run_info.Branch("geometry_variation_name", &geometry_variation_name);
    run_info.Branch("geometry_variation_source", &geometry_variation_source);
    run_info.Branch("geometry_variation_json", &geometry_variation_json);
    run_info.Branch("start_time_utc", &start_time);
    run_info.Branch("end_time_utc", &end_time);
    run_info.Branch("host", &host);
    run_info.Fill();
    run_info.Write();

    // ---- Materials --------------------------------------------------------
    int material_idx = -1;
    std::string material_name;
    float density = 0.f, x0 = 0.f, lambda = 0.f, z_eff = 0.f, a_eff = 0.f;
    TTree materials("Materials", "Geant4 materials, target of *_material_idx");
    materials.Branch("material_idx", &material_idx, "material_idx/I");
    materials.Branch("name", &material_name);
    materials.Branch("density_g_cm3", &density, "density_g_cm3/F");
    materials.Branch("x0_mm", &x0, "x0_mm/F");
    materials.Branch("lambda_mm", &lambda, "lambda_mm/F");
    materials.Branch("z_eff", &z_eff, "z_eff/F");
    materials.Branch("a_eff_g_mol", &a_eff, "a_eff_g_mol/F");
    for (const G4Material *material : *G4Material::GetMaterialTable())
    {
        material_idx = static_cast<int>(material->GetIndex());
        material_name = material->GetName();
        density = material->GetDensity() / (g / cm3);
        x0 = material->GetRadlen() / mm;
        lambda = material->GetNuclearInterLength() / mm;
        double z = 0.0, a = 0.0;
        GeometryMaterialWriter::EffectiveZA(material, z, a);
        z_eff = z;
        a_eff = a;
        materials.Fill();
    }
    materials.Write();

    // ---- Volumes ----------------------------------------------------------
    int volume_idx = -1;
    std::string volume_name;
    int volume_material_idx = -1;
    int in_tracker = 0;
    TTree volumes("Volumes", "Geant4 logical volumes, target of *_volume_idx");
    volumes.Branch("volume_idx", &volume_idx, "volume_idx/I");
    volumes.Branch("name", &volume_name);
    volumes.Branch("material_idx", &volume_material_idx, "material_idx/I");
    volumes.Branch("in_tracker", &in_tracker, "in_tracker/I");
    const G4LogicalVolumeStore *store = G4LogicalVolumeStore::GetInstance();
    for (size_t i = 0; i < store->size(); ++i)
    {
        const G4LogicalVolume *lv = (*store)[i];
        volume_idx = truth.VolumeIndex(lv);
        volume_name = lv->GetName();
        volume_material_idx = lv->GetMaterial() ? static_cast<int>(lv->GetMaterial()->GetIndex()) : -1;
        in_tracker = truth.InTracker(lv) ? 1 : 0;
        volumes.Fill();
    }
    volumes.Write();
}

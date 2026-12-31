#include "TrackerGeometryVariation.hh"
#include "Json_numbers.hh"

#include "G4SystemOfUnits.hh"
#include "G4PhysicalConstants.hh"

#include <json/json.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <set>
#include <sstream>
#include <stdexcept>

namespace {

[[noreturn]] void Fail(const std::string &source, const std::string &message)
{
    throw std::runtime_error("Tracker geometry variation (" + source + "): " + message);
}

void CheckKeys(const Json::Value &object, const std::set<std::string> &allowed,
               const std::string &where, const std::string &source)
{
    if (!object.isObject())
        Fail(source, where + " must be a JSON object");
    for (const auto &key : object.getMemberNames())
        if (!allowed.count(key))
            Fail(source, "unknown key '" + key + "' in " + where);
}

double Number(const Json::Value &object, const std::string &key, const std::string &where,
              const std::string &source, bool required, double fallback = 0.)
{
    if (!object.isMember(key)) {
        if (required)
            Fail(source, where + " needs '" + key + "'");
        return fallback;
    }
    const Json::Value &value = object[key];
    if (!value.isNumeric() || !std::isfinite(value.asDouble()))
        Fail(source, where + ": '" + key + "' must be a finite number");
    return value.asDouble();
}

int Integer(const Json::Value &object, const std::string &key, const std::string &where,
            const std::string &source, int fallback)
{
    if (!object.isMember(key))
        return fallback;
    if (!object[key].isInt())
        Fail(source, where + ": '" + key + "' must be an integer");
    return object[key].asInt();
}

std::string Text(const Json::Value &object, const std::string &key, const std::string &where,
                 const std::string &source, bool required)
{
    if (!object.isMember(key)) {
        if (required)
            Fail(source, where + " needs '" + key + "'");
        return "";
    }
    if (!object[key].isString())
        Fail(source, where + ": '" + key + "' must be a string");
    return object[key].asString();
}

void CheckComponent(const std::string &component, const std::string &where,
                    const std::string &source, bool allowAll)
{
    if (allowAll && component == "all")
        return;
    const auto &names = TrackerGeometryVariation::ComponentNames();
    if (std::find(names.begin(), names.end(), component) == names.end()) {
        std::string list;
        for (const auto &name : names)
            list += (list.empty() ? "" : ", ") + name;
        Fail(source, "unknown component '" + component + "' in " + where +
                     " (known: " + list + (allowAll ? ", all" : "") + ")");
    }
}

void CheckRange(double low, double high, const std::string &what, const std::string &where,
                const std::string &source)
{
    if (!(high > low))
        Fail(source, where + ": " + what + "_max must be larger than " + what + "_min");
}

} // namespace

double ModulatedShellSpec::Factor(double phi, double z) const
{
    double factor = baseline;
    for (const auto &mode : modes) {
        double term = mode.amplitude * std::cos(mode.m_phi * (phi - mode.phi0));
        if (mode.sigma_z > 0.)
            term *= std::exp(-0.5 * std::pow((z - mode.z0) / mode.sigma_z, 2));
        factor += term;
    }
    return factor;
}

const std::vector<std::string> &TrackerGeometryVariation::DetailedComponentNames()
{
    static const std::vector<std::string> names = {
        "beam_pipe",
        "pixel_support_tube",
        "pixel_support_tube_rails",
        "barrel_carbon_supports",
        "cooling_pipes",
        "coolant",
        "electronics_boards",
        "electronics_copper",
        "endcap_backing",
        "cable_bundle",
        "service_endplates",
        "service_endplates_copper",
        // Only built with Tracker_layout "lhc_like" (docs/tracker_layouts.md).
        "strip_module_extra",
        "barrel_cables",
        "pixel_services",
        "pixel_flange_services",
        "transition_services",
        "endcap_disk_services",
        "endcap_services",
    };
    return names;
}

const std::vector<std::string> &TrackerGeometryVariation::ComponentNames()
{
    static const std::vector<std::string> names = [] {
        std::vector<std::string> all = {"silicon_layers", "layer_backing", "id_support"};
        const auto &detailed = DetailedComponentNames();
        all.insert(all.end(), detailed.begin(), detailed.end());
        return all;
    }();
    return names;
}

bool TrackerGeometryVariation::IsDetailedComponent(const std::string &component)
{
    const auto &names = DetailedComponentNames();
    return std::find(names.begin(), names.end(), component) != names.end();
}

TrackerGeometryVariation TrackerGeometryVariation::FromFile(const std::string &path)
{
    std::ifstream file(path, std::ifstream::binary);
    if (!file)
        Fail(path, "cannot open file");
    std::stringstream text;
    text << file.rdbuf();
    Json::CharReaderBuilder builder;
    builder["allowComments"] = true;
    builder["rejectDupKeys"] = true;
    // A second object or trailing text was ignored (issue #152).
    builder["failIfExtra"] = true;
    Json::Value root;
    std::string errors;
    if (!Json::parseFromStream(builder, text, &root, &errors))
        Fail(path, "invalid JSON: " + errors);
    // An inline variation is checked with the configuration that contains it.
    std::vector<std::string> underflows;
    CheckNumberUnderflow(root, "", text.str(), underflows);
    if (!underflows.empty())
        Fail(path, underflows.front());
    return FromJson(root, path);
}

TrackerGeometryVariation TrackerGeometryVariation::FromJson(const Json::Value &root,
                                                            const std::string &source)
{
    CheckKeys(root,
              {"name", "description", "components", "density_scale", "material_override",
               "pixel_support_tube", "barrel_service_dr_mm", "extra_volumes",
               "modulated_shells"},
              "the variation", source);

    TrackerGeometryVariation variation;
    variation.source = source;
    {
        Json::StreamWriterBuilder writer;
        writer["indentation"] = "";
        writer["commentStyle"] = "None";
        variation.json = Json::writeString(writer, root);
    }
    variation.name = Text(root, "name", "the variation", source, true);
    if (variation.name.empty())
        Fail(source, "'name' must not be empty");
    variation.description = Text(root, "description", "the variation", source, false);

    if (root.isMember("components")) {
        const Json::Value &components = root["components"];
        if (!components.isObject())
            Fail(source, "'components' must be an object of component: true/false");
        for (const auto &component : components.getMemberNames()) {
            CheckComponent(component, "components", source, false);
            if (!IsDetailedComponent(component))
                Fail(source, "component '" + component +
                             "' cannot be switched off; only detailed tracker components can");
            if (!components[component].isBool())
                Fail(source, "components: '" + component + "' must be true or false");
            variation.components[component] = components[component].asBool();
        }
    }

    if (root.isMember("density_scale")) {
        const Json::Value &scales = root["density_scale"];
        if (!scales.isObject())
            Fail(source, "'density_scale' must be an object of component: factor");
        for (const auto &component : scales.getMemberNames()) {
            CheckComponent(component, "density_scale", source, true);
            const double scale = Number(scales, component, "density_scale", source, true);
            if (!(scale > 0.))
                Fail(source, "density_scale: '" + component + "' must be positive");
            variation.density_scale[component] = scale;
        }
    }

    if (root.isMember("material_override")) {
        const Json::Value &overrides = root["material_override"];
        if (!overrides.isObject())
            Fail(source, "'material_override' must be an object of component: material");
        for (const auto &component : overrides.getMemberNames()) {
            CheckComponent(component, "material_override", source, false);
            variation.material_override[component] =
                Text(overrides, component, "material_override", source, true);
        }
    }

    if (root.isMember("pixel_support_tube")) {
        const Json::Value &pst = root["pixel_support_tube"];
        CheckKeys(pst, {"dr_mm", "dx_mm", "dy_mm", "dz_mm"}, "pixel_support_tube", source);
        variation.pixel_support_tube.dr = Number(pst, "dr_mm", "pixel_support_tube", source, false) * mm;
        variation.pixel_support_tube.dx = Number(pst, "dx_mm", "pixel_support_tube", source, false) * mm;
        variation.pixel_support_tube.dy = Number(pst, "dy_mm", "pixel_support_tube", source, false) * mm;
        variation.pixel_support_tube.dz = Number(pst, "dz_mm", "pixel_support_tube", source, false) * mm;
    }

    if (root.isMember("barrel_service_dr_mm")) {
        const Json::Value &shifts = root["barrel_service_dr_mm"];
        if (!shifts.isObject())
            Fail(source, "'barrel_service_dr_mm' must be an object of layer index: shift");
        // The shift moves the carbon support and the cooling pipes of a layer
        // (issue #220). 'components' was read above.
        const bool carbon = variation.ComponentEnabled("barrel_carbon_supports");
        const bool pipes = variation.ComponentEnabled("cooling_pipes");
        for (const auto &key : shifts.getMemberNames()) {
            // Only the literal keys "0" to "8": aliases such as "01", "+1" or " 1"
            // would name a layer twice, and the later value would silently
            // replace the earlier one (issue #167).
            if (key.size() != 1 || key[0] < '0' || key[0] > '8')
                Fail(source, "barrel_service_dr_mm: layer '" + key + "' must be one of the keys "
                             "\"0\" to \"8\" (0-4 pixel, 5-8 strip barrel layers)");
            const int layer = key[0] - '0';
            const double shift = Number(shifts, key, "barrel_service_dr_mm", source, true);
            // With both components switched off a shift would move nothing
            // and still be recorded as a variation (issue #220).
            if (shift != 0. && !carbon && !pipes)
                Fail(source, "barrel_service_dr_mm: shift of layer '" + key + "' moves nothing: "
                             "'barrel_carbon_supports' and 'cooling_pipes' are switched off");
            // The carbon support starts 0.2 mm behind the layer backing and
            // the cooling pipes 1.5 mm behind it; a larger inward shift would
            // push them into the backing (issues #41, #220).
            if (carbon && shift < -0.2)
                Fail(source, "barrel_service_dr_mm: shift of layer '" + key + "' must be >= -0.2 mm "
                             "(the carbon support starts 0.2 mm behind the layer backing)");
            if (shift < -1.5)
                Fail(source, "barrel_service_dr_mm: shift of layer '" + key + "' must be >= -1.5 mm "
                             "(the cooling pipes start 1.5 mm behind the layer backing)");
            variation.barrel_service_dr[layer] = shift * mm;
        }
    }

    std::set<std::string> names;
    auto uniqueName = [&](const std::string &name, const std::string &where) {
        if (name.empty())
            Fail(source, where + ": 'name' must not be empty");
        if (!names.insert(name).second)
            Fail(source, "duplicate volume name '" + name + "'");
    };

    if (root.isMember("extra_volumes")) {
        const Json::Value &volumes = root["extra_volumes"];
        if (!volumes.isArray())
            Fail(source, "'extra_volumes' must be a list");
        for (Json::ArrayIndex i = 0; i < volumes.size(); ++i) {
            const Json::Value &v = volumes[i];
            const std::string where = "extra_volumes[" + std::to_string(i) + "]";
            CheckKeys(v, {"name", "material", "density_scale", "r_min_mm", "r_max_mm", "z_min_mm",
                          "z_max_mm", "phi_min_deg", "phi_max_deg", "comment"}, where, source);
            TubeSegmentSpec spec;
            spec.name = Text(v, "name", where, source, true);
            uniqueName(spec.name, where);
            spec.material = Text(v, "material", where, source, true);
            spec.density_scale = Number(v, "density_scale", where, source, false, 1.0);
            if (!(spec.density_scale > 0.))
                Fail(source, where + ": density_scale must be positive");
            spec.r_min = Number(v, "r_min_mm", where, source, true) * mm;
            spec.r_max = Number(v, "r_max_mm", where, source, true) * mm;
            spec.z_min = Number(v, "z_min_mm", where, source, true) * mm;
            spec.z_max = Number(v, "z_max_mm", where, source, true) * mm;
            spec.phi_min = Number(v, "phi_min_deg", where, source, false, 0.) * deg;
            spec.phi_max = Number(v, "phi_max_deg", where, source, false, 360.) * deg;
            if (spec.r_min < 0.)
                Fail(source, where + ": r_min_mm must not be negative");
            CheckRange(spec.r_min, spec.r_max, "r", where, source);
            CheckRange(spec.z_min, spec.z_max, "z", where, source);
            CheckRange(spec.phi_min, spec.phi_max, "phi", where, source);
            if (spec.phi_max - spec.phi_min > twopi + 1e-12)
                Fail(source, where + ": the phi range must not exceed 360 deg");
            variation.extra_volumes.push_back(spec);
        }
    }

    if (root.isMember("modulated_shells")) {
        const Json::Value &shells = root["modulated_shells"];
        if (!shells.isArray())
            Fail(source, "'modulated_shells' must be a list");
        for (Json::ArrayIndex i = 0; i < shells.size(); ++i) {
            const Json::Value &s = shells[i];
            const std::string where = "modulated_shells[" + std::to_string(i) + "]";
            CheckKeys(s, {"name", "material", "r_min_mm", "r_max_mm", "z_min_mm", "z_max_mm",
                          "n_phi", "n_z", "baseline", "density_step", "modes", "comment"},
                      where, source);
            ModulatedShellSpec spec;
            spec.name = Text(s, "name", where, source, true);
            uniqueName(spec.name, where);
            spec.material = Text(s, "material", where, source, true);
            spec.r_min = Number(s, "r_min_mm", where, source, true) * mm;
            spec.r_max = Number(s, "r_max_mm", where, source, true) * mm;
            spec.z_min = Number(s, "z_min_mm", where, source, true) * mm;
            spec.z_max = Number(s, "z_max_mm", where, source, true) * mm;
            spec.n_phi = Integer(s, "n_phi", where, source, 36);
            spec.n_z = Integer(s, "n_z", where, source, 20);
            spec.baseline = Number(s, "baseline", where, source, false, 1.0);
            spec.density_step = Number(s, "density_step", where, source, false, 0.05);
            if (spec.r_min < 0.)
                Fail(source, where + ": r_min_mm must not be negative");
            CheckRange(spec.r_min, spec.r_max, "r", where, source);
            CheckRange(spec.z_min, spec.z_max, "z", where, source);
            if (spec.n_phi < 1 || spec.n_phi > 720 || spec.n_z < 1 || spec.n_z > 1000)
                Fail(source, where + ": n_phi must be 1-720 and n_z 1-1000");
            if (!(spec.density_step > 0.))
                Fail(source, where + ": density_step must be positive");
            if (s.isMember("modes")) {
                const Json::Value &modes = s["modes"];
                if (!modes.isArray())
                    Fail(source, where + ": 'modes' must be a list");
                for (Json::ArrayIndex j = 0; j < modes.size(); ++j) {
                    const Json::Value &m = modes[j];
                    const std::string mwhere = where + ".modes[" + std::to_string(j) + "]";
                    CheckKeys(m, {"amplitude", "m_phi", "phi0_deg", "z0_mm", "sigma_z_mm"},
                              mwhere, source);
                    ModulationMode mode;
                    mode.amplitude = Number(m, "amplitude", mwhere, source, true);
                    mode.m_phi = Integer(m, "m_phi", mwhere, source, 0);
                    mode.phi0 = Number(m, "phi0_deg", mwhere, source, false) * deg;
                    mode.z0 = Number(m, "z0_mm", mwhere, source, false) * mm;
                    mode.sigma_z = Number(m, "sigma_z_mm", mwhere, source, false) * mm;
                    if (mode.m_phi < 0)
                        Fail(source, mwhere + ": m_phi must not be negative");
                    spec.modes.push_back(mode);
                }
            }
            variation.modulated_shells.push_back(spec);
        }
    }

    return variation;
}

bool TrackerGeometryVariation::ComponentEnabled(const std::string &component) const
{
    const auto it = components.find(component);
    return it == components.end() || it->second;
}

double TrackerGeometryVariation::DensityScale(const std::string &component) const
{
    auto it = density_scale.find(component);
    if (it != density_scale.end())
        return it->second;
    it = density_scale.find("all");
    return it != density_scale.end() ? it->second : 1.0;
}

bool TrackerGeometryVariation::NeedsDetailedTracker() const
{
    if (!components.empty() || !pixel_support_tube.IsNominal() || !barrel_service_dr.empty())
        return true;
    for (const auto &entry : density_scale)
        if (IsDetailedComponent(entry.first))
            return true;
    for (const auto &entry : material_override)
        if (IsDetailedComponent(entry.first))
            return true;
    return false;
}

bool TrackerGeometryVariation::IsNominal() const
{
    for (const auto &entry : components)
        if (!entry.second)
            return false;
    for (const auto &entry : density_scale)
        if (entry.second != 1.0)
            return false;
    for (const auto &entry : barrel_service_dr)
        if (entry.second != 0.)
            return false;
    return material_override.empty() && pixel_support_tube.IsNominal() &&
           extra_volumes.empty() && modulated_shells.empty();
}

std::string TrackerGeometryVariation::Summary() const
{
    std::ostringstream out;
    out << "Tracker geometry variation '" << name << "'";
    if (!source.empty())
        out << " from " << source;
    out << (IsNominal() ? " (nominal geometry)" : "") << "\n";
    if (!description.empty())
        out << "  " << description << "\n";
    for (const auto &entry : components)
        if (!entry.second)
            out << "  removed component: " << entry.first << "\n";
    for (const auto &entry : density_scale)
        if (entry.second != 1.0)
            out << "  density x" << entry.second << ": " << entry.first << "\n";
    for (const auto &entry : material_override)
        out << "  material of " << entry.first << " -> " << entry.second << "\n";
    if (!pixel_support_tube.IsNominal())
        out << "  pixel support tube: dr=" << pixel_support_tube.dr / mm << " mm, offset=("
            << pixel_support_tube.dx / mm << ", " << pixel_support_tube.dy / mm << ", "
            << pixel_support_tube.dz / mm << ") mm\n";
    for (const auto &entry : barrel_service_dr)
        out << "  barrel layer " << entry.first << " services: dr=" << entry.second / mm << " mm\n";
    for (const auto &v : extra_volumes)
        out << "  extra volume " << v.name << ": " << v.material << " x" << v.density_scale
            << ", r " << v.r_min / mm << "-" << v.r_max / mm << " mm, z " << v.z_min / mm << "-"
            << v.z_max / mm << " mm, phi " << v.phi_min / deg << "-" << v.phi_max / deg << " deg\n";
    for (const auto &s : modulated_shells)
        out << "  modulated shell " << s.name << ": " << s.material << ", r " << s.r_min / mm << "-"
            << s.r_max / mm << " mm, z " << s.z_min / mm << "-" << s.z_max / mm << " mm, "
            << s.n_phi << "x" << s.n_z << " tiles, " << s.modes.size() << " mode(s)\n";
    return out.str();
}

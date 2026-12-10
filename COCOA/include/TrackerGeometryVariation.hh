#ifndef __TRACKERGEOMETRYVARIATION_H__
#define __TRACKERGEOMETRYVARIATION_H__

// Controlled deviations of the inner-tracker material from the nominal
// geometry ("hidden truth" benchmark geometries).
//
// A variation is read from a JSON file (or an inline JSON object in the main
// configuration) and applied by InnerConstruction. Lengths are given in mm
// and angles in degrees in the JSON; this class stores them in Geant4 units.
// The format is documented in config/geometry_variations/README.md.
//
// Unknown keys and unknown component names are rejected, so that a typo can
// never silently produce the nominal geometry.

#include <map>
#include <string>
#include <vector>

namespace Json { class Value; }

struct TubeSegmentSpec
{
    std::string name;
    std::string material;   // NIST material name, e.g. "G4_Al"
    double density_scale = 1.0;
    double r_min = 0., r_max = 0.;
    double z_min = 0., z_max = 0.;
    double phi_min = 0., phi_max = 0.;   // phi_max > phi_min, span <= 2 pi
};

// One term of the density modulation of a modulated shell:
//   amplitude * cos(m_phi * (phi - phi0)) * exp(-(z - z0)^2 / (2 sigma_z^2))
// sigma_z <= 0 means no z dependence.
struct ModulationMode
{
    double amplitude = 0.;
    int m_phi = 0;
    double phi0 = 0.;
    double z0 = 0.;
    double sigma_z = 0.;
};

// A cylindrical shell split into n_phi x n_z tiles. Each tile gets the base
// material with its density multiplied by
//   f(phi, z) = baseline + sum_modes(...)
// evaluated at the tile centre and rounded to multiples of density_step.
// Tiles with f <= 0 are left empty.
struct ModulatedShellSpec
{
    std::string name;
    std::string material;
    double r_min = 0., r_max = 0.;
    double z_min = 0., z_max = 0.;
    int n_phi = 1;
    int n_z = 1;
    double baseline = 1.0;
    double density_step = 0.05;
    std::vector<ModulationMode> modes;

    double Factor(double phi, double z) const;
};

struct PixelSupportTubeVariation
{
    double dr = 0.;              // added to both semi-axes of the elliptical tube
    double dx = 0., dy = 0., dz = 0.;   // offset of the tube and its rails
    bool IsNominal() const { return dr == 0. && dx == 0. && dy == 0. && dz == 0.; }
};

class TrackerGeometryVariation
{
public:
    std::string name = "nominal";
    std::string description;
    std::string source;   // where the variation was read from ("" = nominal default)
    std::string json;     // the variation as read, compact JSON ("" = nominal default)

    std::map<std::string, bool> components;              // detailed components switched on/off
    std::map<std::string, double> density_scale;         // per component, or "all"
    std::map<std::string, std::string> material_override;
    PixelSupportTubeVariation pixel_support_tube;
    std::map<int, double> barrel_service_dr;             // barrel layer index (0-8) -> radial shift
    std::vector<TubeSegmentSpec> extra_volumes;
    std::vector<ModulatedShellSpec> modulated_shells;

    static TrackerGeometryVariation FromJson(const Json::Value &value, const std::string &source);
    static TrackerGeometryVariation FromFile(const std::string &path);

    // Component names accepted in "components", "density_scale" and
    // "material_override".
    static const std::vector<std::string> &ComponentNames();
    // Components that belong to the detailed tracker material and can be
    // switched off.
    static const std::vector<std::string> &DetailedComponentNames();
    static bool IsDetailedComponent(const std::string &component);

    bool ComponentEnabled(const std::string &component) const;
    double DensityScale(const std::string &component) const;
    // True if the variation changes anything that only exists with
    // Use_detailed_tracker_material.
    bool NeedsDetailedTracker() const;
    bool IsNominal() const;
    std::string Summary() const;
};

#endif // __TRACKERGEOMETRYVARIATION_H__

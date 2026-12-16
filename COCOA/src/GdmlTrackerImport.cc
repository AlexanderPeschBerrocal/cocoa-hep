#include "GdmlTrackerImport.hh"

#include "G4Element.hh"
#include "G4GDMLParser.hh"
#include "G4Isotope.hh"
#include "G4LogicalVolume.hh"
#include "G4LogicalVolumeStore.hh"
#include "G4Material.hh"
#include "G4PVPlacement.hh"
#include "G4PhysicalVolumeStore.hh"
#include "G4SolidStore.hh"
#include "G4Transform3D.hh"
#include "G4VSolid.hh"
#include "G4ios.hh"

#include <cstddef>
#include <map>
#include <regex>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
// The 0x... pointer suffix that Geant4's GDML writer appends to every name.
std::string StripPointer(const std::string &name)
{
    static const std::regex suffix("0x[0-9a-fA-F]+$");
    return std::regex_replace(name, suffix, "");
}

struct Occurrence
{
    G4LogicalVolume *volume;
    G4Transform3D to_world;
};

class Collector
{
public:
    explicit Collector(const std::set<G4LogicalVolume *> &targets) : m_targets(targets) {}

    // Placements of the target volumes below `volume`, which sits at
    // `to_world` in the world; nothing is collected inside a target.
    void Collect(G4LogicalVolume *volume, const G4Transform3D &to_world)
    {
        for (std::size_t i = 0; i < volume->GetNoDaughters(); ++i)
        {
            G4VPhysicalVolume *daughter = volume->GetDaughter(i);
            G4LogicalVolume *logical = daughter->GetLogicalVolume();
            const bool is_target = m_targets.count(logical) > 0;
            if (!is_target && !ContainsTarget(logical))
                continue;
            if (daughter->IsReplicated() || daughter->IsParameterised())
                throw std::runtime_error("Tracker_gdml: '" + StripPointer(logical->GetName()) +
                                         "' is placed as a replica or parameterised volume; only plain "
                                         "placements can be followed to the imported volumes");
            const G4Transform3D local(daughter->GetObjectRotationValue(), daughter->GetObjectTranslation());
            if (is_target)
                occurrences.push_back({logical, to_world * local});
            else
                Collect(logical, to_world * local);
        }
    }

    std::vector<Occurrence> occurrences;

private:
    bool ContainsTarget(G4LogicalVolume *volume)
    {
        const auto cached = m_contains.find(volume);
        if (cached != m_contains.end())
            return cached->second;
        bool found = false;
        for (std::size_t i = 0; i < volume->GetNoDaughters() && !found; ++i)
        {
            G4LogicalVolume *logical = volume->GetDaughter(i)->GetLogicalVolume();
            found = m_targets.count(logical) > 0 || ContainsTarget(logical);
        }
        return m_contains[volume] = found;
    }

    const std::set<G4LogicalVolume *> &m_targets;
    std::map<G4LogicalVolume *, bool> m_contains;
};

// Checks every placement inside `volume` once per distinct mother volume.
int CheckInternalOverlaps(G4LogicalVolume *volume, std::set<G4LogicalVolume *> &checked, long &n_checked)
{
    if (!checked.insert(volume).second)
        return 0;
    int overlapping = 0;
    for (std::size_t i = 0; i < volume->GetNoDaughters(); ++i)
    {
        G4VPhysicalVolume *daughter = volume->GetDaughter(i);
        ++n_checked;
        if (daughter->CheckOverlaps(1000, 0., false, 1))
            ++overlapping;
        overlapping += CheckInternalOverlaps(daughter->GetLogicalVolume(), checked, n_checked);
    }
    return overlapping;
}
} // namespace

std::vector<G4VPhysicalVolume *> GdmlTrackerImport::Place(const Tracker_gdml_var &spec, G4LogicalVolume *mother,
                                                          bool check_internal_overlaps)
{
    G4LogicalVolumeStore *volumes = G4LogicalVolumeStore::GetInstance();
    G4PhysicalVolumeStore *placements = G4PhysicalVolumeStore::GetInstance();
    G4SolidStore *solids = G4SolidStore::GetInstance();
    const std::size_t n_volumes = volumes->size();
    const std::size_t n_placements = placements->size();
    const std::size_t n_solids = solids->size();
    const std::size_t n_materials = G4Material::GetNumberOfMaterials();
    const std::size_t n_elements = G4Element::GetNumberOfElements();
    const std::size_t n_isotopes = G4Isotope::GetNumberOfIsotopes();

    G4cout << "Tracker_gdml: reading " << spec.file << " (md5 " << spec.md5 << ")" << G4endl;
    G4GDMLParser parser;
    // Geant4 would strip everything after "0x" in every name of every store,
    // COCOA's included; only the imported names are changed, below.
    parser.SetStripFlag(false);
    parser.SetOverlapCheck(false);
    parser.Read(spec.file, false);
    G4VPhysicalVolume *world_placement = parser.GetWorldVolume();
    if (!world_placement)
        throw std::runtime_error("Tracker_gdml: " + spec.file + " has no world volume");
    G4LogicalVolume *world = world_placement->GetLogicalVolume();
    // The parser's placement of its world is not part of COCOA's geometry.
    delete world_placement;

    // Rename everything the file defined. NIST materials (G4_*) keep their
    // names, so that COCOA and the file share them.
    const std::string &prefix = spec.name_prefix;
    std::map<std::string, std::set<G4LogicalVolume *>> by_name;
    for (std::size_t i = n_volumes; i < volumes->size(); ++i)
    {
        G4LogicalVolume *volume = (*volumes)[i];
        const std::string name = StripPointer(volume->GetName());
        by_name[name].insert(volume);
        volume->SetName(prefix + name);
    }
    for (std::size_t i = n_placements; i < placements->size(); ++i)
        (*placements)[i]->SetName(prefix + StripPointer((*placements)[i]->GetName()));
    for (std::size_t i = n_solids; i < solids->size(); ++i)
        (*solids)[i]->SetName(prefix + StripPointer((*solids)[i]->GetName()));
    const G4MaterialTable &materials = *G4Material::GetMaterialTable();
    for (std::size_t i = n_materials; i < materials.size(); ++i)
        if (materials[i]->GetName().rfind("G4_", 0) != 0)
            materials[i]->SetName(prefix + StripPointer(materials[i]->GetName()));
    // Element and isotope names (e.g. "Si") are not prefixed: they are not
    // looked up by name and read like the NIST ones.
    const G4ElementTable &elements = *G4Element::GetElementTable();
    for (std::size_t i = n_elements; i < elements.size(); ++i)
        elements[i]->SetName(StripPointer(elements[i]->GetName()));
    const G4IsotopeTable &isotopes = *G4Isotope::GetIsotopeTable();
    for (std::size_t i = n_isotopes; i < isotopes.size(); ++i)
        isotopes[i]->SetName(StripPointer(isotopes[i]->GetName()));

    std::set<G4LogicalVolume *> targets;
    for (const std::string &name : spec.volumes)
    {
        const auto found = by_name.find(name);
        if (found == by_name.end())
            throw std::runtime_error("Tracker_gdml: " + spec.file + " defines no logical volume '" + name + "'");
        if (found->second.size() > 1)
            throw std::runtime_error("Tracker_gdml: " + spec.file + " defines " + std::to_string(found->second.size()) +
                                     " logical volumes named '" + name + "'; list a unique one");
        targets.insert(*found->second.begin());
    }

    Collector collector(targets);
    if (targets.count(world))
        throw std::runtime_error("Tracker_gdml: the world volume of " + spec.file + " cannot be imported; list its daughters");
    collector.Collect(world, G4Transform3D());
    for (const std::string &name : spec.volumes)
    {
        G4LogicalVolume *target = *by_name[name].begin();
        bool placed = false;
        for (const Occurrence &occurrence : collector.occurrences)
            placed = placed || occurrence.volume == target;
        if (!placed)
            throw std::runtime_error("Tracker_gdml: logical volume '" + name + "' is not placed in the world of " +
                                     spec.file + " (or only inside another listed volume)");
    }

    std::vector<G4VPhysicalVolume *> placed;
    std::map<G4LogicalVolume *, int> copies;
    for (const Occurrence &occurrence : collector.occurrences)
    {
        const G4Transform3D &t = occurrence.to_world;
        const double determinant = t.xx() * (t.yy() * t.zz() - t.yz() * t.zy()) -
                                   t.xy() * (t.yx() * t.zz() - t.yz() * t.zx()) +
                                   t.xz() * (t.yx() * t.zy() - t.yy() * t.zx());
        if (determinant < 0)
            throw std::runtime_error("Tracker_gdml: '" + occurrence.volume->GetName() +
                                     "' is placed with a reflection, which is not supported");
        const int copy = copies[occurrence.volume]++;
        placed.push_back(new G4PVPlacement(t, occurrence.volume, occurrence.volume->GetName(), mother, false, copy,
                                           false));
        const G4ThreeVector position = t.getTranslation();
        G4cout << "Tracker_gdml: placed " << occurrence.volume->GetName() << " #" << copy << " at (" << position.x()
               << ", " << position.y() << ", " << position.z() << ") mm" << G4endl;
    }
    G4cout << "Tracker_gdml: imported " << volumes->size() - n_volumes << " logical volumes, "
           << materials.size() - n_materials << " materials; " << placed.size() << " placement(s) of "
           << spec.volumes.size() << " volume(s) in " << mother->GetName() << G4endl;

    if (check_internal_overlaps)
    {
        std::set<G4LogicalVolume *> checked;
        long n_checked = 0;
        int overlapping = 0;
        for (G4LogicalVolume *target : targets)
            overlapping += CheckInternalOverlaps(target, checked, n_checked);
        G4cout << "Tracker_gdml: overlap check inside the imported volumes: " << overlapping << " of " << n_checked
               << " placements overlap (each checked once per distinct mother volume)" << G4endl;
    }
    return placed;
}

#include "VolumeRoles.hh"

#include <unordered_map>
#include <unordered_set>

namespace
{
// Filled while the geometry is built (before any event), read afterwards.
std::unordered_map<const G4LogicalVolume *, VolumeRoles::Calorimeter> &CalorimeterVolumes()
{
    static std::unordered_map<const G4LogicalVolume *, VolumeRoles::Calorimeter> volumes;
    return volumes;
}

std::unordered_set<const G4VPhysicalVolume *> &OutermostTrackerPlacements()
{
    static std::unordered_set<const G4VPhysicalVolume *> placements;
    return placements;
}
} // namespace

void VolumeRoles::RegisterCalorimeter(const G4LogicalVolume *volume, Calorimeter role)
{
    if (volume && role != Calorimeter::None)
        CalorimeterVolumes()[volume] = role;
}

VolumeRoles::Calorimeter VolumeRoles::CalorimeterOf(const G4LogicalVolume *volume)
{
    const auto &volumes = CalorimeterVolumes();
    const auto found = volumes.find(volume);
    return found == volumes.end() ? Calorimeter::None : found->second;
}

bool VolumeRoles::IsCalorimeterCell(const G4LogicalVolume *volume)
{
    const Calorimeter role = CalorimeterOf(volume);
    return role == Calorimeter::ECAL || role == Calorimeter::HCAL;
}

void VolumeRoles::RegisterOutermostTrackerLayer(const G4VPhysicalVolume *placement)
{
    if (placement)
        OutermostTrackerPlacements().insert(placement);
}

bool VolumeRoles::IsOutermostTrackerLayer(const G4VPhysicalVolume *placement)
{
    return OutermostTrackerPlacements().count(placement) > 0;
}

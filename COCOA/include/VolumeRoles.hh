#ifndef __VOLUMEROLES_H__
#define __VOLUMEROLES_H__

class G4LogicalVolume;
class G4VPhysicalVolume;

// Roles of COCOA's own volumes, registered by pointer when COCOA builds them
// (issue #161). Transport, truth record and the geantino scan look volumes up
// here instead of interpreting names, so that a volume imported with
// Tracker_gdml is never taken for a calorimeter cell, the iron gap or the
// outermost tracker layer, whatever its name.
namespace VolumeRoles
{
enum class Calorimeter
{
    None,
    ECAL,
    HCAL,
    IronGap
};

// Calorimeter cell (or ring) and iron-gap volumes (CalorimeterConstruction).
void RegisterCalorimeter(const G4LogicalVolume *volume, Calorimeter role);
Calorimeter CalorimeterOf(const G4LogicalVolume *volume);
// An ECAL or HCAL cell (not the iron gap).
bool IsCalorimeterCell(const G4LogicalVolume *volume);

// Placements of the outermost layer of COCOA's own tracker (InnerConstruction).
void RegisterOutermostTrackerLayer(const G4VPhysicalVolume *placement);
bool IsOutermostTrackerLayer(const G4VPhysicalVolume *placement);
} // namespace VolumeRoles

#endif // __VOLUMEROLES_H__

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

// Backing behind each silicon layer and disk of COCOA's own tracker
// (InnerConstruction). RunInfo reports the backing from these volumes, so an
// imported GDML volume of the same name is never taken for it (issue #202).
void RegisterLayerBacking(const G4LogicalVolume *volume);
// The first registered backing volume, or nullptr if COCOA built none.
const G4LogicalVolume *LayerBacking();

// The tracker-region envelope (Inner_LV) whose size RunInfo reports.
void RegisterTrackerRegion(const G4LogicalVolume *volume);
const G4LogicalVolume *TrackerRegion();

// Placements of the outermost layer of COCOA's own tracker (InnerConstruction).
void RegisterOutermostTrackerLayer(const G4VPhysicalVolume *placement);
bool IsOutermostTrackerLayer(const G4VPhysicalVolume *placement);
} // namespace VolumeRoles

#endif // __VOLUMEROLES_H__

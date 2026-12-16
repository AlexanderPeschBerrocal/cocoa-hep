#ifndef __GDMLTRACKERIMPORT_H__
#define __GDMLTRACKERIMPORT_H__

#include "Config_reader_var.hh"

#include <vector>

class G4LogicalVolume;
class G4VPhysicalVolume;

// Places logical volumes read from a GDML file inside COCOA's tracker volume,
// in place of COCOA's own tracker (Geometry_definition.Tracker_gdml,
// docs/gdml_tracker.md).
//
// Every occurrence of a listed volume in the file's world is placed at its
// position in that world, so that a sub-detector keeps its place relative to
// the interaction point. Everything the file defines (volumes, solids,
// materials) is renamed to name_prefix + its name without memory addresses
// (the 0x... suffix of Geant4's GDML writer, and addresses inside names as in
// DD4hep-based dumps), so that the geometry fingerprint does not depend on
// them. Regions and production cuts in the file are not imported: the volumes
// belong to COCOA's TrackerRegion.
namespace GdmlTrackerImport
{
// Returns the placements made in `mother`. Fatal configuration problems
// (unknown or ambiguous volume, reflected placement) throw std::runtime_error.
// With check_internal_overlaps, every placement inside the imported volumes
// is checked once per distinct mother volume (warnings only).
std::vector<G4VPhysicalVolume *> Place(const Tracker_gdml_var &spec, G4LogicalVolume *mother,
                                       bool check_internal_overlaps);
} // namespace GdmlTrackerImport

#endif // __GDMLTRACKERIMPORT_H__

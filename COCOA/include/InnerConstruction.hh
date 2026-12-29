#ifndef __INNERCONSTRUCTION_H__
#define __INNERCONSTRUCTION_H__

#include "G4VUserDetectorConstruction.hh"
#include "globals.hh"
#include "G4Types.hh"
#include "G4Material.hh"
#include "G4VisAttributes.hh"
#include "Config_reader_var.hh"

#include <string>
#include <vector>

class G4VPhysicalVolume;


class InnerConstruction {

	public:
        InnerConstruction(G4LogicalVolume* expHallLV, G4Material* default_Material, G4Material* Iron, G4Material* ElSi, bool fCheck_Overlaps);
        ~InnerConstruction();
        void Barrel_Inner ();
        void EndCap_Inner();
        void PixelTrk_Barrel(long double r_inn_trkPix, long double r_out_trkPix, long double length_var, G4VisAttributes* VisAtt, bool isOutermostLayer = false);
        void PixelTrk_Barrel(long double r_inn_trkPix, long double r_out_trkPix, G4VisAttributes* VisAtt);
    void PixelTrk_EndCap( long double r_inn_trkPix, long double r_out_trkPix, long double width, long double Abs_Position, G4VisAttributes* VisAtt, int direction, bool isOutermostLayer = false);
        void PixelTrk_EndCap( long double r_inn_trkPix, long double r_out_trkPix, G4VisAttributes* VisAtt, int direction);

    private:
        // COCOA's own tracker: layers, backing, ID support, detailed material
        // and variation volumes, with the field volume MagField_LV.
        void BuildCocoaTracker();
        // Tracker read from a GDML file instead (Geometry_definition.Tracker_gdml).
        void ImportGdmlTracker();
        void BuildDetailedTrackerMaterial();
        void BuildPixelSupportTube();
        // Tracker_layout "lhc_like" (docs/tracker_layouts.md)
        struct EndcapDisk { long double r_inn, r_out, z, thickness; bool strip; };
        std::vector<EndcapDisk> LhcLikeEndcapDisks() const;
        void BuildLhcLikeServices();
        G4Material* TrackerModuleMixture();
        G4Material* TrackerServiceMixture();
        void CheckLayoutComponents() const;
        // Volumes added by the tracker geometry variation (extra volumes and
        // modulated shells), see TrackerGeometryVariation.hh.
        void BuildVariationVolumes();
        void CheckVariationOverlaps();
        // Material of a tracker component after the variation's material
        // override and density scale.
        G4Material* ComponentMaterial(const std::string& component, G4Material* nominal);
        // base with its density times scale; one material per (base, scale).
        // user names the requester in error messages.
        G4Material* ScaledMaterial(G4Material* base, double scale, const std::string& user);
        G4Material* NistMaterial(const std::string& name);
        // Nominal coolant of the detailed tracker's cooling pipes.
        G4Material* LiquidCO2();
        // Placements that the variation added or moved; always checked for
        // overlaps, independent of Check_Geometry_overlap.
        std::vector<G4VPhysicalVolume*> variationPlacements;
        G4Material* idSupportMaterial;
        Config_reader_var config_obj = Config_reader_var::GetInstance();
        G4LogicalVolume* GlobalLV;
        G4LogicalVolume* MagFieldLV;
        long double theta_min;
        long double r_inn;
        long double magFieldHalfLength;
        bool fCheckOverlaps;
        G4Material* defaultMaterial;
        G4Material* iron;
        long double backingThickness; // layer backing thickness (nominal widthiron_add)
        long double backingExtra;     // backingThickness - widthiron_add
        G4Material* elSi;
        //*Preporation for visualization
        G4VisAttributes* Pix_VisAtt=
        new G4VisAttributes(true, G4Colour(0, 0, 255));
        G4VisAttributes* Str_VisAtt=
        new G4VisAttributes(true, G4Colour(255, 0, 0));
        G4VisAttributes* Iron_Support_VisAtt=
        new G4VisAttributes(true, G4Colour(0, 255, 0));

        //*Preporation for visualization end
};



#endif // __INNERCONSTRUCTION_H__

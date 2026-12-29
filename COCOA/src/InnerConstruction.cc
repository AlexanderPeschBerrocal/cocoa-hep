#include "InnerConstruction.hh"
#include "VolumeRoles.hh"

#include "G4Box.hh"
#include "G4ChordFinder.hh"
#include "G4Element.hh"
#include "G4NistManager.hh"
#include "G4FieldManager.hh"
#include "G4LogicalVolume.hh"

#include "G4PVPlacement.hh"
#include "G4SDManager.hh"
#include "G4SystemOfUnits.hh"
#include "G4TransportationManager.hh"
#include "G4Tubs.hh"
#include "G4CutTubs.hh"
#include "G4Cons.hh"
#include "G4EllipticalTube.hh"

#include "G4SystemOfUnits.hh"
#include "G4IntersectionSolid.hh"
#include "G4PVPlacement.hh"
#include "G4SubtractionSolid.hh"
#include "G4PVParameterised.hh"
#include "DetectorGeometryDefinitions.hh"
#include "GdmlTrackerImport.hh"
#include "G4ReflectionFactory.hh"
#include "G4UniformMagField.hh"
#include "G4FieldManager.hh"

#include "G4RunManager.hh"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <map>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>

#include "G4Exception.hh"
#include "G4PhysicalConstants.hh"

#include "G4Region.hh"
#include <stdexcept>

InnerConstruction::InnerConstruction(G4LogicalVolume* expHallLV, G4Material* default_Material, G4Material* Iron, G4Material* ElSi, bool fCheck_Overlaps) 
{

    //
    // All inner detector logical volume names start with "Inner".
    // This property will be used elsewhere.
    //

    theta_min = 2*atan(exp(-1*config_obj.max_eta_barrel));
    fCheckOverlaps = fCheck_Overlaps;
    Iron_Support_VisAtt->SetForceSolid(true);
    defaultMaterial = default_Material;
    r_inn = config_obj.r_inn_calo;
    // Silicon sensors, their iron backing and the iron ID support can be
    // scaled in density or replaced by the tracker geometry variation.
    // Backing behind every silicon layer and disk: nominal 350 um of iron, or
    // the material and thickness of Layer_backing_material /
    // Layer_backing_thickness_mm (issue #82). Volumes placed behind the
    // backing move by backingExtra; the field volume and the ID support keep
    // their nominal positions.
    // Tracker_layout "lhc_like": the backing is the tracker-module mixture.
    iron = ComponentMaterial("layer_backing", config_obj.LhcLikeTracker() ? TrackerModuleMixture()
                                              : config_obj.layer_backing_material.empty()
                                                  ? Iron : NistMaterial(config_obj.layer_backing_material));
    backingThickness = config_obj.layer_backing_thickness > 0
                           ? static_cast<long double>(config_obj.layer_backing_thickness) : widthiron_add;
    backingExtra = backingThickness - widthiron_add;
    elSi = ComponentMaterial("silicon_layers", ElSi);
    idSupportMaterial = ComponentMaterial("id_support", Iron);



    //* Inner created to have magnetic field only in the inner part of detector
	G4Tubs *Inner= new G4Tubs("Inner_det", 0, r_inn, r_inn/tan(theta_min), 0, config_obj.max_phi);
	GlobalLV = new G4LogicalVolume(Inner, defaultMaterial, "Inner_LV");
	VolumeRoles::RegisterTrackerRegion(GlobalLV);
	new G4PVPlacement(
					0,                // no rotation
					G4ThreeVector(0., 0., 0. ),
					GlobalLV,          // its logical volume
					"Inner_PL",          // its name
					expHallLV,                // its mother  volume
					false,            // no boolean operation
					0  ,              // copy number
					fCheckOverlaps
	);

	if ( config_obj.tracker_gdml.Enabled() ) {
	    ImportGdmlTracker();
	} else {
	    BuildCocoaTracker();
	}
	
	auto* trackerRegion = new G4Region("TrackerRegion");
	GlobalLV->SetRegion(trackerRegion);
	trackerRegion->AddRootLogicalVolume(GlobalLV);

	if (config_obj.fieldValue!=0)
	{
		G4UniformMagField* magField = new G4UniformMagField(G4ThreeVector(0.,0.,config_obj.fieldValue));
		G4FieldManager* fieldMgr= new G4FieldManager(magField);
		MagFieldLV->SetFieldManager(fieldMgr,true);
		fieldMgr->SetDetectorField(magField);
		fieldMgr->CreateChordFinder(magField);
		fieldMgr->GetChordFinder()->SetDeltaChord(0.01);
	}

}
InnerConstruction::~InnerConstruction()
{;}

void InnerConstruction::BuildCocoaTracker()
{
	// Field volume and ID support use the nominal 350 um backing, so that they
	// stay in place when Layer_backing_thickness_mm changes (issue #82).
	float       SpaceForLayers        = r_inn - ( r_out_trkStr3 + widthiron_add );
	float       GapBetweenIronLayers  = SpaceForLayers/(NumberOfIronLayers+1);
	long double r_magField            = (r_out_trkStr3 + widthiron_add) + GapBetweenIronLayers;
	long double iron_r_inn_ec         = ( r_out_trkStr3 + widthiron_add ) + NumberOfIronLayers * GapBetweenIronLayers;
	long double iron_width_ec         = 4.4 * cm;
	long double l_magField            = ( ( iron_r_inn_ec +0.5 * iron_width_ec ) / tan( theta_min ) ); // gap offset
	l_magField                       -= 0.5 * fabs( iron_width_ec / ( tan( theta_min ) ) );            // gap half-width
	magFieldHalfLength                = l_magField;

	G4Tubs *magFieldTub = new G4Tubs( "Magnetic Field Tube",
					  0.0,
					  r_magField,
					  l_magField,
					  0.0,
					  config_obj.max_phi );
	MagFieldLV = new G4LogicalVolume( magFieldTub,
					  defaultMaterial,
					  "MagField_LV" );
	new G4PVPlacement( 0,
			   G4ThreeVector(0., 0., 0. ),
			   MagFieldLV,
			   "Inner_MagField_PL",
			   GlobalLV,
			   false,
			   0,
			   fCheckOverlaps );
	
	  if ( config_obj.tracker_variation.NeedsDetailedTracker() &&
	       !( config_obj.use_inner_detector && config_obj.use_detailed_tracker_material ) ) {
	      G4Exception("InnerConstruction::InnerConstruction", "COCOA_GEOMETRY_VARIATION",
	                  FatalException,
	                  ("Tracker geometry variation '" + config_obj.tracker_variation.name +
	                   "' changes detailed tracker components, but Use_inner_detector and "
	                   "Use_detailed_tracker_material are not both enabled.").c_str());
	  }

	  CheckLayoutComponents();
	  Barrel_Inner();
	  EndCap_Inner();
	  if ( config_obj.use_inner_detector && config_obj.use_detailed_tracker_material ) {
	      BuildDetailedTrackerMaterial();
	      if ( config_obj.LhcLikeTracker() )
	          BuildLhcLikeServices();
	  }
	  BuildVariationVolumes();
	  CheckVariationOverlaps();
}

void InnerConstruction::ImportGdmlTracker()
{
    // Tracker read from a GDML file (Geometry_definition.Tracker_gdml,
    // docs/gdml_tracker.md): none of COCOA's tracker components is built,
    // and the imported volumes are placed directly in Inner_LV, which also
    // carries the magnetic field (up to r_inn_calo, the radius up to which
    // COCOA's track emulation assumes the field).
    const auto& variation = config_obj.tracker_variation;
    if ( !variation.source.empty() )
        throw std::runtime_error( "Tracker geometry variation '" + variation.name + "' (" + variation.source +
                                  ") cannot be combined with Tracker_gdml: variations modify COCOA's tracker." );

    const std::vector<G4VPhysicalVolume*> placements =
        GdmlTrackerImport::Place( config_obj.tracker_gdml, GlobalLV, fCheckOverlaps );
    MagFieldLV = GlobalLV;
    magFieldHalfLength = static_cast<const G4Tubs*>( GlobalLV->GetSolid() )->GetZHalfLength();

    // The imported volumes must fit into Inner_LV and must not overlap each
    // other (e.g. a beam pipe and the tracker); always checked.
    G4int overlapping = 0;
    for ( auto* placement : placements )
        if ( placement->CheckOverlaps( 2000, 0., false, 1 ) )
            ++overlapping;
    if ( overlapping > 0 )
        throw std::runtime_error( std::to_string( overlapping ) + " volume(s) imported from " + config_obj.tracker_gdml.file +
                                  " overlap each other or stick out of the tracker volume Inner_LV (r < " +
                                  std::to_string( static_cast<double>( r_inn / mm ) ) + " mm, |z| < " +
                                  std::to_string( static_cast<double>( magFieldHalfLength / mm ) ) +
                                  " mm); see the warnings above." );
    G4cout << "Tracker_gdml: " << placements.size() << " imported placement(s) checked, no overlaps." << G4endl;
}


void InnerConstruction::BuildDetailedTrackerMaterial()
{
    // This is a deliberately simplified passive-material model.  The dimensions
    // leave clearance around the idealised silicon and iron tracker layers.
    // Every component can be switched off, scaled in density or given another
    // material through the tracker geometry variation.
    const auto& variation = config_obj.tracker_variation;
    auto* carbon = ComponentMaterial("barrel_carbon_supports", NistMaterial("G4_C"));
    auto* aluminium = ComponentMaterial("cooling_pipes", NistMaterial("G4_Al"));
    auto* coolant = ComponentMaterial("coolant", LiquidCO2());
    auto* circuitBoard = ComponentMaterial("electronics_boards", NistMaterial("G4_POLYETHYLENE"));
    auto* copper = ComponentMaterial("electronics_copper", NistMaterial("G4_Cu"));
    auto* endcapCarbon = ComponentMaterial("endcap_backing", NistMaterial("G4_C"));
    auto* cableMaterial = ComponentMaterial("cable_bundle", NistMaterial("G4_KAPTON"));
    auto* endplateMaterial = ComponentMaterial("service_endplates", NistMaterial("G4_POLYETHYLENE"));
    auto* endplateCopper = ComponentMaterial("service_endplates_copper", NistMaterial("G4_Cu"));
    auto* beryllium = ComponentMaterial("beam_pipe", NistMaterial("G4_Be"));

    auto* carbonVis = new G4VisAttributes(true, G4Colour(0.25, 0.25, 0.25));
    auto* pipeVis = new G4VisAttributes(true, G4Colour(0.65, 0.65, 0.65));
    auto* coolantVis = new G4VisAttributes(true, G4Colour(0.1, 0.7, 1.0));
    auto* electronicsVis = new G4VisAttributes(true, G4Colour(0.1, 0.55, 0.1));
    auto* copperVis = new G4VisAttributes(true, G4Colour(0.8, 0.4, 0.1));
    auto* cableVis = new G4VisAttributes(true, G4Colour(0.8, 0.65, 0.1));
    auto* beamPipeVis = new G4VisAttributes(true, G4Colour(0.55, 0.55, 0.6));
    carbonVis->SetForceSolid(true);
    pipeVis->SetForceSolid(true);
    coolantVis->SetForceSolid(true);
    electronicsVis->SetForceSolid(true);
    copperVis->SetForceSolid(true);
    cableVis->SetForceSolid(true);
    beamPipeVis->SetForceSolid(true);

    // Thin beryllium beam pipe around the interaction point, running the full
    // length of the tracker volume inside the solenoid bore.
    if (variation.ComponentEnabled("beam_pipe")) {
        auto* beamPipeSolid = new G4Tubs(
            "Inner_Detailed_BeamPipe_Solid",
            r_inn_beamPipe, r_out_beamPipe, magFieldHalfLength,
            0., config_obj.max_phi);
        auto* beamPipeLV = new G4LogicalVolume(
            beamPipeSolid, beryllium, "Inner_Detailed_BeamPipe_LV");
        new G4PVPlacement(
            nullptr, G4ThreeVector(), beamPipeLV, "Inner_Detailed_BeamPipe_PL",
            MagFieldLV, false, 0, fCheckOverlaps);
        beamPipeLV->SetVisAttributes(beamPipeVis);
    }

    if (variation.ComponentEnabled("pixel_support_tube") ||
        variation.ComponentEnabled("pixel_support_tube_rails")) {
        BuildPixelSupportTube();
    }

    struct BarrelLayer {
        G4double outerRadius;
        G4double halfLength;
    };
    const std::array<BarrelLayer, 9> barrelLayers = {{
        {r_out_trkPix0, 280 * mm}, {r_out_trkPix1, 280 * mm},
        {r_out_trkPix2, 280 * mm}, {r_out_trkPix3, 280 * mm},
        {r_out_trkPix4, 280 * mm}, {r_out_trkStr0, 1150 * mm},
        {r_out_trkStr1, 1150 * mm}, {r_out_trkStr2, 1150 * mm},
        {r_out_trkStr3, 1150 * mm}
    }};

    constexpr G4int pipesPerLayer = 8;
    const G4double carbonThickness = 0.5 * mm;
    const G4double pipeOuterRadius = 1.5 * mm;
    const G4double pipeInnerRadius = 1.1 * mm;
    const bool withCarbon = variation.ComponentEnabled("barrel_carbon_supports");
    const bool withPipes = variation.ComponentEnabled("cooling_pipes");
    const bool withCoolant = variation.ComponentEnabled("coolant");
    const bool withBoards = variation.ComponentEnabled("electronics_boards");
    const bool withBoardCopper = variation.ComponentEnabled("electronics_copper");

    for (std::size_t layerIndex = 0; layerIndex < barrelLayers.size(); ++layerIndex) {
        const auto& layer = barrelLayers[layerIndex];
        const std::string suffix = std::to_string(layerIndex);
        // Radial shift of this layer's carbon support and cooling pipes
        // (barrel_service_dr_mm); the front-end boards stay in place (#41).
        const auto shift = variation.barrel_service_dr.find(static_cast<int>(layerIndex));
        const G4double dr = shift == variation.barrel_service_dr.end() ? 0. : shift->second;
        const bool shifted = dr != 0.;
        const G4double carbonInnerRadius = layer.outerRadius + widthiron_add + 0.2 * mm + dr + backingExtra;
        const G4double serviceRadius = layer.outerRadius + widthiron_add + 3.0 * mm + dr + backingExtra;

        if (withCarbon) {
            auto* supportSolid = new G4Tubs(
                "Inner_Detailed_Carbon_Solid_" + suffix,
                carbonInnerRadius,
                carbonInnerRadius + carbonThickness,
                layer.halfLength,
                0.,
                config_obj.max_phi);
            auto* supportLV = new G4LogicalVolume(
                supportSolid, carbon, "Inner_Detailed_Carbon_LV_" + suffix);
            auto* supportPV = new G4PVPlacement(
                nullptr, G4ThreeVector(), supportLV,
                "Inner_Detailed_Carbon_PL_" + suffix,
                MagFieldLV, false, static_cast<G4int>(layerIndex), fCheckOverlaps);
            supportLV->SetVisAttributes(carbonVis);
            if (shifted || backingExtra != 0) variationPlacements.push_back(supportPV);
        }

        if (withPipes) {
            auto* pipeSolid = new G4Tubs(
                "Inner_Detailed_CoolingPipe_Solid_" + suffix,
                0., pipeOuterRadius, layer.halfLength, 0., config_obj.max_phi);
            auto* pipeLV = new G4LogicalVolume(
                pipeSolid, aluminium, "Inner_Detailed_CoolingPipe_LV_" + suffix);
            // The bore is a daughter in both configurations, so the aluminium
            // wall and the 0.1 mm end caps stay the same. Without coolant it
            // holds the surrounding medium; leaving it out would fill the
            // whole pipe with aluminium (issue #166).
            const std::string coreName = withCoolant ? "Coolant" : "CoolingPipeBore";
            auto* coreSolid = new G4Tubs(
                "Inner_Detailed_" + coreName + "_Solid_" + suffix,
                0., pipeInnerRadius, layer.halfLength - 0.1 * mm,
                0., config_obj.max_phi);
            auto* coreLV = new G4LogicalVolume(
                coreSolid, withCoolant ? coolant : MagFieldLV->GetMaterial(),
                "Inner_Detailed_" + coreName + "_LV_" + suffix);
            new G4PVPlacement(
                nullptr, G4ThreeVector(), coreLV,
                "Inner_Detailed_" + coreName + "_PL_" + suffix,
                pipeLV, false, 0, fCheckOverlaps);
            if (withCoolant)
                coreLV->SetVisAttributes(coolantVis);
            else
                coreLV->SetVisAttributes(G4VisAttributes::GetInvisible());
            pipeLV->SetVisAttributes(pipeVis);

            for (G4int pipeIndex = 0; pipeIndex < pipesPerLayer; ++pipeIndex) {
                const G4double phi = config_obj.max_phi * pipeIndex / pipesPerLayer;
                auto* pipePV = new G4PVPlacement(
                    nullptr,
                    G4ThreeVector(serviceRadius * std::cos(phi),
                                  serviceRadius * std::sin(phi), 0.),
                    pipeLV,
                    "Inner_Detailed_CoolingPipe_PL_" + suffix + "_" + std::to_string(pipeIndex),
                    MagFieldLV, false, pipeIndex, fCheckOverlaps);
                if (shifted || backingExtra != 0) variationPlacements.push_back(pipePV);
            }
        }

        // Polymer-substrate and copper annuli model front-end boards at both barrel ends.
        // The front-end boards span from the layer to the services at their
        // nominal radius (behind the layer backing). They do not follow a
        // barrel_service_dr displacement, which moves only the carbon support
        // and the cooling pipes (issue #41).
        const G4double boardInnerRadius = layer.outerRadius - 1.0 * mm;
        const G4double boardOuterRadius = layer.outerRadius + widthiron_add + 3.0 * mm + backingExtra + 2.0 * mm;
        G4LogicalVolume* boardLV = nullptr;
        G4LogicalVolume* copperLV = nullptr;
        if (withBoards) {
            auto* boardSolid = new G4Tubs(
                "Inner_Detailed_ElectronicsBoard_Solid_" + suffix,
                boardInnerRadius, boardOuterRadius, 1.0 * mm, 0., config_obj.max_phi);
            boardLV = new G4LogicalVolume(
                boardSolid, circuitBoard, "Inner_Detailed_ElectronicsBoard_LV_" + suffix);
            boardLV->SetVisAttributes(electronicsVis);
        }
        if (withBoardCopper) {
            auto* copperSolid = new G4Tubs(
                "Inner_Detailed_ElectronicsCopper_Solid_" + suffix,
                boardInnerRadius, boardOuterRadius, 0.1 * mm, 0., config_obj.max_phi);
            copperLV = new G4LogicalVolume(
                copperSolid, copper, "Inner_Detailed_ElectronicsCopper_LV_" + suffix);
            copperLV->SetVisAttributes(copperVis);
        }

        for (G4int direction : {-1, 1}) {
            if (boardLV) {
                auto* boardPV = new G4PVPlacement(
                    nullptr, G4ThreeVector(0., 0., direction * (layer.halfLength + 3.0 * mm)),
                    boardLV,
                    "Inner_Detailed_ElectronicsBoard_PL_" + suffix + "_" + std::to_string(direction),
                    MagFieldLV, false, direction, fCheckOverlaps);
                if (shifted || backingExtra != 0) variationPlacements.push_back(boardPV);
            }
            if (copperLV) {
                auto* copperPV = new G4PVPlacement(
                    nullptr, G4ThreeVector(0., 0., direction * (layer.halfLength + 4.2 * mm)),
                    copperLV,
                    "Inner_Detailed_ElectronicsCopper_PL_" + suffix + "_" + std::to_string(direction),
                    MagFieldLV, false, direction, fCheckOverlaps);
                if (shifted || backingExtra != 0) variationPlacements.push_back(copperPV);
            }
        }
    }

    // Carbon-fibre backing disks follow each silicon endcap disk.
    struct EndcapLayer {
        G4double innerRadius;
        G4double outerRadius;
        G4double position;
    };
    const std::array<EndcapLayer, 15> endcapLayers = {{
        {r_inn_trkPix0, r_out_trkPix4, pos_EndCap_trkPix0},
        {r_inn_trkPix0, r_out_trkPix4, pos_EndCap_trkPix1},
        {r_inn_trkPix0, r_out_trkPix4, pos_EndCap_trkPix2},
        {r_inn_trkPix0, r_out_trkPix4, pos_EndCap_trkPix3},
        {r_inn_trkPix0, r_out_trkPix4, pos_EndCap_trkPix4},
        {r_inn_trkPix0, r_out_trkPix4, pos_EndCap_trkPix5},
        {r_inn_trkPix0, r_out_trkPix4, pos_EndCap_trkPix6},
        {r_inn_trkPix2, r_out_trkPix4, pos_EndCap_trkPix7},
        {r_inn_trkPix2, r_out_trkPix4, pos_EndCap_trkPix8},
        {r_inn_trkPix2, r_out_trkPix4, pos_EndCap_trkPix9},
        {r_inn_trkStr0, r_out_trkStr3, pos_EndCap_trkStr0},
        {r_inn_trkStr0, r_out_trkStr3, pos_EndCap_trkStr1},
        {r_inn_trkStr0, r_out_trkStr3, pos_EndCap_trkStr2},
        {r_inn_trkStr0, r_out_trkStr3, pos_EndCap_trkStr3},
        {r_inn_trkStr0, r_out_trkStr3, pos_EndCap_trkStr4}
    }};

    std::vector<EndcapLayer> backingDisks(endcapLayers.begin(), endcapLayers.end());
    if (config_obj.LhcLikeTracker()) {
        backingDisks.clear();
        for (const auto& disk : LhcLikeEndcapDisks())
            backingDisks.push_back({static_cast<G4double>(disk.r_inn), static_cast<G4double>(disk.r_out),
                                    static_cast<G4double>(disk.z)});
    }
    if (variation.ComponentEnabled("endcap_backing")) {
        for (std::size_t layerIndex = 0; layerIndex < backingDisks.size(); ++layerIndex) {
            const auto& layer = backingDisks[layerIndex];
            const std::string suffix = std::to_string(layerIndex);
            auto* backingSolid = new G4Tubs(
                "Inner_Detailed_EndcapBacking_Solid_" + suffix,
                layer.innerRadius, layer.outerRadius, 0.25 * mm, 0., config_obj.max_phi);
            auto* backingLV = new G4LogicalVolume(
                backingSolid, endcapCarbon, "Inner_Detailed_EndcapBacking_LV_" + suffix);
            backingLV->SetVisAttributes(carbonVis);
            for (G4int direction : {-1, 1}) {
                auto* backingPV = new G4PVPlacement(
                    nullptr,
                    G4ThreeVector(0., 0., direction * (layer.position + widthiron_add + 0.8 * mm + backingExtra)),
                    backingLV,
                    "Inner_Detailed_EndcapBacking_PL_" + suffix + "_" + std::to_string(direction),
                    MagFieldLV, false, direction, fCheckOverlaps);
                if (backingExtra != 0) variationPlacements.push_back(backingPV);
            }
        }
    }

    // A thin service/cable cylinder joins the strip barrel to two endplates.
    if (variation.ComponentEnabled("cable_bundle")) {
        auto* cableSolid = new G4Tubs(
            "Inner_Detailed_CableBundle_Solid", 1010 * mm, 1012 * mm,
            1250 * mm, 0., config_obj.max_phi);
        auto* cableLV = new G4LogicalVolume(
            cableSolid, cableMaterial, "Inner_Detailed_CableBundle_LV");
        new G4PVPlacement(
            nullptr, G4ThreeVector(), cableLV, "Inner_Detailed_CableBundle_PL",
            MagFieldLV, false, 0, fCheckOverlaps);
        cableLV->SetVisAttributes(cableVis);
    }

    G4LogicalVolume* endplateLV = nullptr;
    G4LogicalVolume* endplateCopperLV = nullptr;
    if (variation.ComponentEnabled("service_endplates")) {
        auto* endplateSolid = new G4Tubs(
            "Inner_Detailed_ServiceEndplate_Solid", 30 * mm, 1050 * mm,
            2.0 * mm, 0., config_obj.max_phi);
        endplateLV = new G4LogicalVolume(
            endplateSolid, endplateMaterial, "Inner_Detailed_ServiceEndplate_LV");
        endplateLV->SetVisAttributes(electronicsVis);
    }
    if (variation.ComponentEnabled("service_endplates_copper")) {
        auto* endplateCopperSolid = new G4Tubs(
            "Inner_Detailed_ServiceEndplateCopper_Solid", 30 * mm, 1050 * mm,
            0.1 * mm, 0., config_obj.max_phi);
        endplateCopperLV = new G4LogicalVolume(
            endplateCopperSolid, endplateCopper, "Inner_Detailed_ServiceEndplateCopper_LV");
        endplateCopperLV->SetVisAttributes(copperVis);
    }
    for (G4int direction : {-1, 1}) {
        if (endplateLV)
            new G4PVPlacement(
                nullptr, G4ThreeVector(0., 0., direction * 2700 * mm),
                endplateLV,
                "Inner_Detailed_ServiceEndplate_PL_" + std::to_string(direction),
                MagFieldLV, false, direction, fCheckOverlaps);
        if (endplateCopperLV)
            new G4PVPlacement(
                nullptr, G4ThreeVector(0., 0., direction * 2702.25 * mm),
                endplateCopperLV,
                "Inner_Detailed_ServiceEndplateCopper_PL_" + std::to_string(direction),
                MagFieldLV, false, direction, fCheckOverlaps);
    }
}

void InnerConstruction::BuildPixelSupportTube()
{
    // Carbon-fibre support cylinder between the pixel and strip barrels,
    // modelled after CMS's Pixel Support Tube: it also acts as the rail
    // structure the retractable pixel detector slides on.  The as-built
    // tube is not a perfect circle -- it sagged slightly during
    // installation -- so its cross-section is approximated here as an
    // ellipse (flatter vertically) rather than a circle. Dimensions are
    // illustrative, scaled to sit in the gap between this model's pixel and
    // strip barrels rather than reproducing the real CMS tube.
    //
    // The variation can enlarge both semi-axes by dr (a radially displaced
    // support) and offset the tube together with its rails.
    const auto& variation = config_obj.tracker_variation;
    const auto& pst = variation.pixel_support_tube;
    const bool moved = !pst.IsNominal();
    const G4ThreeVector offset(pst.dx, pst.dy, pst.dz);

    auto* carbon = ComponentMaterial("pixel_support_tube", NistMaterial("G4_C"));
    auto* railMaterial = ComponentMaterial("pixel_support_tube_rails", NistMaterial("G4_C"));

    auto* tubeVis = new G4VisAttributes(true, G4Colour(0.3, 0.3, 0.35));
    tubeVis->SetForceSolid(true);
    auto* railVis = new G4VisAttributes(true, G4Colour(0.9, 0.9, 0.2));
    railVis->SetForceSolid(true);

    const G4double pstHalfLength = 1150 * mm;
    const G4double pstOuterSemiAxisX = 332 * mm + pst.dr;
    const G4double pstOuterSemiAxisY = 326 * mm + pst.dr;
    const G4double pstWallThickness = 2 * mm;
    const G4double pstInnerSemiAxisX = pstOuterSemiAxisX - pstWallThickness;
    const G4double pstInnerSemiAxisY = pstOuterSemiAxisY - pstWallThickness;

    if (variation.ComponentEnabled("pixel_support_tube")) {
        auto* outerShellSolid = new G4EllipticalTube(
            "Inner_Detailed_PixelSupportTube_Outer_Solid",
            pstOuterSemiAxisX, pstOuterSemiAxisY, pstHalfLength);
        auto* innerShellSolid = new G4EllipticalTube(
            "Inner_Detailed_PixelSupportTube_Inner_Solid",
            pstInnerSemiAxisX, pstInnerSemiAxisY, pstHalfLength + 1.0 * mm);
        auto* pstShellSolid = new G4SubtractionSolid(
            "Inner_Detailed_PixelSupportTube_Solid", outerShellSolid, innerShellSolid);
        auto* pstShellLV = new G4LogicalVolume(
            pstShellSolid, carbon, "Inner_Detailed_PixelSupportTube_LV");
        auto* pstPV = new G4PVPlacement(
            nullptr, offset, pstShellLV, "Inner_Detailed_PixelSupportTube_PL",
            MagFieldLV, false, 0, fCheckOverlaps);
        pstShellLV->SetVisAttributes(tubeVis);
        if (moved) variationPlacements.push_back(pstPV);
    }

    if (!variation.ComponentEnabled("pixel_support_tube_rails"))
        return;

    // Support structure of the guide rails the retractable pixel detector
    // slides on: one flat horizontal plate each at the top and the bottom of
    // the tube (phi = 90 and 270 degrees). Width, thickness and the carbon
    // follow the CMS simulation, where the plates sit at y = +-192 mm in a tube
    // of 217 mm radius; CMS measured them there with nuclear interactions
    // (arXiv:1807.03289). The distance to the wall is chosen for this model's
    // larger tube: the plates clear the services of the last pixel layer
    // (r < 285.2 mm for the thickest layer backing) also when the tube sags.
    const G4double railPlateWidth = 193 * mm;
    const G4double railPlateThickness = 3.5 * mm;
    const G4double railDistanceToWall = 29 * mm;   // plate centre to the wall at x = 0
    auto* railSolid = new G4Box(
        "Inner_Detailed_PixelSupportTubeRail_Solid",
        0.5 * railPlateWidth, 0.5 * railPlateThickness, pstHalfLength);
    auto* railLV = new G4LogicalVolume(
        railSolid, railMaterial, "Inner_Detailed_PixelSupportTubeRail_LV");
    railLV->SetVisAttributes(railVis);

    const G4double railCentreY = pstInnerSemiAxisY - railDistanceToWall;
    for (G4int side : {-1, 1}) {
        auto* railPV = new G4PVPlacement(
            nullptr, G4ThreeVector(0., side * railCentreY, 0.) + offset, railLV,
            "Inner_Detailed_PixelSupportTubeRail_PL_" + std::to_string(side),
            MagFieldLV, false, side, fCheckOverlaps);
        if (moved) variationPlacements.push_back(railPV);
    }
}

G4Material* InnerConstruction::NistMaterial(const std::string& name)
{
    auto* material = G4NistManager::Instance()->FindOrBuildMaterial(name);
    if (!material) {
        G4Exception("InnerConstruction::NistMaterial", "COCOA_GEOMETRY_VARIATION",
                    FatalException, ("Unknown NIST material '" + name + "'").c_str());
    }
    return material;
}

G4Material* InnerConstruction::LiquidCO2()
{
    // Coolant of two-phase CO2 systems such as the CMS Phase-1 pixel detector:
    // saturated liquid at -20 degrees C. Used for all barrel layers as a
    // simplification: the CMS strip tracker uses C6F14. The NIST material
    // G4_CARBON_DIOXIDE is the gas; only its composition is used.
    const G4String name = "CO2_liquid";
    if (auto* existing = G4Material::GetMaterial(name, false))
        return existing;
    return new G4Material(name, 1.032 * g / cm3, NistMaterial("G4_CARBON_DIOXIDE"),
                          kStateLiquid, 253.15 * kelvin, 19.7 * bar);
}

G4Material* InnerConstruction::ScaledMaterial(G4Material* base, double scale,
                                              const std::string& user)
{
    if (scale == 1.0)
        return base;
    // One material per base material and exact scale factor (issue #261).
    // The cache is keyed by that pair, not by name or density: a density
    // tolerance let scales within 1e-9 of each other share whichever material
    // was built first, so the result depended on the construction order.
    // Materials are global in Geant4, so the cache is too.
    static std::map<std::pair<const G4Material*, double>, G4Material*> cache;
    const auto key = std::make_pair(static_cast<const G4Material*>(base), scale);
    if (const auto it = cache.find(key); it != cache.end())
        return it->second;

    // Geant4 raises a density below universe_mean_density to that minimum
    // with only a warning, which would give a material other than the one
    // requested (issue #261).
    const double density = base->GetDensity() * scale;
    if (density < universe_mean_density) {
        std::ostringstream message;
        message.precision(12);
        message << user << ": " << base->GetName() << " scaled by " << scale << " gives "
                << density / (g / cm3) << " g/cm3, below the minimum density Geant4 supports ("
                << universe_mean_density / (g / cm3) << " g/cm3)";
        G4Exception("InnerConstruction::ScaledMaterial", "COCOA_GEOMETRY_VARIATION",
                    FatalException, message.str().c_str());
    }

    // Named e.g. G4_C_x1p1000 for G4_C at 110 %. Four decimals keep names
    // short and stable (they enter the geometry fingerprint and the Materials
    // tree). If another material has that name already, the next candidate is
    // tried: full precision (1.10001 and 1.10002 round alike), then numbered
    // suffixes, because the full-precision name can repeat the rounded one
    // (1.0625 after 1.06251, issue #174).
    auto make_name = [&](const char* format) {
        char factor[32];
        std::snprintf(factor, sizeof(factor), format, scale);
        std::string tag(factor);
        std::replace(tag.begin(), tag.end(), '.', 'p');
        return base->GetName() + "_x" + tag;
    };
    const std::string precise = make_name("%.17g");
    std::vector<std::string> candidates{make_name("%.4f")};
    if (precise != candidates.front())
        candidates.push_back(precise);
    std::string name;
    for (std::size_t i = 0;; ++i) {
        name = i < candidates.size()
            ? candidates[i] : precise + "_" + std::to_string(i - candidates.size() + 2);
        if (!G4Material::GetMaterial(name, false))
            break;
    }
    auto* material = new G4Material(name, density, base, base->GetState(),
                                    base->GetTemperature(), base->GetPressure());
    if (material->GetDensity() != density) {
        std::ostringstream message;
        message.precision(12);
        message << user << ": material " << name << " was built with "
                << material->GetDensity() / (g / cm3) << " g/cm3 instead of the requested "
                << density / (g / cm3) << " g/cm3";
        G4Exception("InnerConstruction::ScaledMaterial", "COCOA_GEOMETRY_VARIATION",
                    FatalException, message.str().c_str());
    }
    cache.emplace(key, material);
    return material;
}

G4Material* InnerConstruction::ComponentMaterial(const std::string& component, G4Material* nominal)
{
    const auto& variation = config_obj.tracker_variation;
    G4Material* base = nominal;
    const auto override_it = variation.material_override.find(component);
    if (override_it != variation.material_override.end())
        base = NistMaterial(override_it->second);
    return ScaledMaterial(base, variation.DensityScale(component), "component '" + component + "'");
}

void InnerConstruction::BuildVariationVolumes()
{
    const auto& variation = config_obj.tracker_variation;
    auto* extraVis = new G4VisAttributes(true, G4Colour(1.0, 0.0, 1.0));
    extraVis->SetForceSolid(true);

    // Extra material as tube segments, e.g. a localised excess (B1).
    for (const auto& spec : variation.extra_volumes) {
        auto* material = ScaledMaterial(NistMaterial(spec.material), spec.density_scale,
                                        "extra volume '" + spec.name + "'");
        auto* solid = new G4Tubs(
            "Inner_Variation_" + spec.name + "_Solid",
            spec.r_min, spec.r_max, 0.5 * (spec.z_max - spec.z_min),
            spec.phi_min, spec.phi_max - spec.phi_min);
        auto* logical = new G4LogicalVolume(
            solid, material, "Inner_Variation_" + spec.name + "_LV");
        logical->SetVisAttributes(extraVis);
        variationPlacements.push_back(new G4PVPlacement(
            nullptr, G4ThreeVector(0., 0., 0.5 * (spec.z_min + spec.z_max)), logical,
            "Inner_Variation_" + spec.name + "_PL", MagFieldLV, false, 0, false));
    }

    // Smoothly modulated material (B3): a shell of n_phi x n_z tiles inside
    // an envelope of the mother's material. Only the envelope is checked
    // against its neighbours; the tiles cannot overlap by construction.
    for (const auto& spec : variation.modulated_shells) {
        auto* base = NistMaterial(spec.material);
        const G4double halfLength = 0.5 * (spec.z_max - spec.z_min);
        auto* envelopeSolid = new G4Tubs(
            "Inner_Variation_" + spec.name + "_Envelope_Solid",
            spec.r_min, spec.r_max, halfLength, 0., twopi);
        auto* envelopeLV = new G4LogicalVolume(
            envelopeSolid, MagFieldLV->GetMaterial(), "Inner_Variation_" + spec.name + "_Envelope_LV");
        envelopeLV->SetVisAttributes(G4VisAttributes::GetInvisible());
        variationPlacements.push_back(new G4PVPlacement(
            nullptr, G4ThreeVector(0., 0., 0.5 * (spec.z_min + spec.z_max)), envelopeLV,
            "Inner_Variation_" + spec.name + "_Envelope_PL", MagFieldLV, false, 0, false));

        const G4double dphi = twopi / spec.n_phi;
        const G4double dz = (spec.z_max - spec.z_min) / spec.n_z;
        // One solid per phi column (all z rows have the same height) and one
        // logical volume per (column, density level).
        std::map<std::pair<int, long>, G4LogicalVolume*> tileLVs;
        G4int placed = 0;
        double minFactor = 1e300, maxFactor = -1e300;
        for (int iphi = 0; iphi < spec.n_phi; ++iphi) {
            auto* tileSolid = new G4Tubs(
                "Inner_Variation_" + spec.name + "_Tile_Solid_" + std::to_string(iphi),
                spec.r_min, spec.r_max, 0.5 * dz, iphi * dphi, dphi);
            for (int iz = 0; iz < spec.n_z; ++iz) {
                const G4double phi = (iphi + 0.5) * dphi;
                const G4double z = spec.z_min + (iz + 0.5) * dz;
                const long level = std::lround(spec.Factor(phi, z) / spec.density_step);
                const double factor = level * spec.density_step;
                minFactor = std::min(minFactor, factor);
                maxFactor = std::max(maxFactor, factor);
                if (level <= 0)
                    continue;   // no material in this tile
                auto& tileLV = tileLVs[{iphi, level}];
                if (!tileLV) {
                    tileLV = new G4LogicalVolume(
                        tileSolid, ScaledMaterial(base, factor, "modulated shell '" + spec.name + "'"),
                        "Inner_Variation_" + spec.name + "_Tile_LV_" + std::to_string(iphi) +
                            "_" + std::to_string(level));
                    tileLV->SetVisAttributes(extraVis);
                }
                new G4PVPlacement(
                    nullptr,
                    G4ThreeVector(0., 0., z - 0.5 * (spec.z_min + spec.z_max)),
                    tileLV,
                    "Inner_Variation_" + spec.name + "_Tile_PL_" + std::to_string(iphi) + "_" +
                        std::to_string(iz),
                    envelopeLV, false, iphi * spec.n_z + iz, false);
                ++placed;
            }
        }
        G4cout << "Modulated shell " << spec.name << ": " << placed << " of "
               << spec.n_phi * spec.n_z << " tiles filled, density factor "
               << minFactor << " to " << maxFactor << " (step " << spec.density_step << ")"
               << G4endl;
    }
}

void InnerConstruction::CheckVariationOverlaps()
{
    // Volumes added or moved by the variation, or moved by a non-nominal
    // layer backing thickness (Layer_backing_thickness_mm, issue #82), must
    // never overlap their neighbours or stick out of the tracker volume:
    // Geant4 navigation would be undefined there and the benchmark truth wrong.
    G4int overlapping = 0;
    for (auto* placement : variationPlacements)
        if (placement->CheckOverlaps(2000, 0., false, 1))
            ++overlapping;
    if (overlapping > 0) {
        // Thrown (not G4Exception) so that COCOAMain reports it as a fatal
        // configuration error with exit status 1 instead of aborting.
        throw std::runtime_error(std::to_string(overlapping) + " volume(s) moved by tracker geometry variation '" +
                                 config_obj.tracker_variation.name + "' or by Layer_backing_thickness_mm (" +
                                 std::to_string(static_cast<double>(backingThickness / mm)) + " mm)" +
                                 (config_obj.LhcLikeTracker() ? ", or added by Tracker_layout \"lhc_like\"," : "") +
                                 " overlap other volumes; see the warnings above.");
    }
    if (!variationPlacements.empty())
        G4cout << "Tracker geometry variation '" << config_obj.tracker_variation.name
               << "' and layer backing: " << variationPlacements.size()
               << " added or moved placement(s) checked, no overlaps." << G4endl;
}

void InnerConstruction::Barrel_Inner()
{
	if ( config_obj.use_inner_detector ) {
	
	    PixelTrk_Barrel(r_inn_trkPix0,r_out_trkPix0,280*mm,Pix_VisAtt);
	    PixelTrk_Barrel(r_inn_trkPix1,r_out_trkPix1,280*mm,Pix_VisAtt);
	    PixelTrk_Barrel(r_inn_trkPix2,r_out_trkPix2,280*mm,Pix_VisAtt);
	    PixelTrk_Barrel(r_inn_trkPix3,r_out_trkPix3,280*mm,Pix_VisAtt);
	    PixelTrk_Barrel(r_inn_trkPix4,r_out_trkPix4,280*mm,Pix_VisAtt);
	    
	    
	    PixelTrk_Barrel(r_inn_trkStr0,r_out_trkStr0,1150*mm,Str_VisAtt);
	    PixelTrk_Barrel(r_inn_trkStr1,r_out_trkStr1,1150*mm,Str_VisAtt);
	    PixelTrk_Barrel(r_inn_trkStr2,r_out_trkStr2,1150*mm,Str_VisAtt);
	    PixelTrk_Barrel(r_inn_trkStr3,r_out_trkStr3,1150*mm,Str_VisAtt, true);

	}

	if ( !config_obj.use_ID_support )
	    return;
	    
    // *Barrel support material 
	float SpaceForLayers = r_inn-(r_out_trkStr3+widthiron_add);
	float GapBetweenIronLayers = SpaceForLayers/(NumberOfIronLayers+1);
	long double iron_width_barrel = 4.4*cm/NumberOfIronLayers;
	G4LogicalVolume *Iron_Layer_LV;
	G4Tubs *Iron_Layer;
	for (int NironLayer = 1; NironLayer < (NumberOfIronLayers+1); NironLayer++)
	{

		long double iron_r_inn = (r_out_trkStr3 + widthiron_add) + NironLayer*GapBetweenIronLayers;
		
		long double l_Iron_Layer =  (iron_r_inn)/tan(theta_min);

		if (NironLayer!=NumberOfIronLayers)
		{
			l_Iron_Layer =  (iron_r_inn+0.9*iron_width_barrel)/tan(theta_min);
			Iron_Layer = new G4Tubs("Inner_Iron_layer", iron_r_inn, iron_r_inn + iron_width_barrel, l_Iron_Layer, 0, config_obj.max_phi);
			Iron_Layer_LV = new G4LogicalVolume(Iron_Layer, idSupportMaterial, "Iron_gap_barrel_ID_LV");
			new G4PVPlacement(
							0,                // no rotation
							G4ThreeVector(0., 0., 0. ),
							Iron_Layer_LV,          // its logical volume
							( std::string( "Iron_gap_barrel_" ) + std::to_string( NironLayer ) ).c_str(),          // its name
							GlobalLV,                // its mother  volume
							false,            // no boolean operation
							0,               // copy number
							fCheckOverlaps
						);
		}
		else 
		{
			Iron_Layer = new G4Tubs("Inner_Iron_layer", iron_r_inn, iron_r_inn + iron_width_barrel, l_Iron_Layer, 0, config_obj.max_phi);
			Iron_Layer_LV = new G4LogicalVolume(Iron_Layer, idSupportMaterial, "Iron_gap_barrel_ID_LV");
			new G4PVPlacement(
								0,                // no rotation
								G4ThreeVector(0., 0., 0. ),
								Iron_Layer_LV,          // its logical volume
								( std::string( "Iron_gap_barrel_" ) + std::to_string( NironLayer ) ).c_str(),          // its name
								GlobalLV,                // its mother  volume
								false,            // no boolean operation
								0,               // copy number
								fCheckOverlaps
							);
		}
		
		Iron_Layer_LV->SetVisAttributes(Iron_Support_VisAtt);
		
	}
}

void InnerConstruction::EndCap_Inner()
{

    if ( config_obj.use_inner_detector && config_obj.LhcLikeTracker() ) {
	// CMS/ATLAS-like endcap: a few pixel disks close to the interaction
	// point, then strip disks out to the end of the tracker.
	const auto disks = LhcLikeEndcapDisks();
	for ( std::size_t i = 0; i < disks.size(); ++i ) {
	    const auto& disk = disks[i];
	    const bool outermost = i + 1 == disks.size();
	    for ( int direction : { 1, -1 } )
		PixelTrk_EndCap( disk.r_inn, disk.r_out, disk.thickness, disk.z,
		                 disk.strip ? Str_VisAtt : Pix_VisAtt, direction, outermost );
	}
    } else if ( config_obj.use_inner_detector ) {
	
	PixelTrk_EndCap(r_inn_trkPix0,r_out_trkPix4,thiknesPix,pos_EndCap_trkPix0,Pix_VisAtt, 1);
	PixelTrk_EndCap(r_inn_trkPix0,r_out_trkPix4,thiknesPix,pos_EndCap_trkPix0,Pix_VisAtt,-1);
	
	PixelTrk_EndCap(r_inn_trkPix0,r_out_trkPix4,thiknesPix,pos_EndCap_trkPix1,Pix_VisAtt, 1);
	PixelTrk_EndCap(r_inn_trkPix0,r_out_trkPix4,thiknesPix,pos_EndCap_trkPix1,Pix_VisAtt,-1);
	
	PixelTrk_EndCap(r_inn_trkPix0,r_out_trkPix4,thiknesPix,pos_EndCap_trkPix2,Pix_VisAtt, 1);
	PixelTrk_EndCap(r_inn_trkPix0,r_out_trkPix4,thiknesPix,pos_EndCap_trkPix2,Pix_VisAtt,-1);
	
	PixelTrk_EndCap(r_inn_trkPix0,r_out_trkPix4,thiknesPix,pos_EndCap_trkPix3,Pix_VisAtt, 1);
	PixelTrk_EndCap(r_inn_trkPix0,r_out_trkPix4,thiknesPix,pos_EndCap_trkPix3,Pix_VisAtt,-1);
	
	PixelTrk_EndCap(r_inn_trkPix0,r_out_trkPix4,thiknesPix,pos_EndCap_trkPix4,Pix_VisAtt, 1);
	PixelTrk_EndCap(r_inn_trkPix0,r_out_trkPix4,thiknesPix,pos_EndCap_trkPix4,Pix_VisAtt,-1);
	
	PixelTrk_EndCap(r_inn_trkPix0,r_out_trkPix4,thiknesPix,pos_EndCap_trkPix5,Pix_VisAtt, 1);
	PixelTrk_EndCap(r_inn_trkPix0,r_out_trkPix4,thiknesPix,pos_EndCap_trkPix5,Pix_VisAtt,-1);
	
	PixelTrk_EndCap(r_inn_trkPix0,r_out_trkPix4,thiknesPix,pos_EndCap_trkPix6,Pix_VisAtt, 1);
	PixelTrk_EndCap(r_inn_trkPix0,r_out_trkPix4,thiknesPix,pos_EndCap_trkPix6,Pix_VisAtt,-1);

	PixelTrk_EndCap(r_inn_trkPix2,r_out_trkPix4,thiknesPix,pos_EndCap_trkPix7,Pix_VisAtt, 1);
	PixelTrk_EndCap(r_inn_trkPix2,r_out_trkPix4,thiknesPix,pos_EndCap_trkPix7,Pix_VisAtt,-1);
	
	PixelTrk_EndCap(r_inn_trkPix2,r_out_trkPix4,thiknesPix,pos_EndCap_trkPix8,Pix_VisAtt, 1);
	PixelTrk_EndCap(r_inn_trkPix2,r_out_trkPix4,thiknesPix,pos_EndCap_trkPix8,Pix_VisAtt,-1);

	PixelTrk_EndCap(r_inn_trkPix2,r_out_trkPix4,thiknesPix,pos_EndCap_trkPix9,Pix_VisAtt, 1);
	PixelTrk_EndCap(r_inn_trkPix2,r_out_trkPix4,thiknesPix,pos_EndCap_trkPix9,Pix_VisAtt,-1);
	
	
	PixelTrk_EndCap(r_inn_trkStr0,r_out_trkStr3,thiknesStr,pos_EndCap_trkStr0,Str_VisAtt, 1);
	PixelTrk_EndCap(r_inn_trkStr0,r_out_trkStr3,thiknesStr,pos_EndCap_trkStr0,Str_VisAtt,-1);
	
	PixelTrk_EndCap(r_inn_trkStr0,r_out_trkStr3,thiknesStr,pos_EndCap_trkStr1,Str_VisAtt, 1);
	PixelTrk_EndCap(r_inn_trkStr0,r_out_trkStr3,thiknesStr,pos_EndCap_trkStr1,Str_VisAtt,-1);
	
	PixelTrk_EndCap(r_inn_trkStr0,r_out_trkStr3,thiknesStr,pos_EndCap_trkStr2,Str_VisAtt, 1);
	PixelTrk_EndCap(r_inn_trkStr0,r_out_trkStr3,thiknesStr,pos_EndCap_trkStr2,Str_VisAtt,-1);

	PixelTrk_EndCap(r_inn_trkStr0,r_out_trkStr3,thiknesStr,pos_EndCap_trkStr3,Str_VisAtt, 1);
	PixelTrk_EndCap(r_inn_trkStr0,r_out_trkStr3,thiknesStr,pos_EndCap_trkStr3,Str_VisAtt,-1);

	PixelTrk_EndCap(r_inn_trkStr0,r_out_trkStr3,thiknesStr,pos_EndCap_trkStr4,Str_VisAtt, 1, true);
	PixelTrk_EndCap(r_inn_trkStr0,r_out_trkStr3,thiknesStr,pos_EndCap_trkStr4,Str_VisAtt,-1, true);

    }
    
	if ( !config_obj.use_ID_support ) return;

    
	//* End-Cap support material 
	float SpaceForLayers = r_inn-(r_out_trkStr3+widthiron_add);
	float GapBetweenIronLayers = SpaceForLayers/(NumberOfIronLayers+1);
	long double iron_r_inn = (r_out_trkStr3 + widthiron_add) + NumberOfIronLayers*GapBetweenIronLayers;
	long double iron_width_endcap = 4.4*cm;
	long double iron_width_barrel = 4.4*cm/NumberOfIronLayers;

	for (int direction = 1; direction > -2; direction=direction-2)
	{
		long double length_cone_min = iron_r_inn/tan(theta_min);
		long double length_cone_max = length_cone_min+iron_width_endcap/tan(theta_min);
		long double d_theta_next = 2*atan(exp(-1*(config_obj.max_eta_endcap)));
		if (direction==-1)
		{
			long double buf = length_cone_min;
			length_cone_min = length_cone_max;
			length_cone_max = buf;
		}

		G4Cons *Cone_Trk = new G4Cons("Cone_Gap", (length_cone_max)*tan(d_theta_next), (iron_r_inn + iron_width_barrel) , (length_cone_min)*tan(d_theta_next), (iron_r_inn + iron_width_barrel), fabs(iron_width_endcap/(2*tan(theta_min))),  0, 2*M_PI);

		G4LogicalVolume *Iron_LV_posdir = new G4LogicalVolume(Cone_Trk, idSupportMaterial, "Iron_ID_cone_endcap");

		new G4PVPlacement(
						0,               //* rotation
						G4ThreeVector(0, 0,  -1* direction*((iron_r_inn+0.5*iron_width_endcap)/tan(theta_min))), //* Placed the pixel in specific way, that its slices goes throught (0 ,0, 0)
						Iron_LV_posdir,          //* its logical volume
						"Iron_ID_gap_endcap",          //* its name
						GlobalLV,                //* its mother  volume
						false,            //* no boolean operation
						0,             //* copy number
						fCheckOverlaps
							);
		Iron_LV_posdir->SetVisAttributes(Iron_Support_VisAtt);
	}



}


void InnerConstruction::PixelTrk_EndCap(long double r_inn_trkPix, long double r_out_trkPix, G4VisAttributes* VisAtt, int direction) 
{
	
	
	long double length_cone_min = (r_inn_trkPix)/tan(theta_min);
	long double length_cone_max = length_cone_min+(r_out_trkPix-r_inn_trkPix)/tan(theta_min);
	if (direction == -1)
	{
		long double buf = length_cone_min;
		length_cone_min = length_cone_max;
		length_cone_max = buf;
	}
	long double d_theta = 2*atan(exp(-1*config_obj.max_eta_barrel));
	long double d_theta_next = 2*atan(exp(-1*(config_obj.max_eta_endcap)));


	G4Cons *Cone_Trk = new G4Cons("Cone_Gap", (length_cone_max)*tan(d_theta_next), length_cone_max*tan(d_theta),(length_cone_min)*tan(d_theta_next),length_cone_min*tan(d_theta), fabs((length_cone_max-length_cone_min)/2),  0, 2*M_PI);

	G4LogicalVolume *Trk_LV_posdir = new G4LogicalVolume(Cone_Trk, elSi, "Inner_Cone_Gap");

	new G4PVPlacement(
					0,               //* rotation
					G4ThreeVector(0, 0,  -1* direction*(length_cone_max+length_cone_min)/2), //* Placed the pixel in specific way, that its slices goes throught (0 ,0, 0)
					Trk_LV_posdir,          //* its logical volume
					"Iron_PL",          //* its name
					MagFieldLV,                //* its mother  volume
					false,            //* no boolean operation
					0,             //* copy number
					fCheckOverlaps
		);


	length_cone_min = (r_out_trkPix)/tan(theta_min);
	length_cone_max = length_cone_min+(backingThickness)/tan(theta_min);
	if (direction == -1)
	{
		long double buf = length_cone_min;
		length_cone_min = length_cone_max;
		length_cone_max = buf;
	}
	d_theta = 2*atan(exp(-1*config_obj.max_eta_barrel));
	d_theta_next = 2*atan(exp(-1*config_obj.max_eta_endcap));

	G4Cons *Cone_Trk_iron = new G4Cons("Cone_Gap", (length_cone_max)*tan(d_theta_next), length_cone_max*tan(d_theta),(length_cone_min)*tan(d_theta_next),length_cone_min*tan(d_theta), fabs((length_cone_max-length_cone_min)/2),  0, 2*M_PI);
	G4LogicalVolume *Inner_trkPix_LV_iron = new G4LogicalVolume(Cone_Trk_iron, iron, "Inner_trkPix_LV_iron");
	VolumeRoles::RegisterLayerBacking(Inner_trkPix_LV_iron);
	new G4PVPlacement(
					0,               //* rotation
					G4ThreeVector(0, 0,  -1* direction*(length_cone_max+length_cone_min)/2), //* Placed the pixel in specific way, that its slices goes throught (0 ,0, 0)
					Inner_trkPix_LV_iron,          //* its logical volume
					"Iron_PL",          //* its name
					MagFieldLV,                //* its mother  volume
					false,            //* no boolean operation
					0,             //* copy number
					fCheckOverlaps
		);

	Trk_LV_posdir->SetVisAttributes(VisAtt);
	VisAtt->SetForceSolid(true);
	Inner_trkPix_LV_iron->SetVisAttributes(VisAtt);
}
void InnerConstruction::PixelTrk_EndCap(long double r_inn_trkPix, long double r_out_trkPix, long double width, long double Abs_Position, G4VisAttributes* VisAtt, int direction, bool isOutermostLayer) 
{


	G4Tubs *Cone_Trk = new G4Tubs("Cone_Gap", r_inn_trkPix, r_out_trkPix, width/2,  0, 2*M_PI);

	G4LogicalVolume *Trk_LV_posdir = new G4LogicalVolume(Cone_Trk, elSi, "Inner_Cone_Gap");

	std::string detName = "Inner_si_endcap_PL";
	std::string supName = "Inner_Iron_PL";
	if ( isOutermostLayer ) {
	    detName += "_outermostInner";
	    supName += "_outermostInner";
	}
	
	auto* detectorPV = new G4PVPlacement(
					0,               //* rotation
					G4ThreeVector(0, 0,  -1* direction*Abs_Position), //* Placed the pixel in specific way, that its slices goes throught (0 ,0, 0)
					Trk_LV_posdir,          //* its logical volume
					detName,          //* its name
					MagFieldLV,                //* its mother  volume
					false,            //* no boolean operation
					0,             //* copy number
					fCheckOverlaps
		);


	// The backing starts widthiron_add/2 behind the disk centre (as for the
	// nominal 350 um) and is backingThickness thick.
	G4Tubs *Cone_Trk_iron = new G4Tubs("Cone_Gap", r_inn_trkPix, r_out_trkPix, backingThickness/2,  0, 2*M_PI);
	G4LogicalVolume *Inner_trkPix_LV_iron = new G4LogicalVolume(Cone_Trk_iron, iron, "Inner_trkPix_LV_iron");
	VolumeRoles::RegisterLayerBacking(Inner_trkPix_LV_iron);
	auto* backingPV = new G4PVPlacement(
					0,               //* rotation
					G4ThreeVector(0, 0,  -1* direction*(Abs_Position+widthiron_add+backingExtra/2)), //* Placed the pixel in specific way, that its slices goes throught (0 ,0, 0)
					Inner_trkPix_LV_iron,          //* its logical volume
					supName,          //* its name
					MagFieldLV,                //* its mother  volume
					false,            //* no boolean operation
					0,             //* copy number
					fCheckOverlaps
		);
	if (backingExtra != 0) variationPlacements.push_back(backingPV);
	if ( isOutermostLayer ) {
	    // The extrapolation to the outermost layer finds these placements by
	    // pointer, not by name (issue #161).
	    VolumeRoles::RegisterOutermostTrackerLayer( detectorPV );
	    VolumeRoles::RegisterOutermostTrackerLayer( backingPV );
	}

	Trk_LV_posdir->SetVisAttributes(VisAtt);
	VisAtt->SetForceSolid(true);
	Inner_trkPix_LV_iron->SetVisAttributes(VisAtt);
}

void InnerConstruction::PixelTrk_Barrel(long double r_inn_trkPix, long double r_out_trkPix, G4VisAttributes* VisAtt) 
{
	
	long double l_Pix =  r_out_trkPix/tan(theta_min);
	long double l_Pix_iron =  (r_out_trkPix+backingThickness)/tan(theta_min);
	

  	G4Tubs *Inner_trkPix = new G4Tubs("Inner_trkPix",r_inn_trkPix,r_out_trkPix, l_Pix, 0,config_obj.max_phi);
	G4LogicalVolume *Inner_trkPix_LV = new G4LogicalVolume(Inner_trkPix, elSi, "Inner_trkPix_LV");
	new G4PVPlacement(
					0,                // no rotation
					G4ThreeVector(0., 0., 0. ),
					Inner_trkPix_LV,          // its logical volume
					"Inner_trkPix_PL",          // its name
					MagFieldLV,                // its mother  volume
					false,            // no boolean operation
					0 ,               // copy number
					fCheckOverlaps
	);
	G4Tubs *Inner_trkPix_iron = new G4Tubs("Inner_trkPix_iron", r_out_trkPix, r_out_trkPix+backingThickness, l_Pix_iron,0,config_obj.max_phi);
	G4LogicalVolume *Inner_trkPix_LV_iron = new G4LogicalVolume(Inner_trkPix_iron, iron, "Inner_trkPix_LV_iron");
	VolumeRoles::RegisterLayerBacking(Inner_trkPix_LV_iron);
	new G4PVPlacement(
					0,                // no rotation
					G4ThreeVector(0., 0., 0. ),
					Inner_trkPix_LV_iron,          // its logical volume
					"Inner_trkPix_PL_iron",          // its name
					MagFieldLV,                // its mother  volume
					false,            // no boolean operation
					0 ,              // copy number
					fCheckOverlaps
	);
	Inner_trkPix_LV->SetVisAttributes(VisAtt);
	Inner_trkPix_LV_iron->SetVisAttributes(VisAtt);
}

void InnerConstruction::PixelTrk_Barrel(long double r_inn_trkPix, long double r_out_trkPix, long double length_var, G4VisAttributes* VisAtt, bool isOutermostLayer) 
{

	std::string detName = "Inner_trkPix_PL";
	std::string supName = "Inner_trkPix_PL_iron";
	if ( isOutermostLayer ) {
	    detName += "_outermostInner";
	    supName += "_outermostInner";
	}
	
  	G4Tubs *Inner_trkPix = new G4Tubs("Inner_trkPix",r_inn_trkPix,r_out_trkPix, length_var, 0,config_obj.max_phi);
	G4LogicalVolume *Inner_trkPix_LV = new G4LogicalVolume(Inner_trkPix, elSi, "Inner_trkPix_LV");
	auto* detectorPV = new G4PVPlacement(
					0,                // no rotation
					G4ThreeVector(0., 0., 0. ),
					Inner_trkPix_LV,          // its logical volume
					detName,          // its name
					MagFieldLV,                // its mother  volume
					false,            // no boolean operation
					0 ,               // copy number
					fCheckOverlaps
	);
	G4Tubs *Inner_trkPix_iron = new G4Tubs("Inner_trkPix_iron", r_out_trkPix, r_out_trkPix+backingThickness, length_var,0,config_obj.max_phi);
	G4LogicalVolume *Inner_trkPix_LV_iron = new G4LogicalVolume(Inner_trkPix_iron, iron, "Inner_trkPix_LV_iron");
	VolumeRoles::RegisterLayerBacking(Inner_trkPix_LV_iron);
	auto* backingPV = new G4PVPlacement(
					0,                // no rotation
					G4ThreeVector(0., 0., 0. ),
					Inner_trkPix_LV_iron,          // its logical volume
					supName,          // its name
					MagFieldLV,               // its mother  volume
					false,            // no boolean operation
					0 ,              // copy number
					fCheckOverlaps
	);
	if (backingExtra != 0) variationPlacements.push_back(backingPV);
	if ( isOutermostLayer ) {
	    VolumeRoles::RegisterOutermostTrackerLayer( detectorPV );
	    VolumeRoles::RegisterOutermostTrackerLayer( backingPV );
	}
	Inner_trkPix_LV->SetVisAttributes(VisAtt);
	VisAtt->SetForceSolid(true);
	Inner_trkPix_LV_iron->SetVisAttributes(VisAtt);
	
}

// ---------------------------------------------------------------------------
// Tracker_layout "lhc_like" (docs/tracker_layouts.md)
//
// A CMS/ATLAS-like tracker at the level of continuous cylinders and disks:
// the barrel layers are those of the toy layout, but the layers are backed by
// a tracker-module mixture instead of pure carbon, the strip layers carry
// double-sided modules, services run along the barrel and leave it at the
// barrel/endcap transition and at the far ends, and the endcap has a few pixel
// disks close to the interaction point followed by strip disks. The amounts are
// tuned to bring X/X0 versus |eta| within a factor 1.5 of the CMS Phase-1
// tracker, not to copy it.
// ---------------------------------------------------------------------------
namespace {
// All lengths in mm.
struct LhcLikeTuning {
    // Double-sided strip modules: extra module mixture in front of each strip layer.
    double stripModuleExtra = 4.5;
    // Cables along each strip layer: thickness grows linearly from z = 0 to the barrel end.
    double barrelCablesCentre = 1.0;
    double barrelCablesEnd = 12.0;
    // Pixel services: flanges at the ends of the pixel barrel and two cylinders
    // that carry them to the end of the tracker (CMS: connectors and port cards
    // at r = 130-150 mm and 170-190 mm).
    double pixelFlange = 12.0;
    double pixelServicesInnerRadius = 138.0;
    double pixelServicesInnerThickness = 5.0;
    double pixelServicesInnerZ = 950.0;
    double pixelServicesOuterRadius = 172.0;
    double pixelServicesOuterThickness = 8.0;
    double pixelServicesOuterZ = 700.0;
    // Services leaving the barrel between barrel and endcap.
    double transitionZ = 1165.0;
    double transitionInnermost = 20.0;   // r = 230-350 mm
    double transitionInner = 60.0;   // r = 350-650 mm
    double transitionOuter = 70.0;   // r = 650-1005 mm
    // Cooling, cables and electronics on each strip disk but the last, which
    // has the endcap services behind it.
    double diskServicesOffset = 10.0;   // from the centre of the disk
    double diskServicesInner = 7.0;   // r = 230-500 mm
    double diskServicesOuter = 10.0;   // r = 500-1000 mm
    // Patch panels and services at the far ends of the tracker.
    double endcapServicesZ = 2720.0;
    double endcapServicesInner = 40.0;   // r = 40-500 mm
    double endcapServicesOuter = 30.0;   // r = 500-1050 mm
};
const LhcLikeTuning kLhcLike;
}

std::vector<InnerConstruction::EndcapDisk> InnerConstruction::LhcLikeEndcapDisks() const
{
    std::vector<EndcapDisk> disks;
    for (long double z : pos_EndCap_LhcPix)
        disks.push_back({r_inn_trkPix0, r_out_trkPix4, z, thiknesPix, false});
    for (long double z : pos_EndCap_LhcStr)
        disks.push_back({230 * mm, r_out_trkStr3, z, thiknesStr, true});
    return disks;
}

G4Material* InnerConstruction::TrackerModuleMixture()
{
    // Smeared tracker module: carbon-fibre support, readout chips and hybrids
    // (Si), copper and aluminium traces and pipes, polyimide flex and coolant.
    // Mass fractions; the density averages over the module volume.
    if (auto* existing = G4Material::GetMaterial("COCOA_TrackerModule", false))
        return existing;
    auto* m = new G4Material("COCOA_TrackerModule", 1.6 * g / cm3, 6);
    m->AddMaterial(NistMaterial("G4_C"), 0.45);
    m->AddMaterial(NistMaterial("G4_Si"), 0.15);
    m->AddMaterial(NistMaterial("G4_Cu"), 0.08);
    m->AddMaterial(NistMaterial("G4_Al"), 0.07);
    m->AddMaterial(NistMaterial("G4_KAPTON"), 0.15);
    m->AddMaterial(LiquidCO2(), 0.10);
    return m;
}

G4Material* InnerConstruction::TrackerServiceMixture()
{
    // Smeared services: copper cables in polyimide, aluminium cooling pipes
    // with coolant, carbon-fibre trays.
    if (auto* existing = G4Material::GetMaterial("COCOA_TrackerServices", false))
        return existing;
    auto* m = new G4Material("COCOA_TrackerServices", 1.5 * g / cm3, 5);
    m->AddMaterial(NistMaterial("G4_Cu"), 0.25);
    m->AddMaterial(NistMaterial("G4_Al"), 0.20);
    m->AddMaterial(NistMaterial("G4_KAPTON"), 0.25);
    m->AddMaterial(LiquidCO2(), 0.20);
    m->AddMaterial(NistMaterial("G4_C"), 0.10);
    return m;
}

void InnerConstruction::CheckLayoutComponents() const
{
    if (config_obj.LhcLikeTracker())
        return;
    const auto& variation = config_obj.tracker_variation;
    for (const char* component : {"strip_module_extra", "barrel_cables", "pixel_services",
                                  "pixel_flange_services", "transition_services", "endcap_disk_services",
                                  "endcap_services"}) {
        if (variation.components.count(component) || variation.density_scale.count(component) ||
            variation.material_override.count(component))
            throw std::runtime_error("Tracker geometry variation '" + variation.name + "' configures component '" +
                                     component + "', which exists only with Tracker_layout \"lhc_like\"");
    }
}

void InnerConstruction::BuildLhcLikeServices()
{
    const auto& variation = config_obj.tracker_variation;
    const auto& t = kLhcLike;
    auto* serviceVis = new G4VisAttributes(true, G4Colour(0.8, 0.5, 0.2));
    auto* moduleVis = new G4VisAttributes(true, G4Colour(0.3, 0.6, 0.3));
    serviceVis->SetForceSolid(true);
    moduleVis->SetForceSolid(true);
    auto place = [&](G4VSolid* solid, G4Material* material, const std::string& name, G4double z,
                     G4VisAttributes* vis, G4int copy) {
        auto* lv = new G4LogicalVolume(solid, material, "Inner_Detailed_" + name + "_LV");
        lv->SetVisAttributes(vis);
        // Always overlap-checked (CheckVariationOverlaps).
        variationPlacements.push_back(new G4PVPlacement(nullptr, G4ThreeVector(0., 0., z), lv,
                                                        "Inner_Detailed_" + name + "_PL", MagFieldLV, false, copy,
                                                        fCheckOverlaps));
    };

    const std::array<long double, 4> stripRadii = {r_inn_trkStr0, r_inn_trkStr1, r_inn_trkStr2, r_inn_trkStr3};
    const G4double stripHalfLength = 1150 * mm;

    // Double-sided strip modules and cables, in front of each strip layer.
    for (std::size_t i = 0; i < stripRadii.size(); ++i) {
        const std::string suffix = std::to_string(i);
        const G4double moduleOuter = stripRadii[i] - 1.0 * mm;
        const G4double moduleInner = moduleOuter - t.stripModuleExtra * mm;
        if (variation.ComponentEnabled("strip_module_extra"))
            place(new G4Tubs("Inner_Detailed_StripModuleExtra_Solid_" + suffix, moduleInner, moduleOuter,
                             stripHalfLength, 0., config_obj.max_phi),
                  ComponentMaterial("strip_module_extra", TrackerModuleMixture()), "StripModuleExtra_" + suffix, 0.,
                  moduleVis, static_cast<G4int>(i));
        if (variation.ComponentEnabled("barrel_cables")) {
            const G4double r0 = moduleInner - 0.5 * mm - t.barrelCablesEnd * mm;
            auto* material = ComponentMaterial("barrel_cables", TrackerServiceMixture());
            for (int side : {1, -1}) {
                // G4Cons: radii 1 at -dz, radii 2 at +dz; thicker towards the barrel end.
                const G4double rCentre = r0 + t.barrelCablesCentre * mm, rEnd = r0 + t.barrelCablesEnd * mm;
                auto* solid = new G4Cons("Inner_Detailed_BarrelCables_Solid_" + suffix + "_" + std::to_string(side),
                                         r0, side > 0 ? rCentre : rEnd, r0, side > 0 ? rEnd : rCentre,
                                         0.5 * stripHalfLength, 0., config_obj.max_phi);
                place(solid, material, "BarrelCables_" + suffix + "_" + std::to_string(side),
                      side * 0.5 * stripHalfLength, serviceVis, side);
            }
        }
    }

    // Pixel service flanges at the ends of the pixel barrel.
    if (variation.ComponentEnabled("pixel_flange_services")) {
        auto* material = ComponentMaterial("pixel_flange_services", TrackerServiceMixture());
        auto* solid = new G4Tubs("Inner_Detailed_PixelFlange_Solid", 45 * mm, 265 * mm, 0.5 * t.pixelFlange * mm,
                                 0., config_obj.max_phi);
        for (int side : {1, -1})
            place(solid, material, "PixelFlange_" + std::to_string(side),
                  side * (290 * mm + 0.5 * t.pixelFlange * mm), serviceVis, side);
    }

    // Pixel services running along the tracker to its end (inside the strip endcap bore).
    if (variation.ComponentEnabled("pixel_services")) {
        auto* material = ComponentMaterial("pixel_services", TrackerServiceMixture());
        const G4double zEnd = 2690 * mm;
        const std::array<std::tuple<const char*, double, double, double>, 2> cylinders = {{
            {"PixelServicesInner", t.pixelServicesInnerRadius, t.pixelServicesInnerThickness, t.pixelServicesInnerZ},
            {"PixelServicesOuter", t.pixelServicesOuterRadius, t.pixelServicesOuterThickness, t.pixelServicesOuterZ}}};
        for (const auto& [name, radius, thickness, zStart] : cylinders) {
            const G4double z0 = zStart * mm;
            auto* solid = new G4Tubs(std::string("Inner_Detailed_") + name + "_Solid", radius * mm,
                                     (radius + thickness) * mm, 0.5 * (zEnd - z0), 0., config_obj.max_phi);
            for (int side : {1, -1})
                place(solid, material, std::string(name) + "_" + std::to_string(side), side * 0.5 * (z0 + zEnd),
                      serviceVis, side);
        }
    }

    // Services leaving the barrel at the barrel/endcap transition.
    if (variation.ComponentEnabled("transition_services")) {
        auto* material = ComponentMaterial("transition_services", TrackerServiceMixture());
        // Annuli at increasing radius: thickest where the services of the
        // inner layers leave the barrel (|eta| ~ 1.4-1.7).
        const std::array<std::tuple<const char*, double, double, double>, 3> annuli = {{
            {"TransitionInnermost", 230., 350., t.transitionInnermost},
            {"TransitionInner", 350., 650., t.transitionInner},
            {"TransitionOuter", 650., 1005., t.transitionOuter}}};
        for (const auto& [name, rMin, rMax, thickness] : annuli) {
            auto* solid = new G4Tubs(std::string("Inner_Detailed_") + name + "_Solid", rMin * mm, rMax * mm,
                                     0.5 * thickness * mm, 0., config_obj.max_phi);
            for (int side : {1, -1})
                place(solid, material, std::string(name) + "_" + std::to_string(side),
                      side * (t.transitionZ + 0.5 * thickness) * mm, serviceVis, side);
        }
    }

    // Services on the strip disks.
    if (variation.ComponentEnabled("endcap_disk_services")) {
        auto* material = ComponentMaterial("endcap_disk_services", TrackerServiceMixture());
        const std::array<std::tuple<const char*, double, double, double>, 2> annuli = {{
            {"EndcapDiskServicesInner", 230., 500., t.diskServicesInner},
            {"EndcapDiskServicesOuter", 500., 1000., t.diskServicesOuter}}};
        for (const auto& [name, rMin, rMax, thickness] : annuli) {
            auto* solid = new G4Tubs(std::string("Inner_Detailed_") + name + "_Solid", rMin * mm, rMax * mm,
                                     0.5 * thickness * mm, 0., config_obj.max_phi);
            for (std::size_t i = 0; i + 1 < std::size(pos_EndCap_LhcStr); ++i) {
                const G4double z = static_cast<G4double>(pos_EndCap_LhcStr[i]) + (t.diskServicesOffset + 0.5 * thickness) * mm;
                for (int side : {1, -1})
                    place(solid, material, std::string(name) + "_" + std::to_string(i) + "_" + std::to_string(side),
                          side * z, serviceVis, side);
            }
        }
    }

    // Patch panels and services at the far ends; thicker at small radius.
    if (variation.ComponentEnabled("endcap_services")) {
        auto* material = ComponentMaterial("endcap_services", TrackerServiceMixture());
        const std::array<std::tuple<const char*, double, double, double>, 2> annuli = {{
            {"EndcapServicesInner", 40., 500., t.endcapServicesInner},
            {"EndcapServicesOuter", 500., 1050., t.endcapServicesOuter}}};
        for (const auto& [name, rMin, rMax, thickness] : annuli) {
            auto* solid = new G4Tubs(std::string("Inner_Detailed_") + name + "_Solid", rMin * mm, rMax * mm,
                                     0.5 * thickness * mm, 0., config_obj.max_phi);
            for (int side : {1, -1})
                place(solid, material, std::string(name) + "_" + std::to_string(side),
                      side * (t.endcapServicesZ + 0.5 * thickness) * mm, serviceVis, side);
        }
    }
}

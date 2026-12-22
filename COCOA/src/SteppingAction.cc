//
// ********************************************************************
// * License and Disclaimer                                           *
// *                                                                  *
// * The  Geant4 software  is  copyright of the Copyright Holders  of *
// * the Geant4 Collaboration.  It is provided  under  the terms  and *
// * conditions of the Geant4 Software License,  included in the file *
// * LICENSE and available at  http://cern.ch/geant4/license .  These *
// * include a list of copyright holders.                             *
// *                                                                  *
// * Neither the authors of this software system, nor their employing *
// * institutes,nor the agencies providing financial support for this *
// * work  make  any representation or  warranty, express or implied, *
// * regarding  this  software system or assume any liability for its *
// * use.  Please see the license in the file  LICENSE  and URL above *
// * for the full disclaimer and the limitation of liability.         *
// *                                                                  *
// * This  code  implementation is the result of  the  scientific and *
// * technical work of the GEANT4 collaboration.                      *
// * By using,  copying,  modifying or  distributing the software (or *
// * any work based  on the software)  you  agree  to acknowledge its *
// * use  in  resulting  scientific  publications,  and indicate your *
// * acceptance of all terms of the Geant4 Software license.          *
// ********************************************************************

// #include "OutputRunAction.hh"
#include "Track_profiler.hh"
#include "Track_limits.hh"
#include "G4Region.hh"
#include "G4RegionStore.hh"
#include "G4ParticleDefinition.hh"
#include "G4ParticleTypes.hh"
#include "G4SteppingManager.hh"
#include "G4Step.hh"
#include "G4StepPoint.hh"
#include "G4Track.hh"
#include "G4Trajectory.hh"
#include "G4TrackStatus.hh"
#include "G4VPhysicalVolume.hh"
#include "G4RunManager.hh"
// #include "DataStorage.hh"
#include "SteppingAction.hh"
#include "CaloBinning.hh"
#include "VolumeRoles.hh"
#include <tuple>
#include "Truth_record_data.hh"
#include "DetectorConstruction.hh"
#include "DetectorGeometryDefinitions.hh"
//#include "FullTrajectoryInfo.hh"
#include <math.h>
#include <string>
#include <algorithm>
#include <unordered_map>

SteppingAction::SteppingAction(Geometry_definition Geometry) : G4UserSteppingAction()
{

	geometry = Geometry;
	theta_min = 2 * atan(exp(-1 * config_json_var.max_eta_barrel));

	// Calorimeter layer volumes of the geantino scan -> index in the per-layer
	// X0/lambda vectors (ECAL from 1, one slot for the iron gap, then HCAL),
	// built once instead of composing the names on every step (issue #49).
	int layer_index = 0;
	for (const char *system : {"ECAL", "HCAL"})
	{
		const auto &pixels = std::string(system) == "ECAL" ? geometry.number_of_pixels_ECAL : geometry.number_of_pixels_HCAL;
		for (size_t low = 0; low < pixels.size(); ++low)
			for (size_t high = 0; high < pixels.at(low).size(); ++high)
			{
				for (const char *suffix : {"_forward_LV", "_back_LV", "_Endcap_forward_LV", "_Endcap_back_LV"})
				{
					std::string name = std::string(system) + "N_N" + suffix;
					name[4] = (char)(low + 49);
					name[6] = (char)(high + 49);
					m_geantino_layers.emplace(name, layer_index + 1);
				}
				++layer_index;
			}
		++layer_index; // the iron gap follows the ECAL
	}
	cone_min_length_flatten = geometry.layer_inn_radius_flatten;
	cone_max_length_flatten = geometry.layer_out_radius_flatten;
	int nLow_Layers = geometry.layer_out_radius_flatten.size();
	for (int ilow_layer = 0; ilow_layer < nLow_Layers; ilow_layer++)
	{
		cone_min_length_flatten.at(ilow_layer) = geometry.layer_inn_radius_flatten.at(ilow_layer) / tan(theta_min);
		cone_max_length_flatten.at(ilow_layer) = geometry.layer_out_radius_flatten.at(ilow_layer) / tan(theta_min);
	}
}

SteppingAction::~SteppingAction()
{
	;
}

int *SteppingAction::CellIndex(const char* cellName, double XPos, double YPos, double ZPos)
{
    //
    // Determine layer, eta and phi indices among the set of low resolution cells.
    //
    // For the layer index the cell name is used. It is assumed that this name starts with
    // ECAL<layer index + 1>_ or HCAL<layer index + 1>_ if the passed named actually belongs to
    // a calorimeter cell (more precisely, the 'CAL' subtring counts).
    //
	int R_Bin(-1), Eta_Bin(-1), Phi_Bin(-1);

	static int ZXYBin[3] = {-1};
	std::string name = cellName;
	if ( name.size() < 5 || name.compare( 1, 3, "CAL" ) != 0 ) {  // only called with names of registered cells
	    ZXYBin[0] = -1;
	    ZXYBin[1] = -1;
	    ZXYBin[2] = -1;
	    return ZXYBin;
	}
	
	int         kFirstUnderscore      = name.find_first_of( "_" );
	int         nDigitsMainLayerIndex = kFirstUnderscore - 4;
	std::string nameSubLayerPart      = name.substr( kFirstUnderscore + 1, name.length() - ( kFirstUnderscore + 1 ) );
	int         nDigistSubLayerIndex  = nameSubLayerPart.find_first_of( "_" );

	int mainLayerIndex = atoi( name.substr( 4, nDigitsMainLayerIndex ).c_str() ) - 1;
	int subLayerIndex  = atoi( name.substr( 4 + nDigitsMainLayerIndex + 1, nDigistSubLayerIndex ).c_str() ) - 1;
	R_Bin              = subLayerIndex;
	//
	// Now count all previous sublayers and add the result to R_Bin
	//
	bool isECAL = true;
	if ( name.substr( 0, 1 ) == "H" )
	    isECAL = false;

	
	for( size_t iMainLayer = 0; iMainLayer < geometry.layer_inn_radius_ECAL.size(); ++iMainLayer ) {
	    if ( isECAL && iMainLayer == mainLayerIndex ) {
			break;
		}
	    R_Bin += geometry.layer_inn_radius_ECAL[iMainLayer].size();
	}
	if ( !isECAL ) {
	    for( size_t iMainLayer = 0; iMainLayer < geometry.layer_inn_radius_HCAL.size(); ++iMainLayer ) {
		if ( iMainLayer == mainLayerIndex ) {
		    break;
		}
		R_Bin += geometry.layer_inn_radius_HCAL[iMainLayer].size();
	    }
	}
	
	double r_sqr = pow(XPos, 2) + pow(YPos, 2);

	double PhiPos = atan2(YPos, XPos);
	if (PhiPos < 0)
		PhiPos += config_json_var.max_phi;

	double EtaPos = -1 * log(tan(0.5 * acos(ZPos / pow(r_sqr + pow(ZPos, 2), 0.5))));

	// The step starts in a calorimeter cell, i.e. inside the acceptance. A
	// pre-step point on the outer edge of the endcap was rounded to
	// |eta| = 3 + 3e-15, outside every bin, and at eta = +3 or phi = 2 pi
	// floor() gave the index one past the last bin: the whole deposit of the
	// step was dropped (issue #103). CaloEtaPhiBin assigns such points to the
	// last bin; inside the acceptance the binning is unchanged.
	std::tie(Eta_Bin, Phi_Bin) = CaloEtaPhiBin(EtaPos, PhiPos, geometry.number_of_pixels_flatten.at(R_Bin),
	                                           geometry.layer_deta_flatten.at(R_Bin),
	                                           geometry.layer_dphi_flatten.at(R_Bin), config_json_var.max_eta_endcap);

	ZXYBin[0] = R_Bin;
	ZXYBin[1] = Eta_Bin;
	ZXYBin[2] = Phi_Bin;

	return ZXYBin;
}


void SteppingAction::UserSteppingAction(const G4Step *astep)
{
	TrackProfiler::SteppingTimer profile_timer;
	TrackProfiler::Step(astep);
	// Truth record: material traversed, interaction vertices, exits from the
	// tracker region (docs/output_schema.md).
	Truth_record_data::GetInstance().Step(astep);

	G4Track *aTrack = astep->GetTrack();
	
	// Bound the transport time of loopers (issue #90). Low-momentum charged
	// particles can circle for tens of kilometres in the vacuum of the field
	// volume. Kill a charged track once its path inside the field volume
	// exceeds Max_charged_track_length_in_field_mm, and any track after
	// Track_limits::kMaxSteps steps. Both are counted in RunInfo.
	Track_limits &limits = Track_limits::Get();
	if ( aTrack->GetCurrentStepNumber() == 1 )
	    m_field_length = 0;
	const G4VPhysicalVolume *pre_volume = astep->GetPreStepPoint()->GetPhysicalVolume();
	if ( config_json_var.max_charged_track_length_in_field > 0 &&
	     aTrack->GetDefinition()->GetPDGCharge() != 0 &&
	     pre_volume && pre_volume->GetLogicalVolume()->GetFieldManager() )
	{
	    m_field_length += astep->GetStepLength();
	    if ( m_field_length > config_json_var.max_charged_track_length_in_field &&
	         aTrack->GetTrackStatus() != fStopAndKill )
	    {
		aTrack->SetTrackStatus( fStopAndKill );
		++limits.field_length_kills;
		limits.field_length_kill_ekin += aTrack->GetKineticEnergy() / MeV;
		TrackProfiler::Kill( aTrack, "field_length" );
	    }
	}
	if ( aTrack->GetCurrentStepNumber() > Track_limits::kMaxSteps &&
	     aTrack->GetTrackStatus() != fStopAndKill )
	{
	    aTrack->SetTrackStatus( fStopAndKill );
	    ++limits.step_limit_kills;
	    limits.step_limit_kill_ekin += aTrack->GetKineticEnergy() / MeV;
	    TrackProfiler::Kill( aTrack, "step_limit" );
	}

	// With Kill_particles_entering_calorimeter: this step crosses into a
	// calorimeter cell. Tracks that start in a cell never get here (they are
	// stopped in TrackingAction), except geantinos (issue #222).
	const bool enters_killed = config_json_var.kill_particles_entering_calorimeter &&
				   !Truth_record_data::IsCalorimeterCell( pre_volume ) &&
				   Truth_record_data::IsCalorimeterCell( astep->GetPostStepPoint()->GetPhysicalVolume() );

	// Calorimeter transport cuts (docs/output_schema.md, Configuration keys).
	// They act outside the tracker region only, after the truth record has
	// seen the step, so the tracker truth and the calorimeter-face columns
	// are unaffected. Geantinos are exempt: a material scan must cross the
	// whole detector, and a geantino deposits nothing, so the cuts would only
	// truncate its X0/lambda per layer (issue #200).
	if ( aTrack->GetTrackStatus() != fStopAndKill &&
	     aTrack->GetDefinition()->GetParticleType() != "geantino" )
	{
	    if ( !m_tracker_region_looked_up ) {
		// Regions exist only after the run manager is initialised.
		m_tracker_region = G4RegionStore::GetInstance()->GetRegion( "TrackerRegion", false );
		m_tracker_region_looked_up = true;
	    }
	    const G4StepPoint *pre_point = astep->GetPreStepPoint();
	    const bool outside_tracker = pre_point->GetPhysicalVolume()->GetLogicalVolume()->GetRegion() != m_tracker_region;
	    auto kill = [&]( long &count, double &ekin, const char *reason ) {
		aTrack->SetTrackStatus( fStopAndKill );
		++count;
		ekin += aTrack->GetKineticEnergy() / MeV;
		TrackProfiler::Kill( aTrack, reason );
	    };
	    if ( enters_killed )
		kill( limits.calorimeter_entry_kills, limits.calorimeter_entry_kill_ekin, "calorimeter_entry" );
	    else if ( outside_tracker && config_json_var.calorimeter_neutron_ekin_cut > 0 &&
		      aTrack->GetDefinition() == G4Neutron::Definition() &&
		      aTrack->GetKineticEnergy() < config_json_var.calorimeter_neutron_ekin_cut )
		kill( limits.neutron_ekin_kills, limits.neutron_ekin_kill_ekin, "neutron_ekin" );
	    else if ( outside_tracker && config_json_var.calorimeter_time_cut > 0 &&
		      aTrack->GetGlobalTime() > config_json_var.calorimeter_time_cut )
		kill( limits.time_kills, limits.time_kill_ekin, "time" );
	}
	
	auto edep = astep->GetTotalEnergyDeposit();
	Full_trajectory_info_data &trajectories = Full_trajectory_info_data::GetInstance();
	
	G4ThreeVector PreStepPoint = astep->GetPreStepPoint()->GetPosition();
	G4ThreeVector PostStepPoint = astep->GetPostStepPoint()->GetPosition();
	G4ThreeVector momentum      = aTrack->GetDynamicParticle()->GetMomentum();
	G4TouchableHandle touch1 = astep->GetPreStepPoint()->GetTouchableHandle();
	G4LogicalVolume *lvol    = touch1->GetVolume()->GetLogicalVolume();
	G4int trackID            = aTrack->GetTrackID();
	G4int trackPdgId         = aTrack->GetDefinition()->GetPDGEncoding();
	const G4String &volume_name = touch1->GetVolume()->GetName();
	G4double eKin            = aTrack->GetKineticEnergy();
	// Geant4 primary this track descends from (families are set in
	// TrackingAction), -1 if none.
	const int primary_idx    = trajectories.PrimaryOf( trackID );

	// Same-pdgid daughter (or the primary itself) of maximum kinetic energy in
	// the calorimeter and in the outermost inner-detector layer. A track that
	// is killed on entering the calorimeter (Kill_particles_entering_calorimeter)
	// has no step inside it; its entry point is used instead.
	const G4ThreeVector &extrap_point = enters_killed ? PostStepPoint : PreStepPoint;
	// Calorimeter cells and the outermost tracker layer are recognised by
	// identity (VolumeRoles), not by name, so that imported volumes cannot
	// pass for them (issue #161).
	const VolumeRoles::Calorimeter calo_role = VolumeRoles::CalorimeterOf( lvol );
	const bool in_calo_cell = calo_role == VolumeRoles::Calorimeter::ECAL || calo_role == VolumeRoles::Calorimeter::HCAL;
	const bool in_calo = enters_killed || in_calo_cell;
	if ( primary_idx >= 0 &&
	     ( in_calo || VolumeRoles::IsOutermostTrackerLayer( touch1->GetVolume() ) ) ) {

	    FullTrajectoryInfo &trajectory = trajectories.fAllTrajectoryInfo[primary_idx];

	    if ( trackPdgId == trajectory.fPDGCode ) {

		float &maxEkin = in_calo ? trajectory.caloExtrapolMaxEkin : trajectory.idExtrapolMaxEkin;
		if ( eKin > maxEkin ) {

		    maxEkin = eKin;
		    const float eta = ThetaToEta( acos( extrap_point.z() / sqrt( sqr( extrap_point.x() ) + sqr( extrap_point.y() ) + sqr( extrap_point.z() ) ) ) );
		    const float phi = GetPhi( extrap_point.x(), extrap_point.y() );
		    ( in_calo ? trajectory.caloExtrapolEta : trajectory.idExtrapolEta ) = eta;
		    ( in_calo ? trajectory.caloExtrapolPhi : trajectory.idExtrapolPhi ) = phi;

		}

	    }

	}
	
	//*Geantino

	G4ParticleDefinition* particle0 = aTrack->GetDefinition();
	if (particle0 == G4Geantino::Geantino() && touch1->GetHistoryDepth() > 0) // not in the world volume (EXP_HALL)
	{
		// X0 and lambda per layer of the material scan. Index 0: every volume
		// that is neither a calorimeter layer nor an iron gap (tracker, services,
		// supports); then the ECAL layers, the iron gap and the HCAL layers.
		Detector_analysis_var &det_ana_obj = Detector_analysis_var::GetInstance();
		const G4double int_l  = lvol->GetMaterial()->GetNuclearInterLength();
		const G4double rad_l  = lvol->GetMaterial()->GetRadlen();
		const G4double step_l = astep->GetStepLength();
		// The layer is looked up by name only for COCOA's own calorimeter
		// volumes; everything else (tracker, imported volumes) is index 0.
		int layer_index = 0;
		if (in_calo_cell)
		{
			const auto layer = m_geantino_layers.find(lvol->GetName());
			if (layer != m_geantino_layers.end())
				layer_index = layer->second;
		}
		else if (calo_role == VolumeRoles::Calorimeter::IronGap)
			layer_index = (int)geometry.number_of_pixels_ECAL.size() + 1;
		det_ana_obj.add_lengths(step_l/rad_l, step_l/int_l, layer_index);
	}

	//* Geantino end
	if (aTrack->GetTrackStatus() != fAlive && edep == 0.0)
		return;

	if ((int)trajectories.fAllTrajectoryInfo.size() == 0)
		return;
	// ----- assigning the trajectory to step ---- //
	// The family of the depositing track: the primary it descends from, or the
	// primary itself. (Looking up the parent instead dropped every deposit of a
	// primary's own steps, issue #7.)
	const int mTraj    = primary_idx;
	const bool foundTraj = mTraj >= 0;

	// ==================================================
	// Emulation of Energy Sampling : Use the user-defined
	// sampling fraction to randomly decide whether an energy
	// deposition is taken into account.
	// ==================================================
	// (Outside the calorimeter the deposit is not recorded; the draw below is
	// made for every step either way.)
	float samplingFraction = ( calo_role == VolumeRoles::Calorimeter::ECAL ? config_json_var.samplingFraction_ECAL : config_json_var.samplingFraction_HCAL );
	if ( gRandom->Uniform() > samplingFraction )
	    edep = 0.0;
	
	if (foundTraj && edep > 0.)
	{

	        int *Bin                = CellIndex( in_calo_cell ? volume_name.c_str() : "",
						     PreStepPoint.x(),
						     PreStepPoint.y(),
						     PreStepPoint.z() );

		G4double Charge = trajectories.fAllTrajectoryInfo.at(mTraj).fPDGCharge;
		G4double Etot(0), Ech(0.), Enu(0.); //, EHadCh(0.), EHadNu(0.), EEM(0.);
		if (Charge == 0)					//|| (abs(trajectories.fAllTrajectoryInfo[mTraj].fPDGCode)==11)
		{
			Enu = edep;
		}
		else
		{
			Ech = edep;
		}

		Particle_dep_in_cell conv_el_dep;
		Particle_dep_in_cell *conv_el = nullptr;
		const int iConvEl = trajectories.ConvLegOf( trackID );
		if ( iConvEl >= 0 ) {
		    conv_el = &conv_el_dep;
		    conv_el->PDG_ID = trajectories.fAllConvElectrons[iConvEl].fPDGCode;
		    conv_el->particle_pos_in_true_list = iConvEl;
		    conv_el->Energy = edep / samplingFraction;
		}
		
		
		bool stored = false;
		if ((*Bin >= 0 && *Bin < geometry.kNLayers))
		{
			if ((*(Bin + 1) >= 0 && *(Bin + 1) < geometry.number_of_pixels_flatten.at(*Bin)) && (*(Bin + 2) >= 0 && *(Bin + 2) < geometry.number_of_pixels_flatten.at(*Bin)))
			{
				stored = true;
				Etot = Ech + Enu;
				// runData->AddTotalEnergy(Ech, Enu);
				Particle_dep_in_cell ptrc;

				ptrc.Energy = Etot / samplingFraction;
				ptrc.PDG_ID = trajectories.fAllTrajectoryInfo.at(mTraj).fPDGCode;

				ptrc.particle_pos_in_true_list = mTraj;
				
				if (config_json_var.Use_high_granularity)
				{
					Cells_data &cells_data = Cells_data::GetHigh();
					cells_data.add_cell_info(*Bin, *(Bin + 1), *(Bin + 2), Ech / samplingFraction, Enu / samplingFraction, ptrc, conv_el);
				}
				else
				{
					Cells_data &cells_data = Cells_data::GetLow();
					cells_data.add_cell_info(*Bin, *(Bin + 1), *(Bin + 2), Ech / samplingFraction, Enu / samplingFraction, ptrc, conv_el);
				}
			}
			// runData->AddCaloCell(*Bin, *(Bin+1), *(Bin+2), Ech, Enu, ptrc);
		} // if(*Bin >= 0 && *(Bin+1) >= 0 && *(Bin+2) >= 0 )
		// A deposit in a calorimeter cell volume that maps to no cell is lost;
		// counted in RunInfo so that such a loss is visible (issue #103).
		if (in_calo_cell && !stored)
		{
			++limits.calo_deposits_outside_cells;
			limits.calo_deposits_outside_cells_mev += (Ech + Enu) / samplingFraction;
		}
	}	  // if(foundTraj && edep > 0.)
	G4ParticleDefinition *particleType = aTrack->GetDefinition();
	if ((particleType == G4MuonPlus::MuonPlusDefinition()) || (particleType == G4MuonMinus::MuonMinusDefinition()))
		return;

}


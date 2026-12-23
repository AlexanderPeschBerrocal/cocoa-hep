#ifndef __H02TRACKINGACTION_H__
#define __H02TRACKINGACTION_H__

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
//
/// \file runAndEvent/H02/src/TrackingAction.cc
/// \brief Implementation of the TrackingAction class
//
//
#include "OutputRunAction.hh"
// #include "TrackInformation.hh"
#include "TrackingAction.hh"

#include "G4TrackingManager.hh"
#include "G4Track.hh"
#include "G4Step.hh"
#include "G4StepPoint.hh"
#include "G4Trajectory.hh"
#include "G4RunManager.hh"
#include "G4String.hh"
// #include "DataStorage.hh"

#include "SteppingAction.hh"
//#include "FullTrajectoryInfo.hh"
#include "PrimaryGeneratorAction.hh"
#include "DetectorConstruction.hh"
using namespace std;


#include <cassert>

#include "G4DynamicParticle.hh"
#include "G4PrimaryParticle.hh"
#include "PrimaryParticleInformation.hh"
#include "Truth_record_data.hh"
#include "Track_profiler.hh"
#include "Track_limits.hh"
#include "Config_reader_var.hh"
#include "G4SystemOfUnits.hh"

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
TrackingAction::TrackingAction()
	: G4UserTrackingAction()
{
	;
}

void TrackingAction::PreUserTrackingAction(const G4Track*aTrack) 
{
	TrackProfiler::BeginTrack(aTrack);
	Full_trajectory_info_data &trajectories = Full_trajectory_info_data::GetInstance();
	Truth_record_data &truth = Truth_record_data::GetInstance();
	const G4int trackID = aTrack->GetTrackID();
	int primary = -1;
	int conv_leg = -1;
	if (aTrack->GetParentID() == 0)
	{
		const G4PrimaryParticle *primary_particle = aTrack->GetDynamicParticle()->GetPrimaryParticle();
	        FullTrajectoryInfo trjInfo;
		trjInfo.is_conversion_track = false;
		trjInfo.fParentID = primary_particle->GetTrackID();
		trjInfo.fTrackID = trackID;
		trjInfo.fPDGCharge = primary_particle->GetCharge();
		trjInfo.fPDGCode = aTrack->GetDefinition()->GetPDGEncoding();
		trjInfo.fMomentum = primary_particle->GetMomentum();
		trjInfo.fMomentumDir = primary_particle->GetMomentumDirection();
		trjInfo.fEnergy = primary_particle->GetTotalEnergy();
		trjInfo.fMass = primary_particle->GetMass();
		if (const auto *info = dynamic_cast<const PrimaryParticleInformation *>(primary_particle->GetUserInformation()))
			trjInfo.fGeneratorIdx = info->GetGeneratorIdx();

		trjInfo.fVertexPosition = aTrack->GetVertexPosition();
		trjInfo.fEndPosition = aTrack->GetPosition();
		trjInfo.fGlobalTime = aTrack->GetGlobalTime();
		
		trjInfo.caloExtrapolMaxEkin = 0.0;
		trjInfo.caloExtrapolEta     = trjInfo.fMomentum.getEta();
		trjInfo.caloExtrapolPhi     = GetPhi( trjInfo.fMomentum.x(),
						      trjInfo.fMomentum.y() );
		
		trjInfo.idExtrapolMaxEkin = trjInfo.caloExtrapolMaxEkin;
		trjInfo.idExtrapolEta     = trjInfo.caloExtrapolEta;
		trjInfo.idExtrapolPhi     = trjInfo.caloExtrapolPhi;

		primary = (int)trajectories.fAllTrajectoryInfo.size();
		truth.RegisterPrimary(trackID, primary);
		trajectories.fAllTrajectoryInfo.push_back(trjInfo);
	} // if(trj->GetParentID() == 0)
	else
	{
		// A secondary belongs to its parent's families. Primaries: the
		// families are disjoint. Conversion legs: families nest (a recorded
		// secondary conversion inside the shower of an earlier leg); a
		// particle belongs to the outermost recorded leg among its ancestors,
		// so that cell_conv_el_idx points to that leg (docs/output_schema.md,
		// conv_el_*). Nested legs keep only their own track and are never
		// chosen for a cell.
		primary  = trajectories.PrimaryOf(aTrack->GetParentID());
		conv_leg = trajectories.ConvLegOf(aTrack->GetParentID());
	}

	// Truth record (docs/output_schema.md). Returns the conv_el_* row if this
	// track is a leg of a recorded conversion.
	const int conv_el_row = truth.BeginTrack(aTrack);
	if (conv_el_row >= 0)
	{
		// Keep fAllConvElectrons aligned with conv_el_*: the cell attribution
		// (cell_conv_el_idx) and superclustering index this list.
		assert(conv_el_row == (int)trajectories.fAllConvElectrons.size());

		const Truth_outgoing &leg = truth.conv_el[conv_el_row];
		const Truth_vertex &vertex = truth.conv_vtx[leg.vtx_idx];

		FullTrajectoryInfo conv_el_tr;
		conv_el_tr.is_conversion_track = true;
		conv_el_tr.fPDGCharge = aTrack->GetDynamicParticle()->GetCharge();
		conv_el_tr.fMomentumDir = aTrack->GetDynamicParticle()->GetMomentumDirection();
		conv_el_tr.fEnergy = aTrack->GetDynamicParticle()->GetTotalEnergy();
		conv_el_tr.fMass = aTrack->GetDynamicParticle()->GetMass();
		conv_el_tr.fTrackID        = aTrack->GetTrackID();
		conv_el_tr.fParentID       = vertex.in.ancestor_idx;
		conv_el_tr.fPDGCode        = 22; //Choose to label conv. electron track as a photon //aTrack->GetDefinition()->GetPDGEncoding();
		conv_el_tr.fMomentum       = aTrack->GetMomentum();
		conv_el_tr.caloExtrapolMaxEkin = 0.0;
		conv_el_tr.caloExtrapolEta     = conv_el_tr.fMomentum.getEta();
		conv_el_tr.caloExtrapolPhi     = GetPhi( conv_el_tr.fMomentum.x(),conv_el_tr.fMomentum.y() );
		conv_el_tr.idExtrapolMaxEkin = conv_el_tr.caloExtrapolMaxEkin;
		conv_el_tr.idExtrapolEta     = conv_el_tr.caloExtrapolEta;
		conv_el_tr.idExtrapolPhi     = conv_el_tr.caloExtrapolPhi;
		conv_el_tr.fVertexPosition = aTrack->GetVertexPosition();
		conv_el_tr.fGlobalTime     = aTrack->GetGlobalTime();

		trajectories.fAllConvElectrons.push_back( conv_el_tr );
		// A leg nested in an outer recorded leg stays in the outer family.
		if (conv_leg < 0)
			conv_leg = conv_el_row;
	}
	trajectories.SetFamily(trackID, primary, conv_leg);

	// Kill_particles_entering_calorimeter: a track that starts in a calorimeter
	// cell (a primary with a production vertex there) enters nothing. It is
	// stopped before its first step, so that it neither interacts nor deposits
	// energy, and is counted separately (issue #222). Geantinos are exempt, as
	// from every calorimeter cut (issue #200).
	if (Config_reader_var::GetInstance().kill_particles_entering_calorimeter &&
	    aTrack->GetDefinition()->GetParticleType() != "geantino" &&
	    Truth_record_data::IsCalorimeterCell(aTrack->GetVolume()))
	{
		G4Track *track = fpTrackingManager->GetTrack();
		track->SetTrackStatus(fStopAndKill);
		Track_limits &limits = Track_limits::Get();
		++limits.calorimeter_start_kills;
		limits.calorimeter_start_kill_ekin += track->GetKineticEnergy() / MeV;
		TrackProfiler::Kill(track, "calorimeter_start");
		// Its point in the calorimeter is where it starts.
		if (aTrack->GetParentID() == 0 && primary >= 0)
		{
			const G4ThreeVector &position = aTrack->GetPosition();
			FullTrajectoryInfo &info = trajectories.fAllTrajectoryInfo[primary];
			info.caloExtrapolMaxEkin = track->GetKineticEnergy();
			info.caloExtrapolEta = position.getEta();
			info.caloExtrapolPhi = GetPhi(position.x(), position.y());
		}
	}
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
void TrackingAction::PostUserTrackingAction(const G4Track* aTrack)
{
	TrackProfiler::EndTrack(aTrack);
	if (!aTrack || aTrack->GetParentID() != 0)
		return;

	// End state of a Geant4 primary (particle_end_*, particle_x0_tracker, ...).
	Full_trajectory_info_data &trajectories = Full_trajectory_info_data::GetInstance();
	for (FullTrajectoryInfo &primary : trajectories.fAllTrajectoryInfo)
	{
		if (primary.fTrackID != aTrack->GetTrackID())
			continue;
		Truth_record_data::GetInstance().EndPrimaryTrack(aTrack, primary);
		break;
	}
}

#endif // __H02TRACKINGACTION_H__

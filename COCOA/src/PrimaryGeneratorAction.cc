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

#include "OutputRunAction.hh"
#include "G4Event.hh"
#include "G4ParticleGun.hh"
#include "HepMCG4Pythia8Interface.hh"
#include "HepMCG4AsciiReader.hh"
#include "PrimaryGeneratorAction.hh"
#include "PrimaryGeneratorMessenger.hh"
#include "G4GeneralParticleSource.hh"

// #include "DataStorage.hh"

#include "G4RunManager.hh"

#include "G4ParticleTable.hh"
#include "G4ParticleDefinition.hh"
#include "G4SystemOfUnits.hh"
#include "Randomize.hh"
#include "Config_reader_var.hh"

#include <filesystem>
#include <stdexcept>


PrimaryGeneratorAction::PrimaryGeneratorAction()
	: G4VUserPrimaryGeneratorAction()
{
	// default generator is particle gun.
	fCurrentGenerator = fParticleGun = new G4ParticleGun();
	//fCurrentGenerator= fParticleGun= new G4GeneralParticleSource();
	fCurrentGeneratorName = "particleGun";
	// fHepmcAscii = new HepMCG4AsciiReader();
	//#ifdef G4LIB_USE_PYTHIA
	fPythiaGen = new HepMCG4Pythia8Interface();
	fHepMCGen  = new HepMCG4AsciiReader();
	//#else
	//  fPythiaGen= 0;
	//#endif

	fParticleGun_ = new G4ParticleGun(1);

	fGentypeMap["particleGun"] = fParticleGun;
	fGentypeMap["hepmcAscii"]  = fHepMCGen;
	fGentypeMap["pythia8"]     = fPythiaGen;

	fMessenger = new PrimaryGeneratorMessenger(this);
}

void PrimaryGeneratorAction::SetGeantinoEtaRange(G4double eta_min, G4double eta_max)
{
	fGeantinoEtaMin = eta_min;
	fGeantinoEtaMax = eta_max;
}

void PrimaryGeneratorAction::SetGeantinoPhiRange(G4double phi_min, G4double phi_max)
{
	fGeantinoPhiMin = phi_min;
	fGeantinoPhiMax = phi_max;
}

PrimaryGeneratorAction::~PrimaryGeneratorAction()
{
	delete fMessenger;
	delete fParticleGun_;
}

void PrimaryGeneratorAction::CheckGeneratorForRunType() const
{
	// A material scan needs the geantino gun (fParticleGun_, which /gun/
	// commands do not reach): the scan columns are filled only by geantinos
	// shot along the drawn direction. A HepMC or Pythia event wrote zero
	// lengths at eta = phi = 0 (issue #157). Reported by main() as
	// "COCOA: fatal error", exit status 1.
	if (Config_reader_var::GetInstance().Type_of_running == "Detector_Geantino" &&
	    fCurrentGeneratorName != "particleGun")
		throw std::runtime_error("Type_of_running Detector_Geantino needs /generator/select particleGun "
		                         "(geantinos from the origin), not '" + fCurrentGeneratorName + "'");
}

std::string PrimaryGeneratorAction::HepMCEventsMD5(G4int n_events) const
{
	auto *reader = fCurrentGeneratorName == "hepmcAscii" ? dynamic_cast<HepMCG4AsciiReader *>(fHepMCGen) : nullptr;
	if (!reader)
		return "";
	const std::string md5 = reader->NextEventsMD5(n_events);
	// Reading a directory fails with its own error at the first event.
	if (md5.empty() && !std::filesystem::is_directory(reader->GetFileName().c_str()))
		G4cout << "COCOA: warning: the HepMC input " << reader->GetFileName() << " cannot be read twice (a pipe?); "
		       << "run_key identifies it by its name only, not by its events" << G4endl;
	return md5;
}

void PrimaryGeneratorAction::GeneratePrimaries(G4Event *anEvent)
{
	// auto runAction = (OutputRunAction *)G4RunManager::GetRunManager()->GetUserRunAction();
	// Also checked at the start of the run; the generator cannot change during it.
	CheckGeneratorForRunType();
	if (fCurrentGenerator)
	{
		//* particleGun
		if (fCurrentGeneratorName == "particleGun")
		{
			// Geantino material scan (issue #49): one geantino from the origin,
			// eta and phi uniform in the ranges set by /generator/geantino/eta
			// and /generator/geantino/phi. The direction actually used is
			// written as geantino_init_eta / geantino_init_phi.
			Detector_analysis_var &det_ana_obj = Detector_analysis_var::GetInstance();
			const G4double eta = fGeantinoEtaMin + (fGeantinoEtaMax - fGeantinoEtaMin) * G4UniformRand();
			const G4double phi = fGeantinoPhiMin + (fGeantinoPhiMax - fGeantinoPhiMin) * G4UniformRand();
			det_ana_obj.set_direction(eta, phi);

			if (!fParticleGun_->GetParticleDefinition())
				fParticleGun_->SetParticleDefinition(G4ParticleTable::GetParticleTable()->FindParticle("geantino"));
			fParticleGun_->SetParticlePosition(G4ThreeVector());
			fParticleGun_->SetParticleMomentumDirection(G4ThreeVector(cos(phi), sin(phi), sinh(eta)).unit());
			fParticleGun_->SetParticleEnergy(15 * GeV * cosh(eta)); // irrelevant for a geantino
			fParticleGun_->GeneratePrimaryVertex(anEvent);
		}
		//* particleGun end
		//* pythia8
		else if (fCurrentGeneratorName == "pythia8" or fCurrentGeneratorName == "hepmcAscii")
		{
			fGentypeMap[fCurrentGeneratorName]->GeneratePrimaryVertex(anEvent);
		}
		//* Pythia8 end
	}
	else
		G4Exception("PrimaryGeneratorAction::GeneratePrimaries",
					"InvalidSetup", FatalException,
					"Generator is not instanciated.");
}

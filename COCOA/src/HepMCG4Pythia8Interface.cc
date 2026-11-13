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
/// \file eventgenerator/HepMC/HepMCEx03/src/HepMCG4Pythia8Interface.cc
/// \brief Implementation of the HepMCG4PythiaInterface class for Pythia8
//

#ifdef G4LIB_USE_PYTHIA8
// ! Defenetly active when we use Pythia
#include "HepMCG4Pythia8Interface.hh"
#include "HepMCG4Pythia8Messenger.hh"
// #include "OutputRunAction.hh"
#include "HepMC/GenEvent.h"
#include "Randomize.hh"
#include <memory>
#include <stdexcept>
#include <cmath>
#include <iomanip>
// #include "Pythia8/Pythia.h"

using namespace Pythia8;
//using namespace std;

// ================================= //

bool MyUserHooks::canVetoProcessLevel()
{
	return true;
}

bool MyUserHooks::canModifySigma()
{
	return true;
}

double MyUserHooks::multiplySigmaBy(const Pythia8::SigmaProcess *sigmaProcessPtr, const Pythia8::PhaseSpace *phaseSpacePtr, bool /*inEvent*/)
{
	// All events should be 2 -> 2, but kill them if not.
	// if (sigmaProcessPtr->nFinal() != 2) return 0.;
	double weight = 0;
	double Hmass = sigmaProcessPtr->m(3);
	if (Hmass > 130 or Hmass < 120)
		weight = 1;
	else if (sqrt(phaseSpacePtr->sHat()) > 800)
		weight = 1;
	return weight;
}

bool MyUserHooks::doVetoProcessLevel(Pythia8::Event &process)
{
	bool pass = false;
	int numL = 0;
	for (int i = 0; i < process.size(); ++i)
	{
		if (process.at(i).status() > 22 && process.at(i).pT() > 1)
		{
			if (fabs(process.at(i).eta()) > 3.0)
				pass = true; //3.0
			if (fabs(process.at(process.at(i).mother1()).id()) == 24 && (fabs(process.at(i).id()) == 11 || fabs(process.at(i).id()) == 13))
				numL++;
			if (fabs(process.at(process.at(i).mother1()).id()) == 24 && fabs(process.at(i).id()) == 15)
				pass = true;
		}
	}
	if (numL != 1)
		pass = true;
	return pass;
}
MyUserHooks::MyUserHooks()
{
	slowJet = new Pythia8::SlowJet(-1, 0.7, 10., 5.);
	eff = 0;
	p = 0;
	f = 0;
}

MyUserHooks::~MyUserHooks()
{
	delete slowJet;
}

HepMCG4Pythia8Interface::HepMCG4Pythia8Interface() : verbose(0)
{
	messenger = new HepMCG4Pythia8Messenger(this);
}

HepMCG4Pythia8Interface::~HepMCG4Pythia8Interface()
{
	delete messenger;
}

void HepMCG4Pythia8Interface::CallPythiaReadString(G4String par)
{
	if (!pythia.readString(par))
		throw std::runtime_error("Invalid Pythia setting: " + std::string(par));
}

void HepMCG4Pythia8Interface::CallPythiaInit() //
{

// 	auto myUserHooks = make_shared<MyUserHooks>();
// 	pythia.setUserHooksPtr(myUserHooks);
	//MyUserHooks myUserHooks = MyUserHooks();
	//pythia.setUserHooksPtr(myUserHooks);
	if (!pythia.init())
		throw std::runtime_error("Pythia initialization failed");
}

void HepMCG4Pythia8Interface::CallPythiaStat()
{
	pythia.stat();
}

void HepMCG4Pythia8Interface::CallPythiaInit(int beam, int target, double ecm_gev)
{
	if (beam == 0 || target == 0 || !std::isfinite(ecm_gev) || ecm_gev <= 0.)
		throw std::runtime_error("Invalid Pythia init arguments: require nonzero beam PDGs and finite positive eCM");
	CallPythiaReadString("Beams:frameType = 1");
	CallPythiaReadString("Beams:idA = " + std::to_string(beam));
	CallPythiaReadString("Beams:idB = " + std::to_string(target));
	std::ostringstream energy;
	energy << "Beams:eCM = " << std::setprecision(17) << ecm_gev;
	CallPythiaReadString(energy.str());
	CallPythiaInit();
}

Pythia8::Event HepMCG4Pythia8Interface::GetPythiaObject()
{
	return sum_events;
}

void HepMCG4Pythia8Interface::SetRandomSeed(G4int iseed)
{
	CallPythiaReadString("Random:setSeed = on");
	ostringstream Seed;
	Seed << "Random:seed = " << iseed;
	CallPythiaReadString(Seed.str());
}

void HepMCG4Pythia8Interface::PrintRandomStatus(std::ostream &ostr) const //
{
	ostr << "RandomStatus: " << G4endl;
}
void HepMCG4Pythia8Interface::PrintRandomStatus() const //
{
	;
}

void HepMCG4Pythia8Interface::SetUserParameters()
{
	G4cout << "set user parameters of PYTHIA common." << G4endl
		   << "nothing to be done in default."
		   << G4endl;
}

HepMC::GenEvent *HepMCG4Pythia8Interface::GenerateHepMCEvent()
{
	//* Pile-up
	// double nPileupAvg = 2.5;
	// int nPileup = 0;//poisson(nPileupAvg, pythia.rndm);

	// HepMC::GenEvent* hepmcevt;
	// hepmcevt = new HepMC::GenEvent(HepMC::Units::MEV, HepMC::Units::MM);
	// //signall event
	// pythia.next();
	// sum_events = pythia.event;
	// ToHepMC.fill_next_event( pythia, hepmcevt,-1, false );
	// if(verbose>0)
	//    {./Sc
	//       hepmcevt-> print();
	//    }
	// //pile-up
	// for (int iPileup = 0; iPileup < nPileup; ++iPileup)
	// {
	//    pythia.next();
	//    sum_events += pythia.event;
	//    ToHepMC.fill_next_event( pythia, hepmcevt,-1, false );
	//    if(verbose>0)
	//    {
	//       hepmcevt-> print();
	//    }

	// }

	// return hepmcevt;
	//*  Pile-up end
	int id = messenger->GQparticle;
	if (id == 0)
		throw std::runtime_error("Pythia generation mode is not configured; set /generator/pythia8/QuarkGluon");
	if (id != 22122212 &&
	    (!std::isfinite(messenger->MinEnergy) || !std::isfinite(messenger->MaxEnergy) ||
	     !std::isfinite(messenger->MinEta) || !std::isfinite(messenger->MaxEta) ||
	     messenger->MinEnergy <= 0. || messenger->MaxEnergy < messenger->MinEnergy ||
	     messenger->MaxEta < messenger->MinEta))
		throw std::runtime_error("Invalid or incomplete Pythia single-particle ranges: require finite positive minEnergy <= maxEnergy and minEta <= maxEta");
	std::unique_ptr<HepMC::GenEvent> hepmcevt(
		new HepMC::GenEvent(HepMC::Units::MEV, HepMC::Units::MM));
	if (id == 22122212) //* pp colision
	{
		//pythia.init();
		if (!pythia.next())
			throw std::runtime_error("Pythia pp event generation failed; no HepMC conversion attempted");

		if (!ToHepMC.fill_next_event(pythia, hepmcevt.get()))
			throw std::runtime_error("Pythia-to-HepMC conversion failed");

		if (verbose > 1)
			hepmcevt->print();

		sum_events = pythia.event;
	}
	else //*  Parton or particle with colour singlet
	{
		Pythia8::Event &event = pythia.event;
		int count = 0;
		bool generated = false;
		do
		{
			CallPythiaReadString("ProcessLevel:all = off");
			CallPythiaReadString("HardQCD:all = on");
			CallPythiaReadString("Next:numberShowInfo = 0");
			CallPythiaReadString("Next:numberShowProcess = 0");
			CallPythiaReadString("Next:numberShowEvent = 0");
			SetRandomSeed(CLHEP::RandFlat::shootInt(900000000));
			CallPythiaInit();

			double minenergy = messenger->MinEnergy;
			double maxenergy = messenger->MaxEnergy;
			double mineta = messenger->MinEta;
			double maxeta = messenger->MaxEta;

			double ee = CLHEP::RandFlat::shoot(minenergy, maxenergy); //100;

			double eta = CLHEP::RandFlat::shoot(mineta, maxeta);

			double phi = CLHEP::RandFlat::shoot(0., 2 * M_PI);
			Pythia8::ParticleData &pdt = pythia.particleData;
			// Reset event record to allow for new event.
			event.reset();
			if (id == 21) //* Gluon
			{
				double pt = ee / cosh(eta);
				double pz = pt * sinh(eta);
				double px = pt * cos(phi);
				double py = pt * sin(phi);
				event.append(id, 23, 101, 102, px, py, pz, ee);
				event.append(id, 23, 102, 101, -px, -py, -pz, ee);
			}
			else if (id == 2) //*  Quark
			{
				double mass_0 = pdt.m0(id);
				double pp = Pythia8::sqrtpos(ee * ee - mass_0 * mass_0);
				double pt = pp / cosh(eta);
				double pz = pt * sinh(eta);
				double px = pt * cos(phi);
				double py = pt * sin(phi);
				event.append(id, 23, 101, 0, px, py, pz, ee, mass_0);
				event.append(-id, 23, 0, 101, -px, -py, -pz, ee, mass_0);
			}
			else if (id == 22 || id == 11 || id == 130 || id == 13 || id == 211) //* Photon, Electron, K0long, Muon, Charged Pion
			{
				fillParticle(id, ee, eta, phi, 23, event, pdt, false);
			}
			else //* Any particle with colour singlet
			{
				int sign = 0;
				if (CLHEP::RandFlat::shoot(0.0, 1.0) > 0.5) sign = 1;
				else sign = -1;
				eta = sign * eta;
				if (config_var.Type_of_running == "TopoClustering_debug" || config_var.Type_of_running == "Detector_Response")
				{
					fillParticle(211, ee, eta, phi, 24, event, pdt, false);
					fillParticle(111, ee, eta, phi + M_PI, 23, event, pdt, false);
				}
				else
				{
					fillParticle(id, ee, eta, phi, 2, event, pdt, false);
					// fillParticle(-id, ee, -eta, phi, 2, event, pdt, false);
				}
			}
			count += 1;
			generated = pythia.next();
		} while (!generated && count < 5);
		if (!generated)
		{
			throw std::runtime_error("Pythia single-particle event generation failed after 5 attempts");
		}
		else
		{
			if (!ToHepMC.fill_next_event(pythia, hepmcevt.get(), -1, false))
				throw std::runtime_error("Pythia-to-HepMC conversion failed");
			sum_events = event;
			if (verbose > 1)
			{
				hepmcevt->print();
			}
		}
	}
	return hepmcevt.release();
}

void HepMCG4Pythia8Interface::fillParticle(int pdgid, double ee, double eta_init, double phi_init, int status, Pythia8::Event &event, Pythia8::ParticleData &pdt, bool atRest)
{
	// Select particle mass; where relevant according to Breit-Wigner.
	double mm = pdt.m0(pdgid);
	double pp = Pythia8::sqrtpos(ee * ee - mm * mm);

	// Special case when particle is supposed to be at rest.
	if (atRest)
	{
		ee = mm;
		pp = 0.;
	}
	double pt = pp / cosh(eta_init);
	double pz = pt * sinh(eta_init);
	double px = pt * cos(phi_init);
	double py = pt * sin(phi_init);

	// Store the particle in the event record.
	event.append(pdgid, status, 0, 0, px, py, pz, ee, mm);
}

void HepMCG4Pythia8Interface::Print() const
{
	;
}

//* for pile-up
int HepMCG4Pythia8Interface::poisson(double nAvg, Pythia8::Rndm &rndm)
{

	// Set maximum to avoid overflow.
	const int NMAX = 100;

	// Random number.
	double rPoisson = rndm.flat() * exp(nAvg);

	// Initialize.
	double rSum = 0.;
	double rTerm = 1.;

	// Add to sum and check whether done.
	for (int i = 0; i < NMAX;)
	{
		rSum += rTerm;
		if (rSum > rPoisson)
			return i;

		// Evaluate next term.
		++i;
		rTerm *= nAvg / i;
	}
	return NMAX;
}

#endif

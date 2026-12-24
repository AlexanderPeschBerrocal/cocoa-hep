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
/// \file eventgenerator/HepMC/HepMCEx01/src/HepMCG4Interface.cc
/// \brief Implementation of the HepMCG4Interface class
//
//
// #include "OutputRunAction.hh"

#include "HepMCG4Interface.hh"
#include "PrimaryParticleInformation.hh"
#include "OutputRunAction.hh"

#include "G4RunManager.hh"
#include "G4LorentzVector.hh"
#include "G4Event.hh"
#include "G4ParticleDefinition.hh"
#include "G4ParticleTable.hh"
#include "G4PrimaryParticle.hh"
#include "G4PrimaryVertex.hh"
#include "G4TransportationManager.hh"
#include "G4PhysicalConstants.hh"
#include "G4SystemOfUnits.hh"

#include <map>
#include <memory>
#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {
bool HasSelectedAncestor(HepMC::GenParticle* particle,
                         const std::set<HepMC::GenParticle*>& selected)
{
	std::vector<HepMC::GenParticle*> pending{particle};
	std::set<HepMC::GenParticle*> visited{particle};
	while (!pending.empty()) {
		auto* current = pending.back();
		pending.pop_back();
		if (!current->production_vertex()) continue;
		for (auto it = current->production_vertex()->particles_begin(HepMC::parents);
		     it != current->production_vertex()->particles_end(HepMC::parents); ++it) {
			if (!visited.insert(*it).second) continue;
			if (selected.count(*it)) return true;
			pending.push_back(*it);
		}
	}
	return false;
}
}


HepMCG4Interface::HepMCG4Interface()
	: hepmcEvent(0)
{
	;
}

HepMCG4Interface::~HepMCG4Interface()
{
	delete hepmcEvent;
}


G4bool HepMCG4Interface::CheckVertexInsideWorld(const G4ThreeVector &pos) const
{
	G4Navigator *navigator = G4TransportationManager::GetTransportationManager()
								 ->GetNavigatorForTracking();

	G4VPhysicalVolume *world = navigator->GetWorldVolume();
	G4VSolid *solid = world->GetLogicalVolume()->GetSolid();
	EInside qinside = solid->Inside(pos);

	if (qinside != kInside)
		return false;
	else
		return true;
}

// Checks energy, momentum and generated mass of a particle against each other
// and returns the mass for Geant4, which takes the momentum and this mass.
// Throws if they do not agree. The check is for broken input: units, or mass or
// energy from another particle.
//
// Tolerance: Pythia's boosted four-vectors are consistent only to double
// rounding after many operations: in minimum bias about one particle in 10^5
// events misses sqrt(p^2 + m^2) by a relative 1e-8 (a 570 MeV pi+ by 5e-6 MeV).
// Pythia itself warns only above 1e-6 (Check:epTolWarn). Very soft particles may
// miss it by 1e-9 MeV, but never by more than 0.1 % (issue #224).
static double CheckedMass(const HepMC::GenParticle &particle)
{
	const HepMC::FourVector &mom = particle.momentum();
	const double energy = mom.e();
	const double momentum = std::hypot(std::hypot(mom.px(), mom.py()), mom.pz());
	double mass = particle.generated_mass();
	const auto fail = [&](const std::string &reason) {
		throw std::runtime_error("Inconsistent HepMC energy/momentum/generated mass for particle " +
		                         std::to_string(particle.barcode()) + reason);
	};
	if (!std::isfinite(momentum) || !std::isfinite(mass) || !std::isfinite(energy) || energy < 0.)
		fail("");
	const auto tolerance = [](double expected) {
		return std::max(1.e-6 * expected, std::min(1.e-3 * expected, 1.e-9));
	};
	// Relative energy difference that is certainly not Pythia's rounding.
	constexpr double resolution = 3.e-8;
	// HepMC derives a mass that was never set from the four-momentum, with a
	// negative sign if E < p: m = -sqrt(p^2 - E^2). For a massless particle the
	// sign is random rounding, and the mass is 0 if it changes the energy by
	// less than the tolerance (issue #349). If the change is large enough to be
	// resolved, E must also be the energy this mass stands for, sqrt(p^2 - m^2):
	// E = p does not make a photon of -100 MeV.
	if (mass < 0.)
	{
		const double shift = std::hypot(momentum, mass) - momentum;
		if (shift > tolerance(momentum) ||
		    (shift > resolution * momentum &&
		     std::abs(energy - std::sqrt((momentum - mass) * (momentum + mass))) > resolution * momentum))
			fail(": negative mass " + std::to_string(mass) + " MeV");
		mass = 0.;
	}
	const double expected = std::hypot(momentum, mass);
	if (!std::isfinite(expected) || std::abs(energy - expected) > tolerance(expected))
		fail("");
	// At a high boost the energy hardly depends on the mass, and a wrong mass
	// passes the tolerance. Reject it if the energy rules it out beyond Pythia's
	// rounding, but fits the nominal mass of the species. A mass that agrees
	// with the energy is kept, whatever the species (off-shell or massless
	// particles). Where the energy no longer resolves the two masses the
	// generated one is used; Geant4 warns (part0005) about large differences.
	if (std::abs(energy - expected) > resolution * expected)
	{
		const G4ParticleDefinition *species = G4ParticleTable::GetParticleTable()->FindParticle(particle.pdg_id());
		if (species)
		{
			const double nominal = species->GetPDGMass() / MeV;
			if (std::abs(mass - nominal) > 0.01 * nominal &&
			    std::abs(energy - std::hypot(momentum, nominal)) <= resolution * expected)
				fail(": generated mass " + std::to_string(mass) + " MeV, but the energy fits the mass of " +
				     species->GetParticleName() + ", " + std::to_string(nominal) + " MeV");
		}
	}
	return mass;
}

void HepMCG4Interface::HepMC2G4(HepMC::GenEvent *hepmcevt,
								G4Event *g4event)
{
	// COCOA's cuts, ancestry radius and truth branches use MeV and mm.
	// Convert the event itself so the retained HepMC particle pointers used by
	// TruthRecordGraph see the same units as the Geant4 primaries. HepMC also
	// converts the vertex's fourth coordinate (ct), which becomes time below.
	hepmcevt->use_units(HepMC::Units::MEV, HepMC::Units::MM);
	TruthRecordGraph::validate_event(*hepmcevt);
	m_truthrecordgraph.SetGeneratorEvent(*hepmcevt);
	// Validate the complete record before cuts or ancestry traversal. A bad
	// time must not enter Geant4, and invalid coordinates must not be silently
	// discarded by world/production-radius checks (including ancestor vertices).
	for (auto it = hepmcevt->vertices_begin(); it != hepmcevt->vertices_end(); ++it) {
		const auto& position = (*it)->position();
		if (!std::isfinite(position.x()) || !std::isfinite(position.y()) ||
		    !std::isfinite(position.z()) || !std::isfinite(position.t()))
			throw std::runtime_error("Nonfinite HepMC vertex position/time for vertex " +
			                         std::to_string((*it)->barcode()));
	}

	double eta_primary = 0.;
	double phi_primary = 0.;
	if (config_json_var.fiducial_cuts.dR_cut > 0) {
		// Choose the leading-pT hard-process particle independently of vertex
		// traversal. A particle-barcode tie break also makes equal-pT choices
		// independent of vertex ordering. Keep the existing status 21--29 family.
		const HepMC::GenParticle* reference = nullptr;
		for (auto it = hepmcevt->particles_begin(); it != hepmcevt->particles_end(); ++it) {
			const auto* candidate = *it;
			const auto& momentum = candidate->momentum();
			if (candidate->status() <= 20 || candidate->status() >= 30 ||
			    !std::isfinite(momentum.perp()) || !std::isfinite(momentum.eta()) ||
			    !std::isfinite(momentum.phi())) continue;
			if (!reference || momentum.perp() > reference->momentum().perp() ||
			    (momentum.perp() == reference->momentum().perp() &&
			     candidate->barcode() < reference->barcode())) reference = candidate;
		}
		if (!reference)
			throw std::runtime_error("HepMC angular cut requires a finite status-21--29 reference particle");
		eta_primary = reference->momentum().eta();
		phi_primary = reference->momentum().phi();
	}
	std::set<HepMC::GenParticle*> selected_particles;
	std::map<const HepMC::GenVertex*, size_t> vertex_indices;
	std::vector<std::pair<const HepMC::GenVertex*,
	                      std::vector<HepMC::GenParticle*>>> selected_vertices;

	//* loop for vertex
	for (HepMC::GenEvent::vertex_const_iterator vitr = hepmcevt->vertices_begin();
		vitr != hepmcevt->vertices_end(); ++vitr)
	{

		//* is vertex real ?
		G4bool qvtx = false;
		for (HepMC::GenVertex::particle_iterator
				pitr = (*vitr)->particles_begin(HepMC::children);
				pitr != (*vitr)->particles_end(HepMC::children); ++pitr)
		{
			if (!(*pitr)->end_vertex() && (*pitr)->status() == 1)
			{
				qvtx = true;
				break;
			}
		}
		if (!qvtx)
		{
            continue;
        }

		for (HepMC::GenVertex::particle_iterator
				vpitr = (*vitr)->particles_begin(HepMC::children);
				vpitr != (*vitr)->particles_end(HepMC::children); ++vpitr)
		{

			if ((*vpitr)->status() != 1)
				continue;
			// The eta cut defines the acceptance. Inside it, count the
			// generator final-state particles and those removed by the
			// remaining fiducial cuts (gen_* branches, issue #47). Neutrinos
			// are never simulated and are not counted; the selection itself is
			// unchanged: a neutrino that passes the cuts still starts the ancestor
			// of a late decay below, e.g. the K+ of K+ -> mu+ nu.
			if (fabs((*vpitr)->momentum().eta()) > config_json_var.fiducial_cuts.eta_max)
			{
				continue;
			}
			const int abs_pdg = std::abs((*vpitr)->pdg_id());
			const bool counted = abs_pdg != 12 && abs_pdg != 14 && abs_pdg != 16;
			const double energy = (*vpitr)->momentum().e();
			if (counted)
			{
				// Also particles that the cuts remove enter the sums (issue #218).
				CheckedMass(**vpitr);
				m_truthrecordgraph.CountGenerated(energy);
			}
			if ((*vpitr)->momentum().perp() < 1000.*config_json_var.fiducial_cuts.pt_min)
			{
				if (counted) m_truthrecordgraph.CountDropped(energy);
				continue;
			}
			if ((*vpitr)->momentum().e() < 1000.*config_json_var.fiducial_cuts.e_min)
			{
				if (counted) m_truthrecordgraph.CountDropped(energy);
				continue;
			}

			// Cut away everything separated from the primary eta,phi by more than dR (used for single-jet data)
			if(config_json_var.fiducial_cuts.dR_cut > 0)
			{
				// Double precision, like dR_cut: a float dR just below or at the cut
				// can round to above it (issue #223). acos(cos(dphi)) is 0 below ~1e-8.
				const double deta = (*vpitr)->momentum().eta() - eta_primary;
				const double dphi = std::remainder((*vpitr)->momentum().phi() - phi_primary, twopi);
				if(std::hypot(deta, dphi) > config_json_var.fiducial_cuts.dR_cut)
				{
					if (counted) m_truthrecordgraph.CountDropped(energy);
					continue;
				}
			}

			// A particle produced outside the tracker region (r or |z|) is
			// replaced by its ancestors produced inside it, on every parent
			// branch (issue #48); otherwise it is selected itself.
			// Particles that Geant4 does not know are replaced by their decay
			// products; a final-state particle has none, and would be missing
			// from the output without a message (issue #61). An invisible one,
			// e.g. a neutralino, leaves no signal: it is skipped and counted.
			const HepMC::GenParticle *unknown = nullptr;
			const std::vector<HepMC::GenParticle *> ancestors = m_truthrecordgraph.simulated_ancestors(*vpitr, &unknown);
			if (unknown && TruthRecordGraph::is_invisible(unknown->pdg_id()))
			{
				if (m_truthrecordgraph.run_summary.invisible_species.insert(unknown->pdg_id()).second)
					G4cout << "COCOA: warning: final-state particles with PDG ID " << unknown->pdg_id()
					       << " are invisible and not simulated; they are counted in gen_n_lost" << G4endl;
				// In the truth graph, like a neutrino.
				const HepMC::FourVector& pos = (*vpitr)->production_vertex()->position();
				if (config_json_var.Save_truth_particle_graph &&
				    CheckVertexInsideWorld(G4ThreeVector(pos.x(), pos.y(), pos.z()) * mm))
				{
					m_truthrecordgraph.add_to_vector(*vpitr, m_truthrecordgraph.m_interesting_particles);
					m_truthrecordgraph.add_all_moving_parents(*vpitr, m_truthrecordgraph.m_interesting_particles);
				}
			}
			else if (unknown)
				throw std::runtime_error("HepMC event " + std::to_string(hepmcevt->event_number()) +
				                         ": final-state particle " + std::to_string(unknown->barcode()) +
				                         " passes the fiducial cuts, but Geant4 cannot transport its species (PDG ID " +
				                         std::to_string(unknown->pdg_id()) + ")");

			// Without any start (e.g. a particle from outside the tracker
			// region without parents) it is skipped and counted (gen_n_lost).
			bool started = false;
			for (HepMC::GenParticle *pptr : ancestors)
			{
				// The selected ancestor can start inside the world even when its
				// descendant's decay vertex is outside. Check the selected origin.
				const HepMC::GenVertex* production_vertex = pptr->production_vertex();
				const HepMC::FourVector& pos = production_vertex->position();
				if (!CheckVertexInsideWorld(G4ThreeVector(pos.x(), pos.y(), pos.z()) * mm))
					continue;

				if (config_json_var.Save_truth_particle_graph)
				{
					m_truthrecordgraph.add_to_vector(pptr, m_truthrecordgraph.m_interesting_particles);
					m_truthrecordgraph.add_all_moving_parents(pptr, m_truthrecordgraph.m_interesting_particles);
				}

				G4int pdgcode = (pptr)->pdg_id();
				// skip neutrinos
				if (abs(pdgcode) == 12 || abs(pdgcode) == 14 || abs(pdgcode) == 16)
				{
					continue;
				}
				started = true;

				// Deduplicate over the whole event: separate descendant vertices can
				// select the same ancestor. Group by the selected production vertex.
				if (!selected_particles.insert(pptr).second)
					continue;
				auto inserted = vertex_indices.emplace(production_vertex, selected_vertices.size());
				if (inserted.second)
					selected_vertices.push_back({production_vertex, {}});
				selected_vertices[inserted.first->second].second.push_back(pptr);
			}
			if (!started && counted)
				m_truthrecordgraph.CountLost(energy);
		}
	}

	m_truthrecordgraph.SumGeneratedEnergies();

	for (const auto& selection : selected_vertices)
	{
		std::vector<HepMC::GenParticle*> retained;
		for (auto* particle : selection.second)
			if (!HasSelectedAncestor(particle, selected_particles)) retained.push_back(particle);
		// Geant4 will transport/decay the selected ancestor. Emitting its
		// generator descendants too would simulate that branch twice.
		if (retained.empty()) continue;
		const HepMC::FourVector& pos = selection.first->position();
		std::unique_ptr<G4PrimaryVertex> g4vtx(new G4PrimaryVertex(
			pos.x() * mm, pos.y() * mm, pos.z() * mm, pos.t() * mm / c_light));
		for (HepMC::GenParticle* pptr : retained)
		{
			HepMC::FourVector mom = pptr->momentum();
			int pdgcode = pptr->pdg_id();
			const double mass = CheckedMass(*pptr);
			// Set the dynamical mass before momentum; the momentum setter then
			// calculates kinetic energy using the generator mass, not the PDG mass.
			G4PrimaryParticle *g4prim = new G4PrimaryParticle(pdgcode);
			g4prim->SetMass(mass * MeV);
			g4prim->SetMomentum(mom.px() * MeV, mom.py() * MeV, mom.pz() * MeV);
			// Explicit link from the Geant4 primary to its row in m_final_state_particles.
			g4prim->SetUserInformation(new PrimaryParticleInformation(m_truthrecordgraph.m_final_state_particles.size()));
			g4vtx->SetPrimary(g4prim);
			// Keep truth indices in the same order as the emitted vertices and
			// their primary lists, including ancestors grouped from several decays.
			m_truthrecordgraph.m_final_state_particles.push_back(pptr);
		}

		g4event->AddPrimaryVertex(g4vtx.release());
	}
	// Without Save_truth_particle_graph the node_* branches stay empty and
	// particle_truth_node_idx is -1 (issue #57).
	if (config_json_var.Save_truth_particle_graph)
		m_truthrecordgraph.fill_truth_graph();
}

HepMC::GenEvent *HepMCG4Interface::GenerateHepMCEvent()
{
	HepMC::GenEvent *aevent = new HepMC::GenEvent();
	return aevent;
}

void HepMCG4Interface::GeneratePrimaryVertex(G4Event *anEvent)
{
	// delete previous event object
	delete hepmcEvent;
	hepmcEvent = nullptr;

	// generate next event
	hepmcEvent = GenerateHepMCEvent();
	if (!hepmcEvent)
	{

		G4RunManager::GetRunManager()->AbortRun();
		return;
	}
	HepMC2G4(hepmcEvent, anEvent);
}

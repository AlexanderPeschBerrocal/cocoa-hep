#include "TruthRecordGraph.hh"
#include "OutputRunAction.hh"

#include "G4DecayTable.hh"
#include "G4IonTable.hh"
#include "G4ParticleDefinition.hh"
#include "G4ParticleTable.hh"
#include "G4ios.hh"

#include <algorithm>
#include <cmath>
#include <unordered_map>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>

namespace {
// Protect public helpers even when called outside the event-conversion path.
// The active path, rather than all visited particles, distinguishes a cycle
// from a shared ancestor in an otherwise valid DAG.
class AncestryGuard {
    std::set<const HepMC::GenParticle*>& active;
    const HepMC::GenParticle* particle;
public:
    AncestryGuard(std::set<const HepMC::GenParticle*>& path,
                  const HepMC::GenParticle* current) : active(path), particle(current)
    {
        if (active.count(particle))
            throw std::runtime_error("Cyclic HepMC ancestry detected");
        if (active.size() >= TruthRecordGraph::max_ancestry_depth)
            throw std::runtime_error("HepMC ancestry exceeds maximum depth of 256 particles");
        active.insert(particle);
    }
    ~AncestryGuard() { active.erase(particle); }
};

// Geant4 creates the definition of a nucleus heavier than the alpha when it is
// first needed. Until then FindParticle() does not find it, so ask the ion table,
// which creates it; otherwise the result would depend on the events before.
const G4ParticleDefinition* Definition(const HepMC::GenParticle* particle)
{
    const int pdg = particle->pdg_id();
    G4ParticleTable* table = G4ParticleTable::GetParticleTable();
    const G4ParticleDefinition* definition = table->FindParticle(pdg);
    // PDG ID 10LZZZAAAI. Geant4 would also create a nucleus with Z > A.
    const int Z = pdg / 10000 % 1000, A = pdg / 10 % 1000;
    if (definition || pdg / 100000000 != 10 || Z < 1 || Z > A)
        return definition;
    G4IonTable::GetIonTable()->GetIon(pdg);
    // Looked up again by PDG ID, as G4PrimaryParticle does: Geant4 has the
    // proton only as 2212, not as the nucleus 1000010010.
    return table->FindParticle(pdg);
}

// Geant4 makes a track of a primary only if it has a definition that is not
// short-lived without decay channels (G4PrimaryTransformer::IsGoodForTrack).
// It drops the others without a message (issue #61).
bool CanStart(const HepMC::GenParticle* particle)
{
    const G4ParticleDefinition* definition = Definition(particle);
    return definition && (!definition->IsShortLived() || definition->GetDecayTable());
}

// For an intermediate decay product of an unknown particle: Geant4 can also
// transport and decay it in place of the generator. Otherwise (resonances, or
// heavy hadrons without decay channels in Geant4) its own products are started.
bool CanReplace(const HepMC::GenParticle* particle)
{
    const G4ParticleDefinition* definition = Definition(particle);
    return definition && !definition->IsShortLived() && (definition->GetPDGStable() || definition->GetDecayTable());
}
}

void TruthRecordGraph::validate_event(const HepMC::GenEvent& event)
{
    // Kahn's topological traversal is iterative, including for malformed or
    // very deep records. Track longest-path depth across merged DAG branches.
    std::map<const HepMC::GenParticle*, std::size_t> incoming, depth;
    for (auto it = event.particles_begin(); it != event.particles_end(); ++it) {
        incoming[*it] = 0;
        depth[*it] = 1;
    }
    for (const auto& item : incoming) {
        auto* vertex = item.first->end_vertex();
        if (!vertex) continue;
        for (auto child = vertex->particles_begin(HepMC::children);
             child != vertex->particles_end(HepMC::children); ++child) {
            auto found = incoming.find(*child);
            if (found == incoming.end())
                throw std::runtime_error("HepMC ancestry references a particle outside its event");
            ++found->second;
        }
    }
    std::vector<const HepMC::GenParticle*> ready;
    for (const auto& item : incoming)
        if (item.second == 0) ready.push_back(item.first);
    std::size_t processed = 0;
    while (!ready.empty()) {
        const auto* parent = ready.back();
        ready.pop_back();
        ++processed;
        auto* vertex = parent->end_vertex();
        if (!vertex) continue;
        for (auto child = vertex->particles_begin(HepMC::children);
             child != vertex->particles_end(HepMC::children); ++child) {
            depth[*child] = std::max(depth[*child], depth[parent] + 1);
            if (depth[*child] > max_ancestry_depth)
                throw std::runtime_error("HepMC ancestry exceeds maximum depth of 256 particles");
            if (--incoming.at(*child) == 0) ready.push_back(*child);
        }
    }
    if (processed != incoming.size())
        throw std::runtime_error("Cyclic HepMC ancestry detected");
}

void TruthRecordGraph::clear()
{
	m_interesting_particles.clear();
	m_final_state_particles.clear();
	node_idx.clear();
	node_pdg_id.clear();
	node_phi.clear();
	node_eta.clear();
	node_pt.clear();
	node_m.clear();
	node_isfinal.clear();
	node_is_root.clear();
	node_prodx.clear();
	node_prody.clear();
	node_prodz.clear();
	final_idx.clear();
	node_decx.clear();
	node_decy.clear();
	node_decz.clear();
	edge_start.clear();
	edge_end.clear();
	gen_n_final = gen_n_dropped = gen_n_lost = 0;
	gen_event_number = -1;
	gen_weights.clear();
	gen_cross_section = gen_cross_section_error = std::numeric_limits<double>::quiet_NaN();
	m_final_energies.clear();
	m_dropped_energies.clear();
	m_lost_energies.clear();
	gen_e_final = gen_e_dropped = gen_e_lost = 0;
}

void TruthRecordGraph::SetGeneratorEvent(const HepMC::GenEvent &event)
{
	gen_event_number = event.event_number();
	gen_weights = event.weights().weights();
	const HepMC::GenCrossSection *cross_section = event.cross_section();
	if (cross_section && cross_section->is_set())
	{
		gen_cross_section = cross_section->cross_section();
		gen_cross_section_error = cross_section->cross_section_error();
	}
	const std::vector<std::string> names = event.weights().weight_names();
	if (!run_summary.has_weight_names)
	{
		run_summary.has_weight_names = true;
		run_summary.weight_names = names;
	}
	else if (names != run_summary.weight_names)
	{
		const auto list = [](const std::vector<std::string> &values) {
			std::string text;
			for (const std::string &value : values)
				text += (text.empty() ? "'" : ", '") + value + "'";
			return std::to_string(values.size()) + " weights" + (text.empty() ? "" : " (" + text + ")");
		};
		throw std::runtime_error("HepMC event " + std::to_string(gen_event_number) + " has " + list(names) +
		                         ", but the first event of the run has " + list(run_summary.weight_names) +
		                         ": the weight names are written once per run (RunInfo.gen_weight_names)");
	}
}

void TruthRecordGraph::SumGeneratedEnergies()
{
	const auto sum = [](std::vector<double> &energies) {
		std::sort(energies.begin(), energies.end());
		return std::accumulate(energies.begin(), energies.end(), 0.);
	};
	const double e_final = sum(m_final_energies);
	// The dropped and lost particles are subsets, so their sums are not larger.
	const double e_dropped = sum(m_dropped_energies);
	const double e_lost = sum(m_lost_energies);
	if (e_final > std::numeric_limits<float>::max())
		throw std::runtime_error("HepMC energy sum (gen_e_final) out of range: " + std::to_string(gen_n_final) +
		                         " particles");
	gen_e_final = static_cast<float>(e_final);
	gen_e_dropped = static_cast<float>(e_dropped);
	gen_e_lost = static_cast<float>(e_lost);
	run_summary.n_lost += gen_n_lost;
	run_summary.e_lost += e_lost;
}

bool TruthRecordGraph::is_invisible(int pdgid)
{
	// Graviton, dark matter (spin 0, 1/2, 1), sneutrinos, lightest neutralino,
	// gravitino and heavy right-handed neutrinos.
	static const std::set<int> species = {39, 51, 52, 53, 1000012, 1000014, 1000016, 1000022, 1000039,
	                                      9900012, 9900014, 9900016};
	return species.count(std::abs(pdgid)) > 0;
}

bool TruthRecordGraph::isCharmHadron(int pdgid)
{
	std::vector<int>::iterator it = std::find(CharmHadrons.begin(), CharmHadrons.end(), fabs(pdgid));
	if (it != CharmHadrons.end())
	{
		return true;
	}
	return false;
}

bool TruthRecordGraph::isBottomHadron(int pdgid)
{
	std::vector<int>::iterator it = std::find(BottomHadrons.begin(), BottomHadrons.end(), fabs(pdgid));
	if (it != BottomHadrons.end())
	{
		return true;
	}
	return false;
}

void TruthRecordGraph::add_to_vector(HepMC::GenParticle *to_add, std::vector<HepMC::GenParticle *> &add_to)
{
	std::vector<HepMC::GenParticle *>::iterator it = std::find(add_to.begin(), add_to.end(), to_add);
	if (it == add_to.end())
	{
		add_to.push_back(to_add);
	}
}

bool TruthRecordGraph::is_beam(const HepMC::GenParticle *particle)
{
	// Incoming beam particles: HepMC status 4, or a particle without parents.
	// With Beams:allowVertexSpread Pythia gives the beams a production vertex
	// at the smeared collision point, so "no production vertex" alone does not
	// identify them (issue #57).
	if (!particle)
		return false;
	if (particle->status() == 4)
		return true;
	const HepMC::GenVertex *vertex = particle->production_vertex();
	return !vertex || vertex->particles_in_size() == 0;
}

bool TruthRecordGraph::is_parent_same(HepMC::GenParticle *particle)
{

	if (!(particle->production_vertex()))
	{
		return false;
	}

	int pdgid = particle->pdg_id();

	for (HepMC::GenVertex::particle_iterator
			 parent = particle->production_vertex()->particles_begin(HepMC::parents);
		 parent != particle->production_vertex()->particles_end(HepMC::parents); ++parent)
	{

		int parent_pdgid = (*parent)->pdg_id();
		if (parent_pdgid == pdgid)
		{
			return true;
		}
	}
	return false;
}

bool TruthRecordGraph::produced_inside(const HepMC::GenParticle *particle) const
{
	// An unknown production point must never be treated as the origin.
	if (!particle || !particle->production_vertex())
		return false;
	const HepMC::FourVector &position = particle->production_vertex()->position();
	// Inclusive boundaries. The radius is compared as before (float), so a
	// vertex exactly at r_inn_calo stays inside.
	const float r = TMath::Sqrt(position.x() * position.x() + position.y() * position.y());
	return r <= m_max_radius && std::abs(position.z()) <= m_max_abs_z;
}

bool TruthRecordGraph::collect_ancestors(HepMC::GenParticle *particle,
                                         std::vector<HepMC::GenParticle *> &found,
                                         std::map<const HepMC::GenParticle *, bool> &visited)
{
	static thread_local std::set<const HepMC::GenParticle*> active;
	AncestryGuard guard(active, particle);

	bool replace = false;
	for (HepMC::GenVertex::particle_iterator
			 parent = particle->production_vertex()->particles_begin(HepMC::parents);
		 parent != particle->production_vertex()->particles_end(HepMC::parents); ++parent)
	{
		// A parent reached before on another path was handled there; one on
		// the active path is a cycle, which the guard reports.
		const auto known = visited.find(*parent);
		if (known != visited.end() && !active.count(*parent))
		{
			replace = replace || known->second;
			continue;
		}
		bool replace_parent = false;
		// Incoming beam particles (status 4, with or without a production
		// vertex) cannot supply a Geant4 origin; neither can a particle
		// without a production vertex. A parentless particle with a
		// production vertex in a hand-written event can.
		if (!(*parent)->production_vertex() || (*parent)->status() == 4)
			;
		else if (produced_inside(*parent))
		{
			if (CanStart(*parent))
				add_to_vector(*parent, found);
			else
			{
				replace_parent = true;
				if (run_summary.replaced_species.insert((*parent)->pdg_id()).second)
					G4cout << "COCOA: warning: Geant4 cannot transport generator particles with PDG ID "
					       << (*parent)->pdg_id() << "; their decay products are started instead" << G4endl;
			}
		}
		else
		{
			// Every parent branch is followed: a late vertex with several
			// parents keeps all of them, not only the first (issue #48).
			replace_parent = collect_ancestors(*parent, found, visited);
			if (replace_parent && CanReplace(*parent))
			{
				add_to_vector(*parent, found);
				replace_parent = false;
			}
		}
		visited[*parent] = replace_parent;
		replace = replace || replace_parent;
	}
	return replace;
}

std::vector<HepMC::GenParticle *> TruthRecordGraph::simulated_ancestors(HepMC::GenParticle *particle,
                                                                       const HepMC::GenParticle **unknown)
{
	if (unknown)
		*unknown = nullptr;
	if (!particle || !particle->production_vertex())
		return {};
	std::vector<HepMC::GenParticle *> found;
	bool start_itself = produced_inside(particle);
	if (!start_itself)
	{
		std::map<const HepMC::GenParticle *, bool> visited;
		start_itself = collect_ancestors(particle, found, visited);
	}
	if (start_itself)
	{
		if (CanStart(particle))
			add_to_vector(particle, found);
		else if (found.empty() && unknown)
			*unknown = particle;
	}
	return found;
}

float TruthRecordGraph::prod_radius(HepMC::GenParticle *particle)
{
	// An unknown production point must never be treated as the origin.
	if (!particle || !particle->production_vertex())
		return std::numeric_limits<float>::infinity();
	HepMC::FourVector pos_start = (particle)->production_vertex()->position();
	float r = TMath::Sqrt(pos_start.x() * pos_start.x() + pos_start.y() * pos_start.y());
	return r;
}

void TruthRecordGraph::add_all_moving_parents(HepMC::GenParticle *to_add, std::vector<HepMC::GenParticle *> &add_to)
{
	std::set<const HepMC::GenParticle *> visited;
	add_all_moving_parents(to_add, add_to, visited);
}

void TruthRecordGraph::add_all_moving_parents(HepMC::GenParticle *to_add, std::vector<HepMC::GenParticle *> &add_to,
                                              std::set<const HepMC::GenParticle *> &visited)
{
	if (!to_add) return;
	static thread_local std::set<const HepMC::GenParticle*> active;
	AncestryGuard guard(active, to_add);

	if (!(to_add->production_vertex()))
	{
		return;
	}

	for (HepMC::GenVertex::particle_iterator parent = to_add->production_vertex()->particles_begin(HepMC::parents);
		 parent != to_add->production_vertex()->particles_end(HepMC::parents);
		 ++parent)
	{
		// Whether a parent is added depends on the parent only, so a parent
		// reached before on another path has been handled completely,
		// including its ancestors. One on the active path is a cycle.
		if (!visited.insert(*parent).second && !active.count(*parent))
			continue;

		int parent_pdgid = (*parent)->pdg_id();
		bool is_charm = isCharmHadron(parent_pdgid);
		bool is_b = isBottomHadron(parent_pdgid);

		bool is_top = abs(parent_pdgid) == 6;
		// bool is_up = abs(parent_pdgid)==2;
		bool is_W = abs(parent_pdgid) == 24;
		// bool is_gluon = abs(parent_pdgid)==21;
		/* Has child correct PDG code? */
		if (is_charm || is_b)
		{
			add_to_vector(*parent, add_to);
		}

		if (is_top || is_W)
		{
			if (!is_parent_same(*parent))
			{
				add_to_vector(*parent, add_to);
			}
		}

		// Beams are the roots of the graph, also when the beam spot gives them
		// a production vertex. The traversal stops there: generator history
		// upstream of a beam (e.g. status-2 records attached to its production
		// vertex) is not part of the graph, and a beam gets no incoming edge
		// (issue #197).
		if (is_beam(*parent))
		{
			add_to_vector(*parent, add_to);
			continue;
		}

		if (((*parent)->end_vertex()) && ((*parent)->production_vertex()))
		{
			HepMC::FourVector pos_start = (*parent)->production_vertex()->position();
			HepMC::FourVector pos_end = (*parent)->end_vertex()->position();
			TVector3 pos_start_vec(pos_start.x(), pos_start.y(), pos_start.z());
			TVector3 pos_end_vec(pos_end.x(), pos_end.y(), pos_end.z());

			float flight_distance = (pos_start_vec - pos_end_vec).Mag();
			if (flight_distance > 0.000001)
			{
				add_to_vector(*parent, add_to);
			}
		}

		add_all_moving_parents(*parent, add_to, visited);
	}
}

bool TruthRecordGraph::is_parent_of(HepMC::GenParticle *parent, HepMC::GenParticle *potential_child)
{
	std::set<const HepMC::GenParticle *> visited;
	return is_parent_of(parent, potential_child, visited);
}

bool TruthRecordGraph::is_parent_of(HepMC::GenParticle *parent, HepMC::GenParticle *potential_child,
                                    std::set<const HepMC::GenParticle *> &visited)
{
	if (!parent || !potential_child) return false;
	static thread_local std::set<const HepMC::GenParticle*> active;
	AncestryGuard guard(active, parent);
	if (!(parent->end_vertex()))
	{
		return false;
	}

	bool found_match_for_potential_child = false;

	for (HepMC::GenVertex::particle_iterator
			 child = parent->end_vertex()->particles_begin(HepMC::children);
		 child != parent->end_vertex()->particles_end(HepMC::children); ++child)
	{

		// Beams are roots: ancestry does not continue through one (issue #301).
		if (is_beam(*child))
			continue;
		if (*child == potential_child)
		{
			return true;
		}
		// A child reached before on another path was searched already.
		if (!visited.insert(*child).second && !active.count(*child))
			continue;
		if (is_parent_of(*child, potential_child, visited))
		{
			found_match_for_potential_child = true;
		}
	}

	return found_match_for_potential_child;
}

void TruthRecordGraph::clean_daugthers(std::vector<HepMC::GenParticle *> &interesting_particles,
									   std::vector<int> &all_daughters, std::vector<int> &direct_daughters)
{

	int n_daughters = all_daughters.size();

	for (int i = 0; i < n_daughters; ++i)
	{
		bool has_parent_in_daughters = false;
		for (int j = 0; j < n_daughters; ++j)
		{
			if (i == j)
			{
				continue;
			}

			if (is_parent_of(interesting_particles.at(all_daughters.at(j)), interesting_particles.at(all_daughters.at(i))))
			{
				has_parent_in_daughters = true;
			}
		}
		if (!has_parent_in_daughters)
		{
			direct_daughters.push_back(all_daughters.at(i));
		}
	}
}

void TruthRecordGraph::find_daughters(HepMC::GenParticle *parent, std::vector<HepMC::GenParticle *> &interesting_particles, std::vector<int> &direct_daughters)
{
	std::set<const HepMC::GenParticle *> visited;
	find_daughters(parent, interesting_particles, direct_daughters, visited);
}

void TruthRecordGraph::find_daughters(HepMC::GenParticle *parent, std::vector<HepMC::GenParticle *> &interesting_particles,
                                      std::vector<int> &direct_daughters, std::set<const HepMC::GenParticle *> &visited)
{
	if (!parent) return;
	static thread_local std::set<const HepMC::GenParticle*> active;
	AncestryGuard guard(active, parent);

	if (!(parent->end_vertex()))
	{
		return;
	}

	for (HepMC::GenVertex::particle_iterator
			 child = parent->end_vertex()->particles_begin(HepMC::children);
		 child != parent->end_vertex()->particles_end(HepMC::children); ++child)
	{
		// A beam is a root (#197): no edge ends at it, and what follows it is
		// reached from the beam, not from the history upstream of it. Skipped
		// here and in is_parent_of(), so that it does not remove a daughter
		// that is also reached on a path around the beam (issue #301).
		if (is_beam(*child))
			continue;
		std::vector<HepMC::GenParticle *>::iterator it = std::find(interesting_particles.begin(), interesting_particles.end(), *child);
		if (it != interesting_particles.end())
		{
			int idx = std::distance(interesting_particles.begin(), it);
			direct_daughters.push_back(idx);
		}
		// An unselected child reached before on another path was searched
		// already (its selected descendants are in direct_daughters).
		else if (visited.insert(*child).second || active.count(*child))
		{
			find_daughters(*child, interesting_particles, direct_daughters, visited);
		}
	}
}

void TruthRecordGraph::fill_truth_graph()
{
	size_t n_particles = m_interesting_particles.size();
	for (size_t part_i = 0; part_i < n_particles; part_i++)
	{
		HepMC::GenParticle *particle = m_interesting_particles.at(part_i);
		std::vector<int> all_direct_daughters;
		std::vector<int> direct_daughters;

		find_daughters(particle, m_interesting_particles, all_direct_daughters);
		// The recursive search reaches the same interesting daughter once per
		// path through the generator record (e.g. via colour-connected
		// multi-parent vertices), which used to produce duplicate edges.
		std::sort(all_direct_daughters.begin(), all_direct_daughters.end());
		all_direct_daughters.erase(std::unique(all_direct_daughters.begin(), all_direct_daughters.end()),
					   all_direct_daughters.end());
		clean_daugthers(m_interesting_particles, all_direct_daughters, direct_daughters);

		for (auto d_i : direct_daughters)
		{
			edge_start.push_back(part_i);
			edge_end.push_back(d_i);
		}
	}

	// Every interesting particle is a node, also without edges: every particle
	// passed to Geant4 has one (issue #57). Node rows are therefore the
	// positions in m_interesting_particles, and so are the edge indices.
	for (size_t part_i = 0; part_i < n_particles; part_i++)
	{
		node_idx.push_back(part_i);
		HepMC::GenParticle *particle = m_interesting_particles.at(part_i);

		// Position in m_final_state_particles (the generator index attached
		// to the Geant4 primary). Turned into a particle_* row index by
		// link_to_particles() once the event has been tracked.
		int node_final_state_idx = -1;

		std::vector<HepMC::GenParticle *>::iterator find_it = std::find(m_final_state_particles.begin(), m_final_state_particles.end(), particle);
		if (find_it != m_final_state_particles.end())
		{
			node_final_state_idx = std::distance(m_final_state_particles.begin(), find_it);
		}

		node_pdg_id.push_back(particle->pdg_id());
		node_phi.push_back(particle->momentum().phi());
		// The schema writes NaN, not +-inf, along the beam axis.
		const double eta = particle->momentum().perp() > 0 ? particle->momentum().eta()
			: std::numeric_limits<double>::quiet_NaN();
		node_eta.push_back(std::isfinite(eta) ? eta : std::numeric_limits<double>::quiet_NaN());
		node_pt.push_back(particle->momentum().perp());
		node_m.push_back(particle->momentum().m());
		node_isfinal.push_back(particle->status());
		node_is_root.push_back(is_beam(particle));
		final_idx.push_back(node_final_state_idx);

		const float missing_position =
			std::numeric_limits<float>::quiet_NaN();

		const HepMC::GenVertex *production_vertex =
			particle->production_vertex();
		if (production_vertex)
		{
			const HepMC::FourVector &position =
				production_vertex->position();
			node_prodx.push_back(position.x());
			node_prody.push_back(position.y());
			node_prodz.push_back(position.z());
		}
		else
		{
			node_prodx.push_back(missing_position);
			node_prody.push_back(missing_position);
			node_prodz.push_back(missing_position);
		}

		const HepMC::GenVertex *decay_vertex = particle->end_vertex();
		if (decay_vertex)
		{
			const HepMC::FourVector &position = decay_vertex->position();
			node_decx.push_back(position.x());
			node_decy.push_back(position.y());
			node_decz.push_back(position.z());
		}
		else
		{
			node_decx.push_back(missing_position);
			node_decy.push_back(missing_position);
			node_decz.push_back(missing_position);
		}
	}
}

void TruthRecordGraph::link_to_particles(const std::vector<int> &particle_generator_idx,
					 std::vector<int> &particle_node_idx)
{
	std::unordered_map<int, int> generator_to_row;
	for (size_t row = 0; row < particle_generator_idx.size(); ++row)
		if (particle_generator_idx[row] >= 0)
			generator_to_row[particle_generator_idx[row]] = static_cast<int>(row);

	particle_node_idx.assign(particle_generator_idx.size(), -1);
	for (size_t node = 0; node < final_idx.size(); ++node)
	{
		if (final_idx[node] < 0)
			continue;
		const auto row = generator_to_row.find(final_idx[node]);
		if (row == generator_to_row.end())
		{
			final_idx[node] = -1;
			continue;
		}
		final_idx[node] = row->second;
		particle_node_idx[row->second] = static_cast<int>(node);
	}
}

void TruthRecordGraph::set_tree_branches(TTree *outTree)
{
	outTree->Branch("node_idx", &node_idx);
	outTree->Branch("node_pdg_id", &node_pdg_id);
	outTree->Branch("node_phi", &node_phi);
	outTree->Branch("node_eta", &node_eta);
	outTree->Branch("node_pt", &node_pt);
	outTree->Branch("node_m", &node_m);
	outTree->Branch("node_isfinal", &node_isfinal);
	outTree->Branch("node_is_root", &node_is_root);
	outTree->Branch("node_prodx", &node_prodx);
	outTree->Branch("node_prody", &node_prody);
	outTree->Branch("node_prodz", &node_prodz);
	outTree->Branch("node_final_state_idx", &final_idx); 
	outTree->Branch("node_decx", &node_decx);
	outTree->Branch("node_decy", &node_decy);
	outTree->Branch("node_decz", &node_decz);
	outTree->Branch("node_edge_start", &edge_start);
	outTree->Branch("node_edge_end", &edge_end);
	// Event-level generator bookkeeping, written also without a truth graph.
	outTree->Branch("gen_n_final", &gen_n_final, "gen_n_final/I");
	outTree->Branch("gen_e_final", &gen_e_final, "gen_e_final/F");
	outTree->Branch("gen_n_dropped", &gen_n_dropped, "gen_n_dropped/I");
	outTree->Branch("gen_e_dropped", &gen_e_dropped, "gen_e_dropped/F");
	outTree->Branch("gen_n_lost", &gen_n_lost, "gen_n_lost/I");
	outTree->Branch("gen_e_lost", &gen_e_lost, "gen_e_lost/F");
}

void TruthRecordGraph::set_generator_branches(TTree *outTree)
{
	outTree->Branch("gen_event_number", &gen_event_number, "gen_event_number/I");
	outTree->Branch("gen_weights", &gen_weights);
	outTree->Branch("gen_cross_section_pb", &gen_cross_section, "gen_cross_section_pb/D");
	outTree->Branch("gen_cross_section_error_pb", &gen_cross_section_error, "gen_cross_section_error_pb/D");
}

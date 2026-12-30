#ifndef __TRUTHRECORDGRAPH_H__
#define __TRUTHRECORDGRAPH_H__



#include "HepMC/GenEvent.h"
#include "Config_reader_var.hh"
#include "TTree.h"
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <vector>
#include <stdio.h>
#include <iostream>

class OutputRunAction;

class TruthRecordGraph
{

public:
    Config_reader_var &config = Config_reader_var::GetInstance();
    std::vector<HepMC::GenParticle *> m_interesting_particles;
    std::vector<HepMC::GenParticle *> m_final_state_particles;
    // Tracker region (Inner_det): r <= r_inn_calo and |z| <= r_inn_calo *
    // sinh(max_eta_barrel). A generator particle produced outside it is
    // replaced by its ancestors produced inside (issue #48).
    float m_max_radius = config.r_inn_calo;
    double m_max_abs_z = static_cast<double>(config.r_inn_calo) * std::sinh(static_cast<double>(config.max_eta_barrel));
    static TruthRecordGraph &GetInstance()
    {
        static TruthRecordGraph fsp;
        return fsp;
    };
    void clear();
    // Reject cycles and excessive ancestry depth before recursive truth helpers.
    static constexpr std::size_t max_ancestry_depth = 256;
    static void validate_event(const HepMC::GenEvent& event);
    void fill_truth_graph();
    // Generator final-state particles (no neutrinos) inside |eta| <= eta_max,
    // and those removed by the pT, energy or dR cut before Geant4 (gen_*
    // branches, issue #47). The energies (>= 0) are collected and summed by
    // SumGeneratedEnergies() once the event is complete.
    void CountGenerated(double energy)
    {
        ++gen_n_final;
        m_final_energies.push_back(energy);
    }
    void CountDropped(double energy)
    {
        ++gen_n_dropped;
        m_dropped_energies.push_back(energy);
    }
    // A particle that passes the cuts, but for which Geant4 gets nothing to
    // start: no ancestor with a known origin in the tracker region, a start
    // outside the world, only a neutrino, or an invisible particle that Geant4
    // does not know (issue #61).
    void CountLost(double energy)
    {
        ++gen_n_lost;
        m_lost_energies.push_back(energy);
    }
    // Weights, event number and cross section of the generator event (issue
    // #112). Throws if the weight names differ from those of the first event of
    // the run: they are written once, to RunInfo.gen_weight_names.
    void SetGeneratorEvent(const HepMC::GenEvent &event);
    // Run-level sums, reset at the start of the run and written to RunInfo.
    struct RunSummary
    {
        bool has_weight_names = false;
        std::vector<std::string> weight_names;
        long long n_lost = 0;
        double e_lost = 0;
        std::set<int> replaced_species;   // PDG IDs that Geant4 cannot start
        std::set<int> invisible_species;  // invisible ones skipped in the final state
    };
    RunSummary run_summary;
    // Fills gen_e_final, gen_e_dropped and gen_e_lost. The energies are added in ascending
    // order in double precision and converted to float once, so the sums do not
    // depend on the order of the particles in the event (issue #218). Throws if
    // the total exceeds the float range.
    void SumGeneratedEnergies();
    void set_tree_branches(TTree *outTree);
    // gen_event_number, gen_weights and gen_cross_section*, written in every
    // running mode.
    void set_generator_branches(TTree *outTree);
    // Converts node_final_state_idx from generator indices into particle_* row
    // indices and returns, per particle_* row, its node row (-1 if none).
    // particle_generator_idx holds the generator index of every particle_* row.
    void link_to_particles(const std::vector<int> &particle_generator_idx,
                           std::vector<int> &particle_node_idx);

    // Species that leave no signal in the detector and that Geant4 does not
    // know. In the final state they are skipped and counted as lost; any other
    // unknown species stops the run (issue #61).
    static bool is_invisible(int pdgid);
    bool isCharmHadron(int pdgid);
    bool isBottomHadron(int pdgid);
    void add_to_vector(HepMC::GenParticle *to_add, std::vector<HepMC::GenParticle *> &add_to);
    void add_all_moving_parents(HepMC::GenParticle *to_add, std::vector<HepMC::GenParticle *> &add_to);
    static bool is_beam(const HepMC::GenParticle *particle);
    bool is_parent_same(HepMC::GenParticle *particle);
    bool is_parent_of(HepMC::GenParticle *parent, HepMC::GenParticle *potential_child);
    void clean_daugthers(   std::vector<HepMC::GenParticle *> &interesting_particles,
                            std::vector<int> &all_daughters, std::vector<int> &direct_daughters);
    void find_daughters(HepMC::GenParticle *parent, std::vector<HepMC::GenParticle *> &interesting_particles, std::vector<int> &direct_daughters);
    // Particles that Geant4 starts in place of particle: particle itself if it
    // is produced inside the tracker region, otherwise the nearest ancestors
    // produced inside it, on every parent branch (issue #48). Branches that
    // end without such an ancestor (beams, unknown origins) are skipped;
    // empty if no branch has one.
    // An ancestor (or particle) that Geant4 does not know is not returned:
    // Geant4 would drop it without a message (issue #61). Its decay products
    // are returned instead, the first ones towards particle that Geant4 can
    // transport and decay, wherever they are produced. If particle itself is
    // unknown and nothing can be started for it, *unknown is set to it.
    std::vector<HepMC::GenParticle *> simulated_ancestors(HepMC::GenParticle *particle,
                                                          const HepMC::GenParticle **unknown = nullptr);
    bool produced_inside(const HepMC::GenParticle *particle) const;
    float prod_radius(HepMC::GenParticle *particle);

    std::vector<int> CharmHadrons = {   411, 421, 10411, 10421, 413, 423, 10413, 10423, 20413, 20423, 415, 425, 431, 10431, 433, 10433, 20433, 435,
                                        4122, 4222, 4212, 4112, 4224, 4214, 4114, 4232, 4132, 4322, 4312, 4324, 4314, 4332, 4334, 4412, 4422, 4414,
                                        4424, 4432, 4434, 4444, 441, 10441, 100441, 443, 10443, 20443, 100443, 30443, 9000443, 9010443, 9020443, 445, 100445};

    std::vector<int> BottomHadrons = {511, 521, 10511, 10521, 513, 523, 10513, 10523, 20513, 20523, 2515, 2525, 531, 10531, 533, 10533, 20533, 2535, 541, 10541, 543, 10543, 20543, 2545};

private:
    // The traversals skip particles reached before on another path, so shared
    // ancestry costs linear rather than exponential time (issue #48).
    // Returns true if an ancestor that Geant4 does not know has to be replaced
    // by particle or its decay products; visited holds this result for every
    // particle handled.
    bool collect_ancestors(HepMC::GenParticle *particle, std::vector<HepMC::GenParticle *> &found,
                           std::map<const HepMC::GenParticle *, bool> &visited);
    void add_all_moving_parents(HepMC::GenParticle *to_add, std::vector<HepMC::GenParticle *> &add_to,
                                std::set<const HepMC::GenParticle *> &visited);
    bool is_parent_of(HepMC::GenParticle *parent, HepMC::GenParticle *potential_child,
                      std::set<const HepMC::GenParticle *> &visited);
    void find_daughters(HepMC::GenParticle *parent, std::vector<HepMC::GenParticle *> &interesting_particles,
                        std::vector<int> &direct_daughters, std::set<const HepMC::GenParticle *> &visited);
    std::vector<int> node_idx, node_pdg_id;
    std::vector<float> node_phi, node_eta, node_pt, node_m;
    std::vector<float> node_prodx, node_prody, node_prodz;
    std::vector<float> node_decx, node_decy, node_decz;
    std::vector<int> node_isfinal, node_is_root;
    std::vector<int> edge_start, edge_end;
    std::vector<int> final_idx;
    int gen_n_final = 0, gen_n_dropped = 0, gen_n_lost = 0;
    std::vector<double> m_final_energies, m_dropped_energies, m_lost_energies;
    float gen_e_final = 0, gen_e_dropped = 0, gen_e_lost = 0;
    int gen_event_number = -1;
    std::vector<double> gen_weights;
    double gen_cross_section = std::numeric_limits<double>::quiet_NaN();
    double gen_cross_section_error = std::numeric_limits<double>::quiet_NaN();
};
#endif // __TRUTHRECORDGRAPH_H__

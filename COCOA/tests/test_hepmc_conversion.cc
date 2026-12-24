#include "HepMCG4Interface.hh"
#include "HepMCG4AsciiReader.hh"

#include "G4Box.hh"
#include "G4Event.hh"
#include "G4Gamma.hh"
#include "G4MuonMinus.hh"
#include "G4LogicalVolume.hh"
#include "G4MesonConstructor.hh"
#include "G4LeptonConstructor.hh"
#include "G4BaryonConstructor.hh"
#include "G4IonConstructor.hh"
#include "G4GenericIon.hh"
#include "G4ProcessManager.hh"
#include "G4ShortLivedConstructor.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4PhysicalConstants.hh"
#include "G4ParticleTable.hh"
#include "G4PrimaryParticle.hh"
#include "G4PrimaryVertex.hh"
#include "G4TransportationManager.hh"

#include <algorithm>
#include <cmath>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <sstream>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace {
class Converter : public HepMCG4Interface {
public:
    using HepMCG4Interface::HepMC2G4;
};

class AsciiReader : public HepMCG4AsciiReader {
public:
    using HepMCG4AsciiReader::GenerateHepMCEvent;
};

void require(bool condition, const std::string& message)
{
    if (!condition) throw std::runtime_error(message);
}

void close(double actual, double expected, const std::string& message)
{
    require(std::isfinite(actual) && std::abs(actual - expected) < 1.e-8,
            message + ": got " + std::to_string(actual) +
            ", expected " + std::to_string(expected));
}

HepMC::GenParticle* particle(int pdg, int status, double px = 10000.)
{
    const auto* definition = G4ParticleTable::GetParticleTable()->FindParticle(pdg);
    const double mass = definition ? definition->GetPDGMass() : 0.;
    return new HepMC::GenParticle(HepMC::FourVector(px, 0., 0., std::hypot(px, mass)),
                                   pdg, status);
}

template <typename Action>
void expect_error(Action action, const std::string& message)
{
    try { action(); }
    catch (const std::runtime_error& error) {
        require(std::string(error.what()).find(message) != std::string::npos,
                "unexpected diagnostic: " + std::string(error.what()));
        return;
    }
    throw std::runtime_error("expected error: " + message);
}

HepMC::GenVertex* vertex(HepMC::GenEvent& event, double x, double ct = 0.)
{
    auto* result = new HepMC::GenVertex(HepMC::FourVector(x, 0., 0., ct));
    event.add_vertex(result);
    return result;
}

void check_graph_units(TruthRecordGraph& graph)
{
    TTree tree("truth", "truth");
    tree.SetDirectory(nullptr);
    graph.set_tree_branches(&tree);
    tree.Fill();
    std::vector<int>* pdg = nullptr;
    std::vector<float>* pt = nullptr;
    std::vector<float>* prod = nullptr;
    std::vector<float>* decay = nullptr;
    tree.SetBranchAddress("node_pdg_id", &pdg);
    tree.SetBranchAddress("node_pt", &pt);
    tree.SetBranchAddress("node_prodx", &prod);
    tree.SetBranchAddress("node_decx", &decay);
    tree.GetEntry(0);
    require(pdg->size() == 2, "truth graph must retain parent and photon");
    for (size_t i = 0; i < pdg->size(); ++i) {
        if (pdg->at(i) == 22) {
            close(pt->at(i), 10000., "truth photon pT in MeV");
            close(prod->at(i), 12., "truth photon position in mm");
        } else {
            close(pt->at(i), 20000., "truth parent pT in MeV");
            close(prod->at(i), 3., "truth parent position in mm");
            close(decay->at(i), 12., "truth parent decay in mm");
        }
    }
    tree.ResetBranchAddresses();
}

void units(Converter& converter, TruthRecordGraph& graph)
{
    for (auto momentum : {HepMC::Units::MEV, HepMC::Units::GEV}) {
        for (auto length : {HepMC::Units::MM, HepMC::Units::CM}) {
            graph.clear();
            HepMC::GenEvent input(HepMC::Units::MEV, HepMC::Units::MM);
            auto* origin = vertex(input, 3.);
            auto* parent = particle(111, 2, 20000.);
            origin->add_particle_out(parent);
            auto* decay = vertex(input, 12., 60.);
            decay->set_position(HepMC::FourVector(12., 24., -36., 60.));
            decay->add_particle_in(parent);
            auto* photon = particle(22, 1);
            decay->add_particle_out(photon);
            decay->add_particle_out(particle(22, 1, 100.));
            input.use_units(momentum, length);
            G4Event output;
            converter.HepMC2G4(&input, &output);
            require(output.GetNumberOfPrimaryVertex() == 1,
                    "equivalent unit inputs must produce one vertex");
            auto* primary_vertex = output.GetPrimaryVertex();
            require(primary_vertex->GetNumberOfParticle() == 1,
                    "pT selection must reject the 100 MeV photon in all units");
            close(primary_vertex->GetX0(), 12., "production x");
            close(primary_vertex->GetY0(), 24., "production y");
            close(primary_vertex->GetZ0(), -36., "production z");
            close(primary_vertex->GetT0(), 60. / c_light, "production time");
            close(primary_vertex->GetPrimary()->GetPx(), 10000., "primary px");
            close(primary_vertex->GetPrimary()->GetTotalEnergy(), 10000.,
                  "primary energy");
            require(graph.m_final_state_particles.size() == 1 &&
                    graph.m_final_state_particles.front() == photon,
                    "selected HepMC identity must be preserved");
            check_graph_units(graph);
            graph.clear();
        }
    }
}

void ancestor(Converter& converter, TruthRecordGraph& graph)
{
    for (auto length : {HepMC::Units::MM, HepMC::Units::CM}) {
        graph.clear();
        HepMC::GenEvent input(HepMC::Units::MEV, HepMC::Units::MM);
        auto* origin = vertex(input, 25., 30.);
        auto* parent = particle(310, 2);
        origin->add_particle_out(parent);
        auto* decay = vertex(input, 2000., 4000.);
        decay->add_particle_in(parent);
        decay->add_particle_out(particle(211, 1));
        input.use_units(HepMC::Units::GEV, length);
        G4Event output;
        converter.HepMC2G4(&input, &output);
        require(output.GetNumberOfPrimaryVertex() == 1, "ancestor vertex count");
        auto* primary_vertex = output.GetPrimaryVertex();
        require(primary_vertex->GetNumberOfParticle() == 1, "ancestor particle count");
        require(primary_vertex->GetPrimary()->GetPDGcode() == 310,
                "late daughter must be replaced by its ancestor in all units");
        close(primary_vertex->GetX0(), 25., "ancestor production position");
        close(primary_vertex->GetT0(), 30. / c_light, "ancestor production time");
        require(graph.m_final_state_particles.size() == 1 &&
                graph.m_final_state_particles.front() == parent,
                "truth selection must match the emitted ancestor");
        graph.clear();
    }
}

void shared_ancestor(Converter& converter, TruthRecordGraph& graph)
{
    HepMC::GenEvent input(HepMC::Units::MEV, HepMC::Units::MM);
    auto* origin = vertex(input, 25.);
    auto* parent = particle(310, 2);
    origin->add_particle_out(parent);
    auto* first_decay = vertex(input, 2000.);
    first_decay->add_particle_in(parent);
    first_decay->add_particle_out(particle(211, 1));
    auto* intermediate = particle(111, 2);
    first_decay->add_particle_out(intermediate);
    auto* second_decay = vertex(input, 2100.);
    second_decay->add_particle_in(intermediate);
    second_decay->add_particle_out(particle(22, 1));
    G4Event output;
    converter.HepMC2G4(&input, &output);
    require(output.GetNumberOfPrimaryVertex() == 1,
            "shared ancestor must be emitted once across descendant vertices");
    require(output.GetPrimaryVertex()->GetNumberOfParticle() == 1,
            "shared ancestor particle count");
    require(graph.m_final_state_particles.size() == 1 &&
            graph.m_final_state_particles.front() == parent,
            "truth must contain the shared ancestor once");
    close(output.GetPrimaryVertex()->GetX0(), 25., "shared ancestor position");
}

void world_boundary(Converter& converter, TruthRecordGraph& graph)
{
    HepMC::GenEvent input(HepMC::Units::MEV, HepMC::Units::CM);
    auto* origin = vertex(input, 2.5);
    auto* parent = particle(310, 2);
    origin->add_particle_out(parent);
    auto* decay = vertex(input, 600.); // 6000 mm: outside the test world.
    decay->add_particle_in(parent);
    decay->add_particle_out(particle(211, 1));
    G4Event output;
    converter.HepMC2G4(&input, &output);
    require(output.GetNumberOfPrimaryVertex() == 1,
            "world check must use the selected ancestor's vertex");
    close(output.GetPrimaryVertex()->GetX0(), 25., "in-world ancestor position");
    require(graph.m_final_state_particles.size() == 1, "in-world ancestor truth");

    graph.clear();
    HepMC::GenEvent outside(HepMC::Units::MEV, HepMC::Units::CM);
    auto* outside_origin = vertex(outside, 600.);
    auto* outside_parent = particle(310, 2);
    outside_origin->add_particle_out(outside_parent);
    auto* inside_decay = vertex(outside, 1.);
    inside_decay->add_particle_in(outside_parent);
    inside_decay->add_particle_out(particle(22, 1));
    // The selected photon itself is inside; its unselected parent's position
    // must not cause rejection.
    G4Event inside_output;
    converter.HepMC2G4(&outside, &inside_output);
    require(inside_output.GetNumberOfPrimaryVertex() == 1,
            "world check applies to the selected particle only");

    graph.clear();
    graph.m_max_radius = 10000.; // Allow direct selection outside this test world.
    HepMC::GenEvent outside_source(HepMC::Units::MEV, HepMC::Units::CM);
    vertex(outside_source, 600.)->add_particle_out(particle(22, 1));
    G4Event rejected_output;
    converter.HepMC2G4(&outside_source, &rejected_output);
    require(rejected_output.GetNumberOfPrimaryVertex() == 0 &&
            graph.m_final_state_particles.empty(),
            "out-of-world source must be rejected after length conversion");
}

void grouping(Converter& converter, TruthRecordGraph& graph)
{
    HepMC::GenEvent input(HepMC::Units::MEV, HepMC::Units::MM);
    auto* origin = vertex(input, 25., 30.);
    auto* first_parent = particle(310, 2);
    auto* second_parent = particle(130, 2);
    origin->add_particle_out(first_parent);
    origin->add_particle_out(second_parent);
    auto* first_decay = vertex(input, 2000.);
    first_decay->add_particle_in(first_parent);
    first_decay->add_particle_out(particle(211, 1));
    auto* second_decay = vertex(input, 2100.);
    second_decay->add_particle_in(second_parent);
    second_decay->add_particle_out(particle(-211, 1));
    auto* independent = vertex(input, 100., 150.);
    auto* photon = particle(22, 1);
    independent->add_particle_out(photon);
    G4Event output;
    converter.HepMC2G4(&input, &output);
    require(output.GetNumberOfPrimaryVertex() == 2,
            "selected parents sharing a production vertex must be grouped");
    size_t index = 0;
    for (int i = 0; i < output.GetNumberOfPrimaryVertex(); ++i) {
        auto* primary_vertex = output.GetPrimaryVertex(i);
        const bool photon_vertex = primary_vertex->GetPrimary()->GetPDGcode() == 22;
        close(primary_vertex->GetX0(), photon_vertex ? 100. : 25., "group position");
        close(primary_vertex->GetT0(), (photon_vertex ? 150. : 30.) / c_light,
              "group time");
        require(primary_vertex->GetNumberOfParticle() == (photon_vertex ? 1 : 2),
                "group particle count");
        for (auto* primary = primary_vertex->GetPrimary(); primary;
             primary = primary->GetNext()) {
            require(index < graph.m_final_state_particles.size(), "truth size");
            require(primary->GetPDGcode() == graph.m_final_state_particles[index]->pdg_id(),
                    "truth ordering must match emitted primary ordering");
            ++index;
        }
    }
    require(index == 3 && index == graph.m_final_state_particles.size(),
            "all selected particles must be emitted exactly once");
}
void ancestor_boundary(Converter& converter, TruthRecordGraph& graph)
{
    HepMC::GenEvent input(HepMC::Units::MEV, HepMC::Units::MM);
    auto* origin = vertex(input, graph.m_max_radius);
    auto* parent = particle(310, 2);
    origin->add_particle_out(parent);
    auto* decay = vertex(input, 2000.);
    decay->add_particle_in(parent);
    auto* daughter = particle(211, 1);
    decay->add_particle_out(daughter);
    using Particles = std::vector<HepMC::GenParticle*>;
    require(graph.simulated_ancestors(parent) == Particles{parent},
            "particle exactly on the radius is directly accepted");
    require(graph.simulated_ancestors(daughter) == Particles{parent},
            "ancestor exactly on the radius must use the same acceptance");
    G4Event output;
    converter.HepMC2G4(&input, &output);
    require(output.GetNumberOfPrimaryVertex() == 1,
            "boundary ancestor must produce one primary vertex");
    close(output.GetPrimaryVertex()->GetX0(), graph.m_max_radius,
          "boundary ancestor production position");
    require(output.GetPrimaryVertex()->GetNumberOfParticle() == 1 &&
            output.GetPrimaryVertex()->GetPrimary()->GetPDGcode() == 310,
            "boundary ancestor must be emitted once");
}

void ancestor_multiple_parents(Converter& converter, TruthRecordGraph& graph)
{
    HepMC::GenEvent input(HepMC::Units::MEV, HepMC::Units::MM);
    auto* outside = vertex(input, 1800.);
    auto* first_parent = particle(310, 2);
    outside->add_particle_out(first_parent);
    auto* inside = vertex(input, 25.);
    auto* second_parent = particle(130, 2);
    inside->add_particle_out(second_parent);
    auto* interaction = vertex(input, 2000.);
    interaction->add_particle_in(first_parent);
    interaction->add_particle_in(second_parent);
    auto* daughter = particle(211, 1);
    interaction->add_particle_out(daughter);
    require(graph.simulated_ancestors(daughter) == std::vector<HepMC::GenParticle*>{second_parent},
            "ancestor search must try other parents after a dead end");
    G4Event output;
    converter.HepMC2G4(&input, &output);
    require(output.GetNumberOfPrimaryVertex() == 1,
            "second-parent ancestor must produce one vertex");
    close(output.GetPrimaryVertex()->GetX0(), 25., "second-parent origin");
    require(output.GetPrimaryVertex()->GetNumberOfParticle() == 1 &&
            output.GetPrimaryVertex()->GetPrimary()->GetPDGcode() == 130,
            "converter must emit the eligible ancestor from the second branch");
}

void ancestor_without_origin(Converter& converter, TruthRecordGraph& graph)
{
    HepMC::GenEvent input(HepMC::Units::MEV, HepMC::Units::MM);
    auto* production = vertex(input, 2000.);
    auto* beam = particle(2212, 4); // A beam may have no production vertex.
    production->add_particle_in(beam);
    auto* daughter = particle(211, 1);
    production->add_particle_out(daughter);
    require(graph.simulated_ancestors(daughter).empty(),
            "missing ancestor origins must return failure without crashing");
    require(graph.simulated_ancestors(beam).empty() && !graph.produced_inside(beam) &&
            std::isinf(graph.prod_radius(beam)),
            "missing production positions must not be interpreted as the origin");
    require(graph.simulated_ancestors(nullptr).empty() && !graph.produced_inside(nullptr) &&
            std::isinf(graph.prod_radius(nullptr)),
            "null particles must not be dereferenced");

    // A missing origin on the first parent must not hide another valid branch.
    auto* origin = vertex(input, 25.);
    auto* valid_parent = particle(130, 2);
    origin->add_particle_out(valid_parent);
    production->add_particle_in(valid_parent);
    require(graph.simulated_ancestors(daughter) == std::vector<HepMC::GenParticle*>{valid_parent},
            "search must continue past a parent without an origin");
    G4Event output;
    converter.HepMC2G4(&input, &output);
    require(output.GetNumberOfPrimaryVertex() == 1,
            "valid branch after a missing origin must produce one vertex");
    close(output.GetPrimaryVertex()->GetX0(), 25., "valid branch origin");
    require(output.GetPrimaryVertex()->GetNumberOfParticle() == 1 &&
            output.GetPrimaryVertex()->GetPrimary()->GetPDGcode() == 130,
            "converter must emit the valid ancestor after skipping a missing origin");
}
void angular_order(Converter& converter, TruthRecordGraph& graph)
{
    Config_reader_var::GetInstance().fiducial_cuts.dR_cut = 0.4;
    for (bool same_vertex : {false, true}) {
        for (int barcode : {-100, -1}) {
            graph.clear();
            HepMC::GenEvent input(HepMC::Units::MEV, HepMC::Units::MM);
            auto* hard = vertex(input, 0.);
            auto* reference = particle(22, 23);
            hard->add_particle_out(reference);
            // A second, softer reference must not override the leading one.
            hard->add_particle_out(particle(21, 23, -5000.));
            auto* final = same_vertex ? hard : vertex(input, 1.);
            if (!same_vertex) final->add_particle_in(reference);
            auto* photon = particle(22, 1);
            final->add_particle_out(photon);
            final->add_particle_out(particle(22, 1, -10000.));
            require(hard->suggest_barcode(barcode), "reference barcode");
            G4Event output;
            converter.HepMC2G4(&input, &output);
            require(output.GetNumberOfPrimaryVertex() == 1 &&
                    output.GetPrimaryVertex()->GetNumberOfParticle() == 1,
                    "angular acceptance must not depend on vertex order/grouping");
            close(output.GetPrimaryVertex()->GetPrimary()->GetPx(), 10000.,
                  "angular reference must be the leading-pT hard particle");
            require(graph.m_final_state_particles.size() == 1 &&
                    graph.m_final_state_particles.front() == photon,
                    "angular cut must select the collinear photon only");
        }
    }
    graph.clear();
    HepMC::GenEvent no_reference(HepMC::Units::MEV, HepMC::Units::MM);
    vertex(no_reference, 0.)->add_particle_out(particle(22, 1));
    G4Event output;
    expect_error([&] { converter.HepMC2G4(&no_reference, &output); },
                 "angular cut requires");
}

void overlapping_family(Converter& converter, TruthRecordGraph& graph)
{
    for (int barcode : {-100, -2}) {
        graph.clear();
        HepMC::GenEvent input(HepMC::Units::MEV, HepMC::Units::MM);
        auto* origin = vertex(input, 25.);
        auto* parent = particle(310, 2);
        origin->add_particle_out(parent);
        auto* outside = vertex(input, 2000.);
        outside->add_particle_in(parent);
        outside->add_particle_out(particle(211, 1));
        auto* returning = particle(130, 2, -2000.);
        outside->add_particle_out(returning);
        auto* inside = vertex(input, 100.);
        inside->add_particle_in(returning);
        auto* photon = particle(22, 1, -1000.);
        inside->add_particle_out(photon);
        auto* independent = particle(22, 1, 5000.);
        origin->add_particle_out(independent);
        require(outside->suggest_barcode(barcode), "late-decay barcode");
        G4Event output;
        converter.HepMC2G4(&input, &output);
        require(graph.is_parent_of(parent, photon), "fixture ancestry");
        require(graph.m_final_state_particles.size() == 2,
                "emit the ancestor and independent photon, not its descendant");
        require(std::find(graph.m_final_state_particles.begin(), graph.m_final_state_particles.end(), parent)
                    != graph.m_final_state_particles.end(), "selected ancestor must remain");
        require(std::find(graph.m_final_state_particles.begin(), graph.m_final_state_particles.end(), independent)
                    != graph.m_final_state_particles.end(), "independent particle must remain");
        require(output.GetNumberOfPrimaryVertex() == 1 &&
                output.GetPrimaryVertex()->GetNumberOfParticle() == 2,
                "removed descendants must leave no empty Geant4 vertices");
    }
}

void generated_mass(Converter& converter, TruthRecordGraph& graph)
{
    for (auto unit : {HepMC::Units::MEV, HepMC::Units::GEV}) {
        graph.clear();
        HepMC::GenEvent input(HepMC::Units::MEV, HepMC::Units::MM);
        auto* source = particle(310, 1);
        const double energy = std::sqrt(1.e8 + 4.e6 + 9.e6 + 600.*600.);
        source->set_momentum(HepMC::FourVector(10000., 2000., 3000., energy));
        source->set_generated_mass(600.);
        vertex(input, 0.)->add_particle_out(source);
        input.use_units(unit, HepMC::Units::MM);
        G4Event output;
        converter.HepMC2G4(&input, &output);
        auto* primary = output.GetPrimaryVertex()->GetPrimary();
        close(primary->GetMass(), 600., "generated mass");
        close(primary->GetTotalEnergy(), energy, "generated energy");
        close(primary->GetPx(), 10000., "generated px");
        close(primary->GetPy(), 2000., "generated py");
        close(primary->GetPz(), 3000., "generated pz");
    }
    // Rounding-level mismatches as produced by Pythia are accepted, a
    // relative 1e-4 is not.
    for (const double relative : {1.e-8, -1.e-8, 1.e-4}) {
        graph.clear();
        HepMC::GenEvent input(HepMC::Units::MEV, HepMC::Units::MM);
        auto* pion = particle(211, 1);
        const double p = 553.562886, mass = 139.57;
        pion->set_momentum(HepMC::FourVector(p, 0., 0., std::hypot(p, mass) * (1. + relative)));
        pion->set_generated_mass(mass);
        vertex(input, 0.)->add_particle_out(pion);
        G4Event output;
        if (std::abs(relative) < 1.e-6) {
            converter.HepMC2G4(&input, &output);
            close(output.GetPrimaryVertex()->GetPrimary()->GetMass(), mass, "mass with rounding-level mismatch");
        } else {
            expect_error([&] { converter.HepMC2G4(&input, &output); }, "Inconsistent HepMC energy");
        }
    }
    graph.clear();
    HepMC::GenEvent inconsistent(HepMC::Units::MEV, HepMC::Units::MM);
    auto* bad = particle(310, 1);
    bad->set_generated_mass(600.); // Deliberately incompatible with its energy.
    vertex(inconsistent, 0.)->add_particle_out(bad);
    G4Event output;
    expect_error([&] { converter.HepMC2G4(&inconsistent, &output); },
                 "Inconsistent HepMC energy");
}

// Negative rounding-level masses (#349), soft and highly boosted particles (#224).
void mass_limits(Converter& converter, TruthRecordGraph& graph)
{
    G4Gamma::Definition();
    G4MuonMinus::Definition();
    G4MesonConstructor().ConstructParticle();
    auto& cuts = Config_reader_var::GetInstance().fiducial_cuts;
    cuts.pt_min = cuts.e_min = 0.;   // simulate the soft photons
    // The mass is not set if it is NaN: HepMC then derives it from the four-momentum.
    const double unset = std::numeric_limits<double>::quiet_NaN();
    const auto convert = [&](int pdg, double p, double energy, double mass) {
        graph.clear();
        HepMC::GenEvent input(HepMC::Units::MEV, HepMC::Units::MM);
        // HepMC derives the mass in the constructor, not in set_momentum().
        auto* source = new HepMC::GenParticle(HepMC::FourVector(p, 0., 0., energy), pdg, 1);
        source->suggest_barcode(10001);
        if (!std::isnan(mass)) source->set_generated_mass(mass);
        vertex(input, 0.)->add_particle_out(source);
        G4Event output;
        converter.HepMC2G4(&input, &output);
        require(output.GetNumberOfPrimaryVertex() == 1, "particle not simulated");
        const auto* primary = output.GetPrimaryVertex()->GetPrimary();
        close(primary->GetPx(), p, "momentum");
        return primary->GetMass();
    };
    const auto rejected = [&](int pdg, double p, double energy, double mass, const std::string& reason) {
        expect_error([&] { convert(pdg, p, energy, mass); }, reason);
    };
    const std::string inconsistent = "Inconsistent HepMC energy";
    const double pion = 139.57, muon = 105.6583755;

    // Issue #349: the photon of the report, one with the mass not set and E just
    // below p, and rounding at the level of Pythia's boosts.
    require(convert(22, 8246.2112512353, 8246.2112512353, -1.220703125e-4) == 0., "negative rounding mass becomes 0");
    require(convert(22, 8246.2112512353, std::nextafter(8246.2112512353, 0.), unset) == 0., "unset mass becomes 0");
    require(convert(22, 8000., 8000. * (1. - 1.e-8), unset) == 0., "Pythia rounding becomes 0");
    // A resolvable negative mass must be the one of the four-momentum: accepted
    // if derived from E slightly below p, rejected with E = p or E above p.
    for (const double relative : {5.e-8, 5.e-7}) {
        const double p = 100000., energy = p * (1. - relative), derived = -std::sqrt((p - energy) * (p + energy));
        require(convert(22, p, energy, unset) == 0. && convert(22, p, energy, derived) == 0., "derived negative mass becomes 0");
        rejected(22, p, p, derived, "negative mass");
        rejected(22, p, p * (1. + relative), derived, "negative mass");
        rejected(22, p, energy, 1.5 * derived, "negative mass");
    }
    rejected(22, 100000., 100000., -100., "negative mass");
    rejected(22, 100000., 100000., 100., "the energy fits the mass of gamma");
    rejected(211, 200000., 200000., -pion, "negative mass");
    rejected(22, 100., 100., -1., "negative mass");
    rejected(22, 8000., 8000., -100., "negative mass");
    rejected(22, 8000., 7999., unset, "negative mass");
    rejected(211, 500., std::hypot(500., pion), -pion, "negative mass");
    rejected(211, 1000., 1000., -std::numeric_limits<double>::infinity(), inconsistent);

    // Issue #224, soft photons: zero energy, a factor of 10, 0.05 %; consistent
    // ones pass, also with a rounding error of 1e-10 MeV.
    rejected(22, 5.e-7, 0., 0., inconsistent);
    rejected(22, 1.e-6, 1.e-7, 0., inconsistent);
    rejected(22, 1.e-3, 1.0005e-3, 0., inconsistent);
    rejected(22, 1.e-12, 0., 0., inconsistent);
    for (const double p : {5.e-7, 1.e-6, 1.e-3, 0.5}) require(convert(22, p, p, 0.) == 0., "soft photon");
    require(convert(22, 1.e-6, 1.e-6 + 1.e-10, 0.) == 0., "rounding of a soft photon");

    // Issue #224, boosted: the energy fits the nominal mass, not the generated one.
    const double p = 200000.;
    for (const double sign : {1., -1.}) {
        rejected(sign * 211, p, std::hypot(p, pion), 105.658, "the energy fits the mass of pi");
        rejected(sign * 211, p, std::hypot(p, pion), 0., "the energy fits the mass of pi");
    }
    rejected(13, p, std::hypot(p, muon), -muon, "negative mass");
    rejected(13, p, std::hypot(p, muon), -1.e-3, "the energy fits the mass of mu-");
    // Kept: nominal mass with Pythia's rounding, and masses the energy confirms.
    for (const double relative : {0., 1.e-8, -1.e-8, 1.e-7})
        close(convert(211, p, std::hypot(p, pion) * (1. + relative), pion), pion, "nominal pion mass");
    for (const double mass : {0., 105.658, 300.})
        for (const double relative : {0., 1.e-8, -1.e-8})
            require(convert(211, p, std::hypot(p, mass) * (1. + relative), mass) == mass, "mass confirmed by the energy");
    require(convert(13, 1.e7, 1.e7, 0.) == 0., "massless muon");
    // A species that Geant4 does not know has no nominal mass to compare with,
    // also if the energy misses the generated one by more than the rounding: it
    // passes the mass check and is rejected because it cannot be transported.
    rejected(9900022, p, std::hypot(p, 100.) * (1. + 1.e-7), 100., "cannot transport its species (PDG ID 9900022)");
    rejected(9900022, p, p, 100000., inconsistent);
}

void ascii_input()
{
    struct Scratch {
        std::filesystem::path path = std::filesystem::temp_directory_path() /
            ("cocoa-hepmc-input-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
        Scratch() { std::filesystem::create_directory(path); }
        ~Scratch() { std::filesystem::remove_all(path); }
    } scratch;
    AsciiReader reader;
    reader.SetFileName((scratch.path / "missing.hmc").string());
    expect_error([&] { reader.Initialize(); }, "Cannot open HepMC input file");
    const auto valid = scratch.path / "valid.hmc";
    {
        HepMC::IO_GenEvent writer(valid.string(), std::ios::out);
        for (int i = 0; i < 2; ++i) {
            HepMC::GenEvent input(HepMC::Units::MEV, HepMC::Units::MM);
            input.set_event_number(i);
            vertex(input, 0.)->add_particle_out(particle(22, 1));
            writer.write_event(&input);
        }
    }
    reader.SetFileName(valid.string());
    reader.Initialize();
    for (int i = 0; i < 2; ++i) {
        std::unique_ptr<HepMC::GenEvent> event(reader.GenerateHepMCEvent());
        require(event->event_number() == i, "ASCII event order");
    }
    expect_error([&] { std::unique_ptr<HepMC::GenEvent> event(reader.GenerateHepMCEvent()); },
                 "Cannot read requested HepMC event");
    reader.SetFirstEventIndex(1);
    reader.Initialize();
    {
        std::unique_ptr<HepMC::GenEvent> event(reader.GenerateHepMCEvent());
        require(event->event_number() == 1, "ASCII first_event offset");
    }
    reader.SetFirstEventIndex(3);
    expect_error([&] { reader.Initialize(); }, "Cannot read requested HepMC event");
    reader.SetFirstEventIndex(-1);
    expect_error([&] { reader.Initialize(); }, "first_event must be non-negative");
    reader.SetFirstEventIndex(0);
    for (const auto& content : {std::string(), std::string("not a HepMC event\n")}) {
        const auto malformed = scratch.path / "malformed.hmc";
        { std::ofstream file(malformed); file << content; }
        reader.SetFileName(malformed.string());
        reader.Initialize();
        expect_error([&] { std::unique_ptr<HepMC::GenEvent> event(reader.GenerateHepMCEvent()); },
                     "Cannot read requested HepMC event");
    }
    // Truncated events: HepMC2 alone accepts an event that ends before all of
    // its particles (dropping them) and hangs if it ends before a vertex.
    {
        std::ifstream source(valid);
        std::vector<std::string> lines;
        for (std::string line; std::getline(source, line);) lines.push_back(line);
        std::vector<std::size_t> events, vertices;
        for (std::size_t i = 0; i < lines.size(); ++i) {
            if (lines[i].rfind("E ", 0) == 0) events.push_back(i);
            if (lines[i].rfind("V ", 0) == 0) vertices.push_back(i);
        }
        require(events.size() == 2 && vertices.size() == 2 && vertices[1] > events[1],
                "valid ASCII fixture layout");
        const std::size_t first_vertex = vertices[0], second_event = events[1];
        const auto truncated = scratch.path / "truncated.hmc";
        auto write_prefix = [&](std::size_t n) {
            std::ofstream file(truncated);
            for (std::size_t i = 0; i < n; ++i) file << lines[i] << "\n";
        };
        reader.SetFileName(truncated.string());
        // Ends after the vertex line, before its particle.
        write_prefix(first_vertex + 1);
        reader.Initialize();
        expect_error([&] { std::unique_ptr<HepMC::GenEvent> event(reader.GenerateHepMCEvent()); },
                     "is incomplete");
        // Ends before the first vertex.
        write_prefix(first_vertex);
        reader.Initialize();
        expect_error([&] { std::unique_ptr<HepMC::GenEvent> event(reader.GenerateHepMCEvent()); },
                     "is incomplete");
        // First event complete, second one cut after its vertex line.
        write_prefix(vertices[1] + 1);
        reader.Initialize();
        {
            std::unique_ptr<HepMC::GenEvent> event(reader.GenerateHepMCEvent());
            require(event->event_number() == 0 && event->particles_size() == 1,
                    "complete event before a truncated one");
        }
        expect_error([&] { std::unique_ptr<HepMC::GenEvent> event(reader.GenerateHepMCEvent()); },
                     "is incomplete");
        // A complete event without the closing END_EVENT_LISTING line is valid.
        write_prefix(second_event);
        reader.Initialize();
        {
            std::unique_ptr<HepMC::GenEvent> event(reader.GenerateHepMCEvent());
            require(event->event_number() == 0, "complete event without END listing");
        }
    }
    // Failure after a successful GeneratePrimaryVertex must not double-delete
    // the previously owned HepMC event during reader destruction.
    reader.SetFileName(valid.string());
    reader.SetFirstEventIndex(1);
    reader.Initialize();
    G4Event first, exhausted;
    reader.GeneratePrimaryVertex(&first);
    require(first.GetNumberOfPrimaryVertex() == 1, "ASCII primary conversion");
    expect_error([&] { reader.GeneratePrimaryVertex(&exhausted); },
                 "Cannot read requested HepMC event");
}
// Issues #168, #169 and #263: event records HepMC2 does not read, or reads with
// unsupported or conflicting units, are rejected with the event and line; the
// optional N, U, C, H and F records and every supported unit pair still work.
void ascii_records(Converter& converter, TruthRecordGraph& graph)
{
    struct Scratch {
        std::filesystem::path path = std::filesystem::temp_directory_path() /
            ("cocoa-hepmc-records-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
        Scratch() { std::filesystem::create_directory(path); }
        ~Scratch() { std::filesystem::remove_all(path); }
    } scratch;
    // tests/fixtures/photon.hmc with placeholders for the unit record and for
    // extra lines before and after the vertex.
    auto photon = [](const std::string& units, const std::string& before_vertex = "",
                     const std::string& after_vertex = "") {
        return "HepMC::Version 2.06.11\nHepMC::IO_GenEvent-START_EVENT_LISTING\n"
               "E 0 -1 -1.0 -1.0 -1.0 0 0 1 0 0 0 0\n" + units + before_vertex +
               "V -1 0 1.2e+01 2.4e+01 -3.6e+01 6.0e+01 0 2 0\n" + after_vertex +
               "P 10001 22 1.0e+04 0 0 1.0e+04 0 1 0 0 0 0\n"
               "P 10002 22 1.0e+02 0 0 1.0e+02 0 1 0 0 0 0\n"
               "HepMC::IO_GenEvent-END_EVENT_LISTING\n";
    };
    AsciiReader reader;
    int n_file = 0;
    auto read = [&](const std::string& text) {
        const auto file = scratch.path / ("case" + std::to_string(n_file++) + ".hmc");
        { std::ofstream out(file); out << text; }
        reader.SetFileName(file.string());
        reader.Initialize();
        return std::unique_ptr<HepMC::GenEvent>(reader.GenerateHepMCEvent());
    };
    auto rejected = [&](const std::string& text, const std::string& message) {
        expect_error([&] { read(text); }, message);
    };

    // #168: unsupported and conflicting units (line 4 is the U record).
    rejected(photon("U KEV MM\n"), "unsupported units 'U KEV MM' at line 4");
    rejected(photon("U MEV M\n"), "unsupported units 'U MEV M' at line 4");
    rejected(photon("U MEV\n"), "unsupported units 'U MEV' at line 4");
    rejected(photon("U MEV MM\n", "U GEV MM\n"), "repeated or misplaced U record at line 5");
    // #169: unknown lines before the first vertex made HepMC2 hang.
    rejected(photon("U MEV MM\n", "X 0\n"), "unexpected line at line 5: 'X 0'");
    rejected(photon("U MEV MM\n", "GARBAGE\n"), "unexpected line at line 5: 'GARBAGE'");
    rejected(photon("U MEV MM\n", "# comment\n"), "unexpected line at line 5: '# comment'");
    rejected(photon("U MEV MM\n", "", "# comment\n"), "unexpected line at line 6: '# comment'");
    // Optional records out of order, repeated, or after the first vertex.
    rejected(photon("U MEV MM\n", "N 1 \"0\"\n"), "repeated or misplaced N record at line 5");
    rejected(photon("U MEV MM\n", "C 1.0 0.1\nC 1.0 0.1\n"), "repeated or misplaced C record at line 6");
    // Cross sections are written to the output (#112); HepMC2 read text as 0.
    for (const char* bad : {"C\n", "C 1.0\n", "C 1.0 x\n", "C nan 0.1\n", "C 1.0 inf\n", "C 1.0 0.1 2\n", "C 1.0pb 0.1\n"})
        rejected(photon("U MEV MM\n", bad), "event 0 (line 3) has a malformed C record at line 5");
    rejected(photon("U MEV MM\n", "", "C 1.0 0.1\n"), "C record after its first vertex at line 6");
    // #263: weight names and weights that disagree made HepMC2 stall, in both
    // directions; a declared weight without its value, or values beyond the
    // declared ones, were read silently. Line 3 is the E record, 4 the N record.
    auto weighted = [&](const std::string& weights, const std::string& names) {
        std::string text = photon("U MEV MM\n");
        const std::string e = "E 0 -1 -1.0 -1.0 -1.0 0 0 1 0 0 0 0\n";
        return text.replace(text.find(e), e.size(), "E 0 -1 -1.0 -1.0 -1.0 0 0 1 0 0 " + weights + "\n" + names);
    };
    rejected(weighted("0 0", "N 1 \"nominal\"\n"),
             "event 0 (line 3) names 1 weights in its N record at line 4, but its E record lists 0");
    rejected(weighted("0 2 1.0 0.5", "N 1 \"nominal\"\n"), "names 1 weights in its N record at line 4, but its E record lists 2");
    rejected(weighted("0 1 1.0", "N 2 \"a\" \"b\"\n"), "names 2 weights in its N record at line 4, but its E record lists 1");
    rejected(weighted("0 1 1.0", "N 1 \"a\" \"b\"\n"), "malformed N record at line 4");
    rejected(weighted("0 2 1.0 0.5", "N 2 \"a\"\n"), "malformed N record at line 4");
    rejected(weighted("0 1 1.0", "N one \"a\"\n"), "malformed N record at line 4");
    rejected(weighted("0 1", ""), "it declares 1 weights, but 0 fields follow the weight count");
    rejected(weighted("0 1 1.0 2.0", ""), "it declares 1 weights, but 2 fields follow the weight count");
    rejected(weighted("2 7", ""), "fewer fields than it declares random states");
    rejected(weighted("0", ""), "no valid random-state count");
    // Review of #263: every weight must be a whole finite number (HepMC2 read
    // "foo" and "nan" as 0 and "2abc" as 2), every random state an integer.
    for (const char* bad : {"foo", "nan", "2abc", "inf", "1e999", "0x1p3"}) {
        rejected(weighted(std::string("0 1 ") + bad, ""),
                 std::string("event 0 (line 3) has a malformed E record: weight 0 '") + bad +
                 "' is not a finite number");
    }
    rejected(weighted("0 2 1.0 nan", ""), "weight 1 'nan' is not a finite number");
    rejected(weighted("1 x 1 1.0", ""), "random state 0 'x' is not an integer");
    // Equal names lost a weight; text after the last name was ignored.
    rejected(weighted("0 2 1.0 2.0", "N 2 \"a\" \"a\"\n"), "malformed N record at line 4");
    rejected(weighted("0 1 1.0", "N 1 \"a\" extra\n"), "malformed N record at line 4");
    rejected(weighted("0 1 1.0", "N 1 \"a\n"), "malformed N record at line 4");
    rejected(weighted("0 1 1.0", "N 1 a\n"), "malformed N record at line 4");
    // Counts too large for any line, also LONG_MAX (signed overflow before)
    // and beyond the range of long.
    const std::string huge = std::to_string(std::numeric_limits<long>::max());
    rejected(weighted(huge + " 1 1.0", ""), "fewer fields than it declares random states");
    rejected(weighted("0 " + huge + " 1.0", ""), "it declares " + huge + " weights, but 1 fields follow");
    rejected(weighted("0 1 1.0", "N " + huge + " \"a\"\n"), "malformed N record at line 4");
    rejected(weighted("99999999999999999999 1 1.0", ""), "no valid random-state count");
    rejected(weighted("0 99999999999999999999 1.0", ""), "no valid weight count after 0 random states");
    // Consistent weights, named or not, and random states are read.
    for (const auto& [weights, names, expected] :
         std::vector<std::tuple<std::string, std::string, std::vector<double>>>{
             {"0 1 0.25", "N 1 \"nominal\"\n", {0.25}},
             {"0 2 0.25 2.0", "N 2 \"nominal\" \"with space\"\n", {0.25, 2.0}},
             {"0 1 0.25", "", {0.25}},
             {"2 11 12 1 0.25", "", {0.25}},
             {"0 0", "N 0\n", {}},
             {"0 2 -1.5e-3 +2E2", "N 2 \"a\" \"b\"  \n", {-1.5e-3, 200.}}}) {
        auto event = read(weighted(weights, names));
        require(event->weights().size() == expected.size(), "weight count for E ... " + weights);
        for (std::size_t i = 0; i < expected.size(); ++i)
            close(event->weights()[i], expected[i], "weight " + std::to_string(i) + " for E ... " + weights);
        if (names.find("with space") != std::string::npos)
            close(event->weights()["with space"], 2.0, "named weight 'with space'");
    }
    // #265: a missing newline after the E record joins it with the U record.
    // The units were ignored and the energies wrong by a factor of 1000.
    rejected(weighted("0 0 U GEV CM", ""), "event 0 (line 3) has a malformed E record: it declares 0 weights,"
             " but 3 fields follow the weight count");
    rejected(weighted("0 0U GEV CM", ""), "no valid weight count after 0 random states");
    rejected(weighted("0 1 1.0 U GEV CM", ""), "it declares 1 weights, but 4 fields follow the weight count");
    rejected(weighted("0 1 1.0U GEV CM", ""), "it declares 1 weights, but 3 fields follow the weight count");
    rejected(weighted("2 11 12 1 0.25 U GEV CM", ""), "it declares 1 weights, but 4 fields follow the weight count");
    // #265: blank lines (empty, blanks, tabs) are ignored before and inside an event.
    const std::string valid = photon("U MEV MM\n");
    auto one_event = [&](const std::string& text, const std::string& what) {
        auto event = read(text);
        require(event->particles_size() == 2 && event->vertices_size() == 1, what + ": event content");
        expect_error([&] { reader.GenerateHepMCEvent(); }, "no further event found");
    };
    auto with_line_before = [&](const std::string& marker, const std::string& line) {
        std::string text = valid;
        return text.insert(text.find(marker), line + "\n");
    };
    for (const std::string blank : {"", " ", "   ", "\t", " \t ", " \r", "\r"})
        for (const char* marker : {"HepMC::Version", "HepMC::IO_GenEvent-START", "E 0", "U MEV", "V -1", "P 10001",
                                   "P 10002", "HepMC::IO_GenEvent-END"})
            one_event(with_line_before(marker, blank), std::string("blank line before ") + marker);
    rejected(with_line_before("E 0", "# comment"), "expected an event (E) record at line 3");
    rejected(with_line_before("E 0", " # comment"), "expected an event (E) record at line 3");
    rejected(with_line_before("E 0", "X 0"), "expected an event (E) record at line 3");
    // #265: only the version line HepMC writes separates events. Any line
    // starting with "HepMC::Version" was accepted, before and after an event.
    for (const std::string bogus : {"HepMC::VersionBogus", "HepMC::Version", "HepMC::Version ", "HepMC::Versio 2.06.11",
                                    "HepMC::VersionBogus 2.06.11", "HepMC::Version Bogus", "HepMC::Version 2.06.11 extra",
                                    "HepMC::Version 2.06.11HepMC::IO_GenEvent-START_EVENT_LISTING"}) {
        rejected(with_line_before("HepMC::IO_GenEvent-END", bogus), "event 0 (line 3) has an unexpected line at line 8: '" +
                 bogus + "'");
        rejected(with_line_before("E 0", bogus), "expected an event (E) record at line 3");
    }
    for (const char* version : {"HepMC::Version 2.06.11", "HepMC::Version 3.02.05", "HepMC::Version\t2.06.09 "}) {
        one_event(with_line_before("E 0", version), "second version line");
        one_event(with_line_before("HepMC::IO_GenEvent-END", version), "version line after the event");
    }
    {
        // Concatenated files: the version line of the second ends the first event.
        std::string open = valid;
        open.erase(open.find("HepMC::IO_GenEvent-END"));
        auto first = read(open + valid);
        std::unique_ptr<HepMC::GenEvent> second(reader.GenerateHepMCEvent());
        require(first->particles_size() == 2 && second->particles_size() == 2, "concatenated files");
    }

    // The file name and the event are part of every message.
    rejected(photon("U KEV MM\n"), "case");
    rejected(photon("U KEV MM\n"), "event 0 (line 3)");

    // Supported units give the same Geant4 primaries; a blank line inside the
    // event is ignored.
    const struct { const char* units; double p, x; } unit_cases[] = {
        {"U MEV MM\n", 1., 1.}, {"U GEV MM\n", 1.e-3, 1.}, {"U MEV CM\n", 1., 0.1}, {"U GEV CM\n", 1.e-3, 0.1}};
    for (const auto& c : unit_cases) {
        auto scale = [](double v, double f) { std::ostringstream s; s.precision(17); s << v * f; return s.str(); };
        const std::string text =
            "HepMC::IO_GenEvent-START_EVENT_LISTING\nE 0 -1 -1.0 -1.0 -1.0 0 0 1 0 0 0 0\n" +
            std::string(c.units) + "\nV -1 0 " + scale(12., c.x) + " " + scale(24., c.x) + " " +
            scale(-36., c.x) + " " + scale(60., c.x) + " 0 2 0\n" +
            "P 10001 22 " + scale(1.e4, c.p) + " 0 0 " + scale(1.e4, c.p) + " 0 1 0 0 0 0\n" +
            "P 10002 22 " + scale(1.e2, c.p) + " 0 0 " + scale(1.e2, c.p) + " 0 1 0 0 0 0\n" +
            "HepMC::IO_GenEvent-END_EVENT_LISTING\n";
        graph.clear();
        auto event = read(text);
        G4Event output;
        converter.HepMC2G4(event.get(), &output);
        require(output.GetNumberOfPrimaryVertex() == 1 &&
                output.GetPrimaryVertex()->GetNumberOfParticle() == 1,
                std::string("one primary for ") + c.units);
        auto* primary_vertex = output.GetPrimaryVertex();
        close(primary_vertex->GetX0(), 12., std::string("x for ") + c.units);
        close(primary_vertex->GetZ0(), -36., std::string("z for ") + c.units);
        close(primary_vertex->GetPrimary()->GetTotalEnergy(), 10000., std::string("energy for ") + c.units);
    }

    // HepMC2's own writer with every optional record (N, U, C, H, F) and two
    // events in one file.
    const auto full = scratch.path / "full.hmc";
    {
        HepMC::IO_GenEvent writer(full.string(), std::ios::out);
        for (int i = 0; i < 2; ++i) {
            HepMC::GenEvent input(HepMC::Units::GEV, HepMC::Units::CM);
            input.set_event_number(i);
            input.weights()["nominal"] = 1.;
            HepMC::GenCrossSection xs;
            xs.set_cross_section(1.0, 0.1);
            input.set_cross_section(xs);
            input.set_heavy_ion(HepMC::HeavyIon(1, 2, 3, 4, 5, 6, 7, 8, 9, 1.f, 2.f, 3.f, 4.f));
            input.set_pdf_info(HepMC::PdfInfo(21, 21, 0.1, 0.2, 91., 0.3, 0.4));
            vertex(input, 0.)->add_particle_out(particle(22, 1, 10.));
            writer.write_event(&input);
        }
    }
    {
        std::ifstream source(full);
        std::string text((std::istreambuf_iterator<char>(source)), std::istreambuf_iterator<char>());
        for (const char* key : {"\nN ", "\nU GEV CM", "\nC ", "\nH ", "\nF "})
            require(text.find(key) != std::string::npos, std::string("writer emitted ") + key);
    }
    reader.SetFileName(full.string());
    reader.Initialize();
    for (int i = 0; i < 2; ++i) {
        std::unique_ptr<HepMC::GenEvent> event(reader.GenerateHepMCEvent());
        require(event->event_number() == i && event->particles_size() == 1 &&
                event->cross_section() && event->heavy_ion() && event->pdf_info() &&
                event->momentum_unit() == HepMC::Units::GEV, "optional records kept");
    }
}

void vertex_finiteness(Converter& converter, TruthRecordGraph& graph)
{
    for (auto momentum_unit : {HepMC::Units::MEV, HepMC::Units::GEV}) {
        for (auto length_unit : {HepMC::Units::MM, HepMC::Units::CM}) {
            for (int coordinate = 0; coordinate < 4; ++coordinate) {
                for (double invalid : {std::numeric_limits<double>::quiet_NaN(),
                                       std::numeric_limits<double>::infinity(),
                                       -std::numeric_limits<double>::infinity()}) {
                    graph.clear();
                    HepMC::GenEvent input(HepMC::Units::MEV, HepMC::Units::MM);
                    double coordinates[] = {12., 24., -36., 60.};
                    coordinates[coordinate] = invalid;
                    auto* production = vertex(input, 0.);
                    production->set_position(HepMC::FourVector(
                        coordinates[0], coordinates[1], coordinates[2], coordinates[3]));
                    production->add_particle_out(particle(22, 1));
                    input.use_units(momentum_unit, length_unit);
                    G4Event output;
                    expect_error([&] { converter.HepMC2G4(&input, &output); },
                                 "Nonfinite HepMC vertex position/time");
                    require(output.GetNumberOfPrimaryVertex() == 0 &&
                            graph.m_final_state_particles.empty(),
                            "invalid vertex must be rejected before primary creation");
                }
            }
        }
    }
    graph.clear();
    HepMC::GenEvent input(HepMC::Units::MEV, HepMC::Units::MM);
    auto* ancestor_origin = vertex(input, 0., std::numeric_limits<double>::quiet_NaN());
    auto* ancestor = particle(310, 2);
    ancestor_origin->add_particle_out(ancestor);
    auto* decay = vertex(input, 2000.);
    decay->add_particle_in(ancestor);
    decay->add_particle_out(particle(211, 1));
    G4Event output;
    expect_error([&] { converter.HepMC2G4(&input, &output); },
                 "Nonfinite HepMC vertex position/time");
    require(output.GetNumberOfPrimaryVertex() == 0, "ancestor origin must also be checked");
}
void ancestry_graph(Converter& converter, TruthRecordGraph& graph)
{
    for (double radius : {0., 2000.}) {
        graph.clear();
        HepMC::GenEvent input(HepMC::Units::MEV, HepMC::Units::MM);
        auto* first_vertex = vertex(input, radius);
        auto* second_vertex = vertex(input, radius + 1.);
        auto* first = particle(310, 2);
        auto* second = particle(130, 2);
        first_vertex->add_particle_out(first);
        second_vertex->add_particle_in(first);
        second_vertex->add_particle_out(second);
        first_vertex->add_particle_in(second);
        first_vertex->add_particle_out(particle(22, 1));
        auto* unrelated = particle(22, 1);
        vertex(input, 25.)->add_particle_out(unrelated);
        G4Event output;
        expect_error([&] { converter.HepMC2G4(&input, &output); }, "Cyclic HepMC ancestry");
        require(output.GetNumberOfPrimaryVertex() == 0, "reject cycles before emitting primaries");
        std::vector<HepMC::GenParticle*> parents, interesting;
        std::vector<int> daughters;
        expect_error([&] { graph.add_all_moving_parents(first, parents); }, "Cyclic HepMC ancestry");
        expect_error([&] { graph.is_parent_of(first, unrelated); }, "Cyclic HepMC ancestry");
        expect_error([&] { graph.find_daughters(first, interesting, daughters); }, "Cyclic HepMC ancestry");
        if (radius > graph.m_max_radius)
            expect_error([&] { graph.simulated_ancestors(first); }, "Cyclic HepMC ancestry");
    }
    graph.clear();
    // A diamond is a valid DAG, not a cycle: both paths share an ancestor.
    HepMC::GenEvent diamond(HepMC::Units::MEV, HepMC::Units::MM);
    auto* root = particle(310, 2);
    vertex(diamond, 0.)->add_particle_out(root);
    auto* fork = vertex(diamond, 1.);
    fork->add_particle_in(root);
    auto* left = particle(111, 2);
    auto* right = particle(130, 2);
    fork->add_particle_out(left);
    fork->add_particle_out(right);
    auto* merge = vertex(diamond, 2.);
    merge->add_particle_in(left);
    merge->add_particle_in(right);
    merge->add_particle_out(particle(22, 1));
    G4Event output;
    converter.HepMC2G4(&diamond, &output);
    require(output.GetNumberOfPrimaryVertex() == 1 &&
            output.GetPrimaryVertex()->GetNumberOfParticle() == 1,
            "shared ancestors must remain valid after a cycle exception");
    graph.clear();

    HepMC::GenEvent deep(HepMC::Units::MEV, HepMC::Units::MM);
    auto* origin = vertex(deep, 2000.);
    auto* head = particle(22, 2);
    origin->add_particle_out(head);
    auto* unrelated = particle(22, 1);
    origin->add_particle_out(unrelated);
    auto* tail = head;
    for (int i = 1; i < 300; ++i) {
        auto* next_vertex = vertex(deep, 2000. + i);
        next_vertex->add_particle_in(tail);
        tail = particle(22, i == 299 ? 1 : 2);
        next_vertex->add_particle_out(tail);
    }
    G4Event rejected;
    expect_error([&] { converter.HepMC2G4(&deep, &rejected); }, "exceeds maximum depth");
    std::vector<HepMC::GenParticle*> parents, interesting;
    std::vector<int> daughters;
    expect_error([&] { graph.simulated_ancestors(tail); }, "exceeds maximum depth");
    expect_error([&] { graph.add_all_moving_parents(tail, parents); }, "exceeds maximum depth");
    expect_error([&] { graph.is_parent_of(head, unrelated); }, "exceeds maximum depth");
    expect_error([&] { graph.find_daughters(head, interesting, daughters); }, "exceeds maximum depth");
}
// Issue #48: the tracker region ends at |z| = r_inn_calo * sinh(max_eta_barrel)
// (3193.9 mm), not only at r = r_inn_calo. A K0L that Pythia decays at
// (500, 0, +-4000) mm, inside the endcap calorimeter, is started at its origin;
// one decaying exactly at the |z| boundary keeps its daughters.
void endcap_boundary(Converter& converter, TruthRecordGraph& graph)
{
    close(graph.m_max_abs_z, 1500. * std::sinh(1.5), "tracker region |z|");
    for (double z : {4000., -4000., graph.m_max_abs_z, -graph.m_max_abs_z}) {
        graph.clear();
        HepMC::GenEvent input(HepMC::Units::MEV, HepMC::Units::MM);
        auto* origin = vertex(input, 0.);
        auto* parent = particle(130, 2, 20000.);
        origin->add_particle_out(parent);
        auto* decay = new HepMC::GenVertex(HepMC::FourVector(500., 0., z, 0.));
        input.add_vertex(decay);
        decay->add_particle_in(parent);
        auto* first = particle(22, 1, 12000.);
        auto* second = particle(22, 1, 8000.);
        decay->add_particle_out(first);
        decay->add_particle_out(second);
        const bool outside = std::abs(z) > graph.m_max_abs_z;
        require(graph.produced_inside(first) == !outside, "region test at z = " + std::to_string(z));
        G4Event output;
        converter.HepMC2G4(&input, &output);
        require(output.GetNumberOfPrimaryVertex() == 1, "one vertex at z = " + std::to_string(z));
        auto* primary_vertex = output.GetPrimaryVertex();
        if (outside) {
            require(primary_vertex->GetNumberOfParticle() == 1 &&
                    primary_vertex->GetPrimary()->GetPDGcode() == 130,
                    "a decay beyond the endcap face must start the parent");
            close(primary_vertex->GetZ0(), 0., "parent origin z");
            require(graph.m_final_state_particles == std::vector<HepMC::GenParticle*>{parent},
                    "truth must hold the parent");
        } else {
            require(primary_vertex->GetNumberOfParticle() == 2, "boundary decay keeps both photons");
            close(primary_vertex->GetZ0(), z, "boundary decay z");
        }
    }
}

// Issue #48 (was #75): two photons from 100 mm meet at a vertex at r = 1600 mm.
// Both incoming branches (3 and 4 GeV) are started, in either parent order;
// before, only the first eligible parent was.
void late_multi_parent(Converter& converter, TruthRecordGraph& graph)
{
    for (bool swap : {false, true}) {
        graph.clear();
        HepMC::GenEvent input(HepMC::Units::MEV, HepMC::Units::MM);
        auto* first_origin = vertex(input, 100.);
        auto* second_origin = new HepMC::GenVertex(HepMC::FourVector(100., -100., 0., 0.));
        input.add_vertex(second_origin);
        auto* a = particle(22, 2, 3000.);
        auto* b = particle(22, 2, 4000.);
        first_origin->add_particle_out(a);
        second_origin->add_particle_out(b);
        auto* late = vertex(input, 1600.);
        late->add_particle_in(swap ? b : a);
        late->add_particle_in(swap ? a : b);
        late->add_particle_out(particle(22, 1, 3000.));
        late->add_particle_out(particle(22, 1, 4000.));
        G4Event output;
        converter.HepMC2G4(&input, &output);
        double energy = 0.;
        int count = 0;
        for (int i = 0; i < output.GetNumberOfPrimaryVertex(); ++i)
            for (auto* primary = output.GetPrimaryVertex(i)->GetPrimary(); primary; primary = primary->GetNext()) {
                energy += primary->GetTotalEnergy();
                ++count;
            }
        require(count == 2, "both incoming branches must be started (swap " + std::to_string(swap) + ")");
        close(energy, 7000., "total energy of the started branches");
        require(graph.m_final_state_particles.size() == 2 &&
                std::count(graph.m_final_state_particles.begin(), graph.m_final_state_particles.end(), a) == 1 &&
                std::count(graph.m_final_state_particles.begin(), graph.m_final_state_particles.end(), b) == 1,
                "truth must hold both parents once");
    }
}

// Issue #48 (was #27): repeated split/rejoin vertices (one particle -> two ->
// one, 40 times) are a valid DAG with 2^40 paths. Every traversal must visit
// each particle once; before, the ancestry, descendant and daughter searches
// followed every path (16.8 million daughter entries at 24 levels). CTest's
// 30 s timeout is the bound.
void shared_ancestry(Converter& converter, TruthRecordGraph& graph)
{
    constexpr int levels = 40;
    // moving: distinct vertex positions, so every particle is a truth node;
    // static: the intermediate particles do not move and are searched through;
    // late: the DAG lies beyond the tracker radius and is replaced by its root.
    for (const std::string mode : {"moving", "static", "late"}) {
        graph.clear();
        HepMC::GenEvent input(HepMC::Units::MEV, HepMC::Units::MM);
        auto* root = particle(22, 2, 10000.);
        vertex(input, 0.)->add_particle_out(root);
        auto* current = root;
        std::vector<HepMC::GenParticle*> middle;
        for (int i = 0; i < levels; ++i) {
            const double x = mode == "moving" ? 10. + 2 * i : mode == "static" ? 10. : 2000. + 2 * i;
            auto* split = vertex(input, x);
            auto* join = vertex(input, mode == "moving" || mode == "late" ? x + 1. : x);
            split->add_particle_in(current);
            for (int j = 0; j < 2; ++j) {
                auto* child = particle(22, 2, 5000.);
                split->add_particle_out(child);
                join->add_particle_in(child);
                middle.push_back(child);
            }
            current = particle(22, i + 1 == levels ? 1 : 2, 10000.);
            join->add_particle_out(current);
        }
        const auto start = std::chrono::steady_clock::now();
        G4Event output;
        converter.HepMC2G4(&input, &output);
        require(graph.is_parent_of(root, current) && !graph.is_parent_of(middle[0], middle[1]),
                mode + ": descendant search");
        std::vector<HepMC::GenParticle*> parents;
        graph.add_all_moving_parents(current, parents);
        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        require(output.GetNumberOfPrimaryVertex() == 1 &&
                output.GetPrimaryVertex()->GetNumberOfParticle() == 1,
                mode + ": one primary");
        require(graph.m_final_state_particles.size() == 1 &&
                graph.m_final_state_particles.front() == (mode == "late" ? root : current),
                mode + ": selected particle");
        if (mode == "moving")
            require(parents.size() == 3 * levels, "moving: every ancestor is a node");
        std::cout << mode << ": " << levels << " split/rejoin levels in " << seconds << " s\n";
    }
}

// PDG code and production x of every primary, in order.
using Primaries = std::vector<std::pair<int, double>>;
Primaries primaries(const G4Event& event)
{
    Primaries result;
    for (int i = 0; i < event.GetNumberOfPrimaryVertex(); ++i)
        for (auto* primary = event.GetPrimaryVertex(i)->GetPrimary(); primary; primary = primary->GetNext())
            result.push_back({primary->GetPDGcode(), event.GetPrimaryVertex(i)->GetX0()});
    std::sort(result.begin(), result.end());
    return result;
}

// A chain of decays: each particle leaves a vertex at x and enters the next
// one; the last particles are the final state.
struct Decay { double x; std::vector<std::pair<int, double>> out; };
void build(HepMC::GenEvent& event, const std::vector<Decay>& chain)
{
    HepMC::GenParticle* parent = nullptr;
    for (std::size_t i = 0; i < chain.size(); ++i) {
        auto* production = vertex(event, chain[i].x);
        if (parent) production->add_particle_in(parent);
        for (std::size_t j = 0; j < chain[i].out.size(); ++j) {
            const bool decays = j == 0 && i + 1 < chain.size();
            auto* next = particle(chain[i].out[j].first, decays ? 2 : 1, chain[i].out[j].second);
            production->add_particle_out(next);
            if (j == 0) parent = next;
        }
    }
}

// Issue #61: a species that Geant4 cannot start is replaced by its decay
// products; a final-state particle of such a species stops the run.
void unknown_species(Converter& converter, TruthRecordGraph& graph)
{
    constexpr int chi = 1000022, heavy = 9900015;
    const auto convert = [&](const std::vector<Decay>& chain) {
        graph.clear();
        HepMC::GenEvent input(HepMC::Units::MEV, HepMC::Units::MM);
        input.set_event_number(17);
        build(input, chain);
        G4Event output;
        converter.HepMC2G4(&input, &output);
        const Primaries result = primaries(output);
        require(result.size() == graph.m_final_state_particles.size(), "truth has every primary");
        std::vector<int> truth, emitted;
        for (const auto* p : graph.m_final_state_particles) truth.push_back(p->pdg_id());
        for (const auto& p : result) emitted.push_back(p.first);
        std::sort(truth.begin(), truth.end());
        require(truth == emitted, "truth species");
        return result;
    };
    const auto expect = [&](const std::string& what, const std::vector<Decay>& chain, const Primaries& expected) {
        const Primaries result = convert(chain);
        std::string text;
        for (const auto& p : result) text += " " + std::to_string(p.first) + "@" + std::to_string(p.second);
        require(result == expected, what + ": started" + text);
    };
    // The example of the issue; before, the photons were missing.
    expect("late photons", {{0., {{chi, 20000.}}}, {2000., {{22, 12000.}, {22, 8000.}}}}, {{22, 2000.}, {22, 2000.}});
    expect("photon below the cut", {{0., {{chi, 20000.}}}, {2000., {{22, 12000.}, {22, 100.}}}}, {{22, 2000.}});
    expect("decay in the tracker", {{0., {{chi, 20000.}}}, {100., {{22, 12000.}}}}, {{22, 100.}});
    // The first product that Geant4 can transport and decay is started, once.
    expect("late K0S", {{0., {{heavy, 20000.}}}, {1800., {{310, 19000.}}}, {1900., {{211, 9000.}, {-211, 9000.}}}},
           {{310, 1800.}});
    expect("late pion", {{0., {{heavy, 20000.}}}, {1800., {{211, 19000.}}}, {1900., {{-13, 9000.}, {14, 9000.}}}},
           {{211, 1800.}});
    // Resonances and B mesons (no decay channels in Geant4) are followed further.
    expect("late rho", {{0., {{heavy, 20000.}}}, {1800., {{113, 19000.}}}, {1800., {{211, 9000.}, {-211, 9000.}}}},
           {{-211, 1800.}, {211, 1800.}});
    expect("late B0", {{0., {{heavy, 20000.}}}, {1800., {{511, 19000.}}}, {1801., {{211, 9000.}, {-211, 9000.}}}},
           {{-211, 1801.}, {211, 1801.}});
    expect("two unknown", {{0., {{heavy, 20000.}}}, {1700., {{chi, 19000.}}}, {1800., {{22, 9000.}}}}, {{22, 1800.}});
    expect("known before unknown", {{0., {{130, 20000.}}}, {1700., {{chi, 19000.}}}, {1800., {{22, 9000.}}}}, {{130, 0.}});
    expect("unknown final state of a known ancestor", {{0., {{130, 20000.}}}, {1700., {{chi, 19000.}}}}, {{130, 0.}});
    // A neutrino is known and never started.
    expect("late neutrino", {{0., {{heavy, 20000.}}}, {1700., {{14, 9000.}, {22, 9000.}}}}, {{22, 1700.}});
    // Nothing to start: before, the particle was missing without a message.
    for (const std::vector<Decay>& chain : std::vector<std::vector<Decay>>{
             {{0., {{heavy, 5000.}}}}, {{0., {{22, 5000.}, {heavy, 5000.}}}}, {{0., {{-heavy, 5000.}}}},
             {{0., {{chi, 9000.}}}, {2000., {{heavy, 5000.}}}}, {{0., {{1, 5000.}}}}})
        expect_error([&] { convert(chain); }, "HepMC event 17: final-state particle");
    expect_error([&] { convert({{0., {{-heavy, 5000.}}}}); }, "cannot transport its species (PDG ID -9900015)");
    expect("cut away", {{0., {{22, 5000.}, {heavy, 100.}}}}, {{22, 0.}});
    // A nucleus that Geant4 has not created yet, and its light siblings.
    constexpr int carbon = 1000060120, alpha = 1000020040;
    require(!G4ParticleTable::GetParticleTable()->FindParticle(carbon), "carbon exists before the test");
    expect("nuclei", {{0., {{carbon, 20000.}, {alpha, 9000.}}}}, {{alpha, 0.}, {carbon, 0.}});
    expect("late nucleus", {{0., {{heavy, 20000.}}}, {1800., {{1000080160, 9000.}}}}, {{1000080160, 1800.}});
    expect("ancestor nucleus", {{0., {{1000070140, 20000.}}}, {1800., {{22, 9000.}}}}, {{1000070140, 0.}});
    for (const int invalid : {-carbon, 1000000010, 1000120060, 1000010010, 2000060120})
        expect_error([&] { convert({{0., {{invalid, 20000.}}}}); }, "cannot transport its species");
    // The replaced species are remembered (warning once per run).
    require(graph.run_summary.replaced_species == std::set<int>{chi, heavy}, "replaced species");

    // Late vertex of a known and an unknown particle, in both orders: the known
    // one is started; starting the products too would simulate them twice.
    for (const bool swap : {false, true}) {
        graph.clear();
        HepMC::GenEvent input(HepMC::Units::MEV, HepMC::Units::MM);
        auto* known = particle(130, 2, 9000.);
        auto* unknown = particle(chi, 2, 9000.);
        vertex(input, 0.)->add_particle_out(known);
        vertex(input, 10.)->add_particle_out(unknown);
        auto* late = vertex(input, 1800.);
        late->add_particle_in(swap ? unknown : known);
        late->add_particle_in(swap ? known : unknown);
        late->add_particle_out(particle(22, 1, 8000.));
        G4Event output;
        converter.HepMC2G4(&input, &output);
        require(primaries(output) == Primaries{{130, 0.}}, "known and unknown parents");
    }
    // Two products that rejoin: the second path uses the result of the first.
    graph.clear();
    HepMC::GenEvent input(HepMC::Units::MEV, HepMC::Units::MM);
    auto* source = particle(chi, 2, 20000.);
    vertex(input, 0.)->add_particle_out(source);
    auto* shared = particle(heavy, 2, 20000.);
    auto* first = vertex(input, 1600.);
    first->add_particle_in(source);
    first->add_particle_out(shared);
    auto* split = vertex(input, 1700.);
    split->add_particle_in(shared);
    auto* joined = vertex(input, 1800.);
    for (int i = 0; i < 2; ++i) {
        auto* branch = particle(heavy, 2, 9000.);
        split->add_particle_out(branch);
        joined->add_particle_in(branch);
    }
    joined->add_particle_out(particle(22, 1, 9000.));
    joined->add_particle_out(particle(22, 1, 8000.));
    G4Event output;
    converter.HepMC2G4(&input, &output);
    require(primaries(output) == Primaries{{22, 1800.}, {22, 1800.}}, "products after a rejoined chain");
}

struct Counters { int n_final, n_dropped, n_lost, event_number; float e_final, e_dropped, e_lost;
                  std::vector<double> weights; double cross_section, error; };
Counters counters(TruthRecordGraph& graph)
{
    TTree tree("counters", "counters");
    tree.SetDirectory(nullptr);
    graph.set_tree_branches(&tree);
    graph.set_generator_branches(&tree);
    tree.Fill();
    Counters c{};
    std::vector<double>* weights = nullptr;
    tree.SetBranchAddress("gen_n_final", &c.n_final);
    tree.SetBranchAddress("gen_n_dropped", &c.n_dropped);
    tree.SetBranchAddress("gen_n_lost", &c.n_lost);
    tree.SetBranchAddress("gen_e_final", &c.e_final);
    tree.SetBranchAddress("gen_e_dropped", &c.e_dropped);
    tree.SetBranchAddress("gen_e_lost", &c.e_lost);
    tree.SetBranchAddress("gen_event_number", &c.event_number);
    tree.SetBranchAddress("gen_weights", &weights);
    tree.SetBranchAddress("gen_cross_section_pb", &c.cross_section);
    tree.SetBranchAddress("gen_cross_section_error_pb", &c.error);
    tree.GetEntry(0);
    c.weights = *weights;
    tree.ResetBranchAddresses();
    return c;
}

// Issue #61: a particle without a start is skipped and counted. Before, it
// stopped the run, or was missing without a count outside the world.
void lost_particles(Converter& converter, TruthRecordGraph& graph)
{
    graph.run_summary = {};
    const auto convert = [&](const std::string& what, const std::vector<std::vector<Decay>>& chains, int n_final,
                             int n_dropped, int n_lost, double e_lost, const Primaries& expected) {
        graph.clear();
        HepMC::GenEvent input(HepMC::Units::MEV, HepMC::Units::MM);
        for (const auto& chain : chains) build(input, chain);
        G4Event output;
        converter.HepMC2G4(&input, &output);
        const Counters c = counters(graph);
        require(primaries(output) == expected, what + ": primaries");
        require(c.n_final == n_final && c.n_dropped == n_dropped && c.n_lost == n_lost,
                what + ": counts " + std::to_string(c.n_final) + " " + std::to_string(c.n_dropped) + " " + std::to_string(c.n_lost));
        close(c.e_lost, e_lost, what + ": lost energy");
    };
    const std::vector<Decay> good = {{0., {{22, 5000.}}}};
    const Primaries photon = {{22, 0.}};
    convert("nothing lost", {good}, 1, 0, 0, 0., photon);
    // The orphan Z of the issue, and an orphan final-state photon.
    convert("orphan Z", {{{1600., {{23, 9000.}}}, {1600., {{22, 7000.}}}}, good}, 2, 0, 1, 7000., photon);
    convert("orphan photon", {good, {{1600., {{22, 7000.}}}}}, 2, 0, 1, 7000., photon);
    convert("two orphans", {{{1600., {{22, 7000.}, {22, 3000.}, {22, 100.}}}}}, 3, 1, 2, 10000., {});
    convert("orphan neutrino", {{{1600., {{14, 7000.}}}}, good}, 1, 0, 0, 0., photon);
    // An unknown orphan is lost, not an error: its species does not matter.
    convert("unknown orphan", {{{1600., {{9900015, 7000.}}}}, good}, 2, 0, 1, 7000., photon);
    // Invisible particles that Geant4 does not know: prompt, with the opposite
    // sign, below the cut and from a late decay. They stay in the truth graph.
    const std::vector<Decay> late = {{0., {{1000023, 20000.}}}, {2000., {{1000022, 9000.}, {22, 7000.}}}};
    convert("invisible", {{{0., {{1000022, 3000.}}}}, good}, 2, 0, 1, 3000., photon);
    require(std::any_of(graph.m_interesting_particles.begin(), graph.m_interesting_particles.end(),
                        [](const auto* p) { return p->pdg_id() == 1000022; }), "neutralino in the truth graph");
    convert("invisible antiparticle", {{{0., {{-1000012, 3000.}, {52, 1000.}}}}, good}, 3, 0, 2, 4000., photon);
    convert("invisible below the cut", {{{0., {{1000022, 100.}}}}, good}, 2, 1, 0, 0., photon);
    convert("invisible from a late decay", {late}, 2, 0, 1, 9000., {{22, 2000.}});
    require(graph.run_summary.invisible_species == std::set<int>{-1000012, 52, 1000022}, "invisible species");
    // Only a neutrino could be started: a muon from a neutrino interaction.
    convert("muon of a neutrino", {{{0., {{14, 9000.}}}, {1600., {{22, 7000.}}}}, good}, 2, 0, 1, 7000., photon);
    // Decay products of an unknown particle outside the world (5000 mm).
    convert("decay outside the world", {{{0., {{1000022, 9000.}}}, {6000., {{22, 7000.}}}}, good}, 2, 0, 1, 7000., photon);
    require(graph.run_summary.n_lost == 11, "run total: " + std::to_string(graph.run_summary.n_lost));
    close(graph.run_summary.e_lost, 61000., "run energy total");
    // Outside the world, started directly.
    const float radius = graph.m_max_radius;
    graph.m_max_radius = 10000.;
    convert("outside the world", {{{6000., {{22, 7000.}}}}, good}, 2, 0, 1, 7000., photon);
    graph.m_max_radius = radius;
}

// K+ -> mu+ nu beyond the calorimeter radius (comment in #47): only the neutrino
// passes the pT cut. The K+ crossed the detector, so it is started; the counters
// describe visible final-state particles only.
void neutrino_ancestor(Converter& converter, TruthRecordGraph& graph)
{
    const auto convert = [&](double pt_min) {
        graph.clear();
        Config_reader_var::GetInstance().fiducial_cuts.pt_min = pt_min;
        HepMC::GenEvent input(HepMC::Units::MEV, HepMC::Units::MM);
        build(input, {{0., {{321, 2000.}}}, {1700., {{-13, 63.}, {14, 1937.}}}});
        G4Event output;
        converter.HepMC2G4(&input, &output);
        const Counters c = counters(graph);
        require(c.n_final == 1 && c.n_dropped == 1 && c.n_lost == 0, "counters ignore the neutrino");
        return primaries(output);
    };
    require(convert(1.) == Primaries{{321, 0.}}, "K+ started for its neutrino");
    require(convert(2.).empty(), "no K+ if the neutrino fails the cut");
}

// Issue #112: weights, event number and cross section of the generator event.
void generator_weights(Converter& converter, TruthRecordGraph& graph)
{
    using Weights = std::vector<std::pair<std::string, double>>;
    const auto convert = [&](int number, const Weights& weights, bool cross_section = false) {
        graph.clear();
        HepMC::GenEvent input(HepMC::Units::GEV, HepMC::Units::MM);
        input.set_event_number(number);
        for (const auto& w : weights) {
            if (w.first.empty()) input.weights().push_back(w.second);
            else input.weights()[w.first] = w.second;
        }
        if (cross_section) {
            HepMC::GenCrossSection value;
            value.set_cross_section(100., 2.);
            input.set_cross_section(value);
        }
        build(input, {{0., {{22, 50.}}}});
        G4Event output;
        converter.HepMC2G4(&input, &output);
        return counters(graph);
    };
    const auto names = [&] { return graph.run_summary.weight_names; };
    graph.run_summary = {};
    Counters c = convert(701, {{"nominal", 1.}, {"scale_up", 2.}}, true);
    require(c.event_number == 701 && c.weights == std::vector<double>{1., 2.} && c.cross_section == 100. && c.error == 2.,
            "first weighted event");
    c = convert(1703, {{"nominal", -0.5}, {"scale_up", 1.e-300}});
    require(c.event_number == 1703 && c.weights == std::vector<double>{-0.5, 1.e-300}, "signed weight in double precision");
    require(std::isnan(c.cross_section) && std::isnan(c.error), "no cross section left from the event before");
    require(names() == std::vector<std::string>{"nominal", "scale_up"}, "weight names");
    // Other names, order or number of weights: the values could not be assigned.
    for (const Weights& other : std::vector<Weights>{{{"scale_up", 2.}, {"nominal", 1.}}, {{"nominal", 1.}}, {},
                                                     {{"nominal", 1.}, {"scale_down", 2.}}, {{"", 1.}, {"", 2.}},
                                                     {{"nominal", 1.}, {"scale_up", 2.}, {"x", 3.}}})
        expect_error([&] { convert(5, other); }, "HepMC event 5 has " + std::to_string(other.size()) + " weights");
    // Without names HepMC numbers the weights; without weights there are none.
    graph.run_summary = {};
    require(convert(0, {{"", 0.25}, {"", 4.}}).weights == std::vector<double>{0.25, 4.} &&
            names() == std::vector<std::string>{"0", "1"}, "weights without names");
    graph.run_summary = {};
    require(convert(0, {}).weights.empty() && names().empty(), "no weights");
    expect_error([&] { convert(1, {{"nominal", 1.}}); }, "but the first event of the run has 0 weights");
    graph.clear();
    c = counters(graph);
    require(c.event_number == -1 && c.weights.empty() && std::isnan(c.cross_section), "values without a generator event");
}
} // namespace

int main(int argc, char** argv)
{
    try {
        require(argc == 2, "usage: test_hepmc_conversion CASE");
        auto& config = Config_reader_var::GetInstance();
        config.fiducial_cuts.pt_min = 0.5;
        config.fiducial_cuts.eta_max = 3.;
        config.fiducial_cuts.dR_cut = -1.;
        config.Save_truth_particle_graph = true;
        G4Gamma::Definition();
        G4MesonConstructor().ConstructParticle();
        G4LeptonConstructor().ConstructParticle();
        G4BaryonConstructor().ConstructParticle();
        G4ShortLivedConstructor().ConstructParticle();
        // Geant4 creates heavier nuclei only for a GenericIon with a process manager.
        G4IonConstructor().ConstructParticle();
        G4GenericIon::Definition()->SetProcessManager(new G4ProcessManager(G4GenericIon::Definition()));
        G4ParticleTable::GetParticleTable()->SetReadiness(true);
        auto* material = G4NistManager::Instance()->FindOrBuildMaterial("G4_Galactic");
        auto* logical = new G4LogicalVolume(new G4Box("world", 5000., 5000., 5000.),
                                           material, "world");
        auto* world = new G4PVPlacement(nullptr, {}, logical, "world", nullptr, false, 0);
        G4TransportationManager::GetTransportationManager()
            ->GetNavigatorForTracking()->SetWorldVolume(world);
        Converter converter;
        auto& graph = TruthRecordGraph::GetInstance();
        const std::string name = argv[1];
        if (name == "units") units(converter, graph);
        else if (name == "ancestor") ancestor(converter, graph);
        else if (name == "shared_ancestor") shared_ancestor(converter, graph);
        else if (name == "world_boundary") world_boundary(converter, graph);
        else if (name == "grouping") grouping(converter, graph);
        else if (name == "ancestor_boundary") ancestor_boundary(converter, graph);
        else if (name == "ancestor_multiple_parents") ancestor_multiple_parents(converter, graph);
        else if (name == "ancestor_without_origin") ancestor_without_origin(converter, graph);
        else if (name == "angular_order") angular_order(converter, graph);
        else if (name == "overlapping_family") overlapping_family(converter, graph);
        else if (name == "generated_mass") generated_mass(converter, graph);
        else if (name == "mass_limits") mass_limits(converter, graph);
        else if (name == "ascii_input") ascii_input();
        else if (name == "ascii_records") ascii_records(converter, graph);
        else if (name == "vertex_finiteness") vertex_finiteness(converter, graph);
        else if (name == "ancestry_graph") ancestry_graph(converter, graph);
        else if (name == "endcap_boundary") endcap_boundary(converter, graph);
        else if (name == "late_multi_parent") late_multi_parent(converter, graph);
        else if (name == "shared_ancestry") shared_ancestry(converter, graph);
        else if (name == "unknown_species") unknown_species(converter, graph);
        else if (name == "lost_particles") lost_particles(converter, graph);
        else if (name == "neutrino_ancestor") neutrino_ancestor(converter, graph);
        else if (name == "generator_weights") generator_weights(converter, graph);
        else throw std::runtime_error("unknown test case: " + name);
        graph.clear();
        std::cout << "PASS " << name << '\n';
    } catch (const std::exception& error) {
        std::cerr << "FAIL: " << error.what() << '\n';
        return 1;
    }
}

#include "HepMCG4Interface.hh"

#include "G4Box.hh"
#include "G4Event.hh"
#include "G4Gamma.hh"
#include "G4LogicalVolume.hh"
#include "G4MesonConstructor.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4PhysicalConstants.hh"
#include "G4ParticleTable.hh"
#include "G4PrimaryParticle.hh"
#include "G4PrimaryVertex.hh"
#include "G4TransportationManager.hh"

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
class Converter : public HepMCG4Interface {
public:
    using HepMCG4Interface::HepMC2G4;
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
    return new HepMC::GenParticle(HepMC::FourVector(px, 0., 0., std::abs(px)),
                                   pdg, status);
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
    require(graph.check_prod_location(parent) == parent,
            "particle exactly on the radius is directly accepted");
    require(graph.check_prod_location(daughter) == parent,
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
    require(graph.check_prod_location(daughter) == second_parent,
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
    require(graph.check_prod_location(daughter) == nullptr,
            "missing ancestor origins must return failure without crashing");
    require(graph.check_prod_location(beam) == nullptr &&
            graph.find_next_level_parent(beam) == nullptr &&
            std::isinf(graph.prod_radius(beam)),
            "missing production positions must not be interpreted as the origin");
    require(graph.check_prod_location(nullptr) == nullptr &&
            graph.find_next_level_parent(nullptr) == nullptr &&
            std::isinf(graph.prod_radius(nullptr)),
            "null particles must not be dereferenced");

    // A missing origin on the first parent must not hide another valid branch.
    auto* origin = vertex(input, 25.);
    auto* valid_parent = particle(130, 2);
    origin->add_particle_out(valid_parent);
    production->add_particle_in(valid_parent);
    require(graph.check_prod_location(daughter) == valid_parent,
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
} // namespace

int main(int argc, char** argv)
{
    try {
        require(argc == 2, "usage: test_hepmc_conversion CASE");
        auto& config = Config_reader_var::GetInstance();
        config.fiducial_cuts.pt_min = 0.5;
        config.fiducial_cuts.eta_max = 3.;
        config.fiducial_cuts.dR_cut = -1.;
        G4Gamma::Definition();
        G4MesonConstructor().ConstructParticle();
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
        else throw std::runtime_error("unknown test case: " + name);
        graph.clear();
        std::cout << "PASS " << name << '\n';
    } catch (const std::exception& error) {
        std::cerr << "FAIL: " << error.what() << '\n';
        return 1;
    }
}

// Particle flow without events (issue #32). Run from the COCOA source directory,
// which has the default configuration and the templates.
#include "Cell_var.hh"
#include "Config_reader_func.hh"
#include "Config_reader_var.hh"
#include "Debug_Particle_Flow_data.hh"
#include "Debug_Particle_Flow_func.hh"
#include "Particle_flow_func.hh"

#include "TTree.h"

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace
{
int failures = 0;
void require(bool condition, const std::string &message)
{
    if (condition) return;
    std::cerr << "FAIL: " << message << '\n';
    ++failures;
}
bool close(double a, double b, double tolerance) { return std::fabs(a - b) <= tolerance; }

const Config_reader_var &config() { return Config_reader_var::GetInstance(); }
const Geometry_definition &geometry() { return config().low_resolution; }

Track_struct make_track(int pdgcode, double momentum, double eta, double phi)
{
    Track_struct track;
    track.pdgcode = pdgcode;
    track.charge = pdgcode == 11 ? -1 : 1;
    track.nFinal_State_Particles = 0;
    track.position_in_list = 0;
    track.energy = track.absmom = track.p_perigee = track.energy_perigee = momentum;
    track.pt = track.pt_perigee = momentum / std::cosh(eta);
    track.px = track.py = track.pz = track.px_perigee = track.py_perigee = track.pz_perigee = 0;
    track.eta.assign(geometry().kNLayers, eta);
    track.phi.assign(geometry().kNLayers, phi);
    track.Is_track_reconstracted = track.Is_inside_R = track.Is_reach_calorimeter = true;
    return track;
}

Cell make_cell(int layer, int eta_index, int phi_index, float energy, int label)
{
    Cell cell;
    cell.set_indexes(layer, eta_index, phi_index, false);
    cell.add_charge_energy(energy);
    cell.set_label(label);
    return cell;
}

Topo_clust make_cluster(int label, float energy, float eta, float phi)
{
    Topo_clust cluster(label, geometry());
    cluster.total_energy = energy;
    cluster.eta_com = eta;
    cluster.phi_com = phi;
    cluster.sigma_eta = cluster.sigma_phi = 0.05;
    return cluster;
}

// Integral of a Gaussian around 0 over [low, high].
double fraction(double low, double high, double sigma)
{
    return 0.5 * (std::erf(high / (std::sqrt(2.) * sigma)) - std::erf(low / (std::sqrt(2.) * sigma)));
}

void test_cell_weight()
{
    const double sigma = config().particle_flow.Moliere_radius;
    const double deta = geometry().layer_deta_flatten.at(0), dphi = geometry().layer_dphi_flatten.at(0);
    const int n_phi = geometry().number_of_pixels_flatten.at(0), middle = n_phi / 2;

    Cell cell = make_cell(0, middle, 0, 1000, 1);
    const double eta = 0.5 * ((double)cell.get_abs_min_eta() + cell.get_abs_max_eta()), phi = cell.get_phi_pos();
    // Track positions relative to the cell centre, in cell widths: centre, inside,
    // on an edge, outside.
    for (double x : {0., 0.3, -0.3, 0.5, -0.5, 1.2, -1.2})
        for (double y : {0., 0.3, -0.3, 0.5, -0.5, 1.2, -1.2})
        {
            const double expected = fraction((-0.5 - x) * deta, (0.5 - x) * deta, sigma) * fraction((-0.5 - y) * dphi, (0.5 - y) * dphi, sigma);
            for (double turn : {0., 2 * M_PI, -2 * M_PI})
                require(close(Particle_flow_func::cell_weight(cell, eta + x * deta, phi + y * dphi + turn, sigma), expected, 1e-5),
                        "cell weight at " + std::to_string(x) + ", " + std::to_string(y));
        }

    // The weights of all cells around a track add up to 1, also at phi = 0 and
    // +-pi, where the cell or the track phi jumps.
    for (double track_phi : {0., 0.001, -0.001, 1., -1., M_PI - 0.001, -M_PI + 0.001, M_PI, -M_PI})
    {
        double sum = 0;
        for (int ieta = middle - 40; ieta < middle + 40; ++ieta)
            for (int iphi = 0; iphi < n_phi; ++iphi)
            {
                Cell other = make_cell(0, ieta, iphi, 1000, 1);
                const double weight = Particle_flow_func::cell_weight(other, 0.004, track_phi, sigma);
                require(weight >= 0, "negative cell weight");
                sum += weight;
            }
        require(close(sum, 1, 1e-4), "weights add up to " + std::to_string(sum) + " at phi " + std::to_string(track_phi));
    }
}

void test_lhed()
{
    const double sigma = config().particle_flow.Moliere_radius;
    const int middle = geometry().number_of_pixels_flatten.at(0) / 2;
    for (int phi_index : {0, middle - 1, middle})
    {
        Cell cell = make_cell(0, middle, phi_index, 1000, 1);
        Track_struct track = make_track(211, 10000, cell.get_eta_pos(), cell.get_phi_pos());
        track.index_of_closest_topoclusters = {1};
        std::vector<Cell *> cells = {&cell};
        require(Particle_flow_func::LHED(track, geometry(), cells) == 0, "one cell in layer 0 around the track is not LHED 0");
        const double expected = 1000 / Particle_flow_func::cell_volume(cell, geometry()) *
                                std::erf(geometry().layer_deta_flatten.at(0) / (2 * std::sqrt(2.) * sigma)) *
                                std::erf(geometry().layer_dphi_flatten.at(0) / (2 * std::sqrt(2.) * sigma));
        require(expected > 0 && close(cell.get_energy_dencity() / expected, 1, 1e-3),
                "energy density " + std::to_string(cell.get_energy_dencity()) + " instead of " + std::to_string(expected));
    }
    // One cell per layer around the track, almost all energy in one of them.
    const int n_ecal = geometry().layer_deta_ECAL.size();
    for (int layer = 0; layer < n_ecal; ++layer)
    {
        std::vector<Cell> cells;
        for (int i = 0; i < n_ecal; ++i)
        {
            const int n = geometry().number_of_pixels_flatten.at(i);
            cells.push_back(make_cell(i, n / 2, 0, i == layer ? 1e6 : 1, 1));
        }
        std::vector<Cell *> pointers;
        for (Cell &cell : cells) pointers.push_back(&cell);
        Track_struct track = make_track(211, 10000, cells.at(layer).get_eta_pos(), cells.at(layer).get_phi_pos());
        track.index_of_closest_topoclusters = {1};
        require(Particle_flow_func::LHED(track, geometry(), pointers) == layer, "LHED for energy in layer " + std::to_string(layer));
    }
}

// An electron matched to a cluster gives it its charge.
bool matches(double momentum, double r_prime)
{
    std::vector<Track_struct> tracks = {make_track(11, momentum, 0.1, 1.0)};
    std::vector<Topo_clust> clusters = {make_cluster(1, momentum, 0.1, 1.0 + 0.05 * r_prime)};
    std::vector<Cell *> cells;
    std::vector<Particle_flow_var> objects;
    Particle_flow_func(tracks, clusters, cells, objects, geometry(), config().particle_flow);
    require(objects.size() == 1, "one electron and one cluster give one object");
    return objects.size() == 1 && objects.front().charge != 0;
}

void test_threshold()
{
    // Edges 2000 and 5000 MeV, thresholds 2.4, 1.25, 0.8; an edge belongs to the bin below.
    const std::vector<std::pair<double, double>> cases = {
        {500, 2.4}, {1500, 2.4}, {2000, 2.4}, {2001, 1.25}, {5000, 1.25}, {5001, 0.8}, {50000, 0.8}};
    for (const auto &[momentum, threshold] : cases)
    {
        require(matches(momentum, threshold - 0.05), std::to_string(momentum) + " MeV: no match just below the threshold");
        require(!matches(momentum, threshold + 0.05), std::to_string(momentum) + " MeV: match just above the threshold");
    }
}

// Values of the template output for pions 0 and 1 in the given order, with one
// cluster of 25 % and 75 % of the momentum and one cell in ECAL layer 0 and 2.
void template_event(Debug_Particle_Flow_data &data, const std::vector<int> &pions)
{
    std::vector<Track_struct> tracks;
    std::vector<Topo_clust> clusters;
    std::vector<Cell> cells;
    cells.reserve(2);
    for (int key : {0, 1})
    {
        const int layer = 2 * key, n = geometry().number_of_pixels_flatten.at(layer);
        cells.push_back(make_cell(layer, n / 2, key * n / 4, 1000, key + 1));
        clusters.push_back(make_cluster(key + 1, key == 0 ? 2500 : 15000, cells.back().get_eta_pos(), cells.back().get_phi_pos()));
    }
    for (int key : pions)
    {
        tracks.push_back(make_track(211, key == 0 ? 10000 : 20000, cells.at(key).get_eta_pos(), cells.at(key).get_phi_pos()));
        tracks.back().nFinal_State_Particles = tracks.back().position_in_list = key;
        Particle_dep_in_cell deposit;
        deposit.particle_pos_in_true_list = key;
        deposit.PDG_ID = 211;
        deposit.Energy = 0.9 * tracks.back().energy;
        cells.at(key).add_particle(deposit);
    }
    std::vector<Cell *> pointers = {&cells.at(0), &cells.at(1)};
    data.clear();
    Debug_Particle_Flow_func(tracks, clusters, pointers, data, geometry(), config().particle_flow, "PFlow_debug_E_p_template");
    data.fill_var();
}

void test_template_output()
{
    const int failures_before = failures;
    Config_reader_var::GetInstance().Type_of_running = "PFlow_debug_E_p_template";
    TTree tree("Out_Tree", "");
    tree.SetDirectory(nullptr);
    Debug_Particle_Flow_data data;
    data.set_tree_branches(&tree, "PFlow_debug_E_p_template");
    const std::vector<std::vector<int>> events = {{0}, {0, 1}, {1, 0}, {}, {1}};
    for (const auto &event : events)
    {
        template_event(data, event);
        tree.Fill();
    }
    std::vector<int> *index = nullptr, *lhed = nullptr;
    std::vector<float> *ratio = nullptr;
    require(tree.SetBranchAddress("pion_in_tracks_list", &index) >= 0, "type of pion_in_tracks_list");
    require(tree.SetBranchAddress("E_div_p_template", &ratio) >= 0, "type of E_div_p_template");
    require(tree.SetBranchAddress("LHED", &lhed) >= 0, "type of LHED");
    if (failures > failures_before) return; // the branches cannot be read
    for (size_t i = 0; i < events.size(); ++i)
    {
        tree.GetEntry(i);
        const std::string name = "template event " + std::to_string(i);
        require(*index == events[i], name + ": pions");
        require(ratio->size() == events[i].size() && lhed->size() == events[i].size(), name + ": one value per pion");
        if (ratio->size() != events[i].size() || lhed->size() != events[i].size()) continue;
        for (size_t k = 0; k < events[i].size(); ++k)
        {
            require(close(ratio->at(k), events[i][k] == 0 ? 0.25 : 0.75, 1e-6), name + ": E/p " + std::to_string(ratio->at(k)));
            require(lhed->at(k) == 2 * events[i][k], name + ": LHED " + std::to_string(lhed->at(k)));
        }
    }
    tree.ResetBranchAddresses();
}
} // namespace

int main()
{
    Config_reader_func("config/config_default.json", Config_reader_var::GetInstance());
    test_cell_weight();
    test_lhed();
    test_threshold();
    test_template_output();
    if (failures == 0) std::cout << "Particle flow tests passed\n";
    return failures == 0 ? 0 : 1;
}

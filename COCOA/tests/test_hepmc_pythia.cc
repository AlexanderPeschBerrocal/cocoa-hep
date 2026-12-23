#include "HepMCG4Pythia8Interface.hh"
#include "G4UImanager.hh"

#include <iostream>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
class Generator : public HepMCG4Pythia8Interface {
public:
    using HepMCG4Pythia8Interface::GenerateHepMCEvent;
    double energy() const { return pythia.info.eCM(); }
    int beam_a() const { return pythia.info.idA(); }
    int beam_b() const { return pythia.info.idB(); }
};

template <typename Action>
void expect_error(Action action, const std::string& message)
{
    try { action(); }
    catch (const std::runtime_error& error) {
        if (std::string(error.what()).find(message) == std::string::npos)
            throw std::runtime_error("unexpected diagnostic: " + std::string(error.what()));
        return;
    }
    throw std::runtime_error("expected error: " + message);
}

void command(const std::string& text)
{
    if (G4UImanager::GetUIpointer()->ApplyCommand(text) != 0)
        throw std::runtime_error("test setup command failed: " + text);
}

// 20 GeV single particles; unstable ones are kept, to see what was requested.
void configure(Generator& generator, int pdg, double min_eta, double max_eta)
{
    generator.CallPythiaReadString("Print:quiet = on");
    generator.CallPythiaReadString("111:mayDecay = off");
    command("/generator/pythia8/QuarkGluon " + std::to_string(pdg));
    command("/generator/pythia8/minEnergy 20");
    command("/generator/pythia8/maxEnergy 20");
    command("/generator/pythia8/minEta " + std::to_string(min_eta));
    command("/generator/pythia8/maxEta " + std::to_string(max_eta));
}

struct Particle { int pdg; double energy, eta, phi; };

std::vector<Particle> final_particles(Generator& generator)
{
    std::unique_ptr<HepMC::GenEvent> event(generator.GenerateHepMCEvent());
    std::vector<Particle> found;
    for (auto it = event->particles_begin(); it != event->particles_end(); ++it)
        if ((*it)->status() == 1)
            found.push_back({(*it)->pdg_id(), (*it)->momentum().e(), (*it)->momentum().eta(), (*it)->momentum().phi()});
    return found;
}
}

int main(int argc, char** argv)
{
    try {
        if (argc != 2) throw std::runtime_error("usage: test_hepmc_pythia CASE");
        Generator generator;
        const std::string name = argv[1];
        if (name == "bad_setting") {
            expect_error([&] { generator.CallPythiaReadString("COCOA:unknownSetting = on"); },
                         "Invalid Pythia setting");
        } else if (name == "bad_init") {
            generator.CallPythiaReadString("SoftQCD:nonDiffractive = on");
            generator.CallPythiaReadString("Beams:eCM = 1.0");
            expect_error([&] { generator.CallPythiaInit(); }, "Pythia initialization failed");
        } else if (name == "next_failure") {
            command("/generator/pythia8/QuarkGluon 22122212");
            // Deliberately skip initialization: next() must fail before any
            // attempt to feed an invalid Pythia record to the HepMC adapter.
            expect_error([&] {
                std::unique_ptr<HepMC::GenEvent> event(generator.GenerateHepMCEvent());
            }, "Pythia pp event generation failed; no HepMC conversion attempted");
        } else if (name == "single_failure") {
            command("/generator/pythia8/QuarkGluon 999999");
            command("/generator/pythia8/minEnergy 10");
            command("/generator/pythia8/maxEnergy 20");
            command("/generator/pythia8/minEta 0");
            command("/generator/pythia8/maxEta 0");
            expect_error([&] {
                std::unique_ptr<HepMC::GenEvent> event(generator.GenerateHepMCEvent());
            }, "Pythia single-particle event generation failed after 5 attempts");
        } else if (name == "init_arguments") {
            generator.CallPythiaReadString("SoftQCD:nonDiffractive = on");
            generator.CallPythiaReadString("Beams:eCM = 14000.");
            command("/generator/pythia8/init 2212 2212 9000.");
            if (std::abs(generator.energy() - 9000.) > 1.e-8)
                throw std::runtime_error("init command ignored collision energy");
            // Beam PDGs must also override previously configured pp settings.
            command("/generator/pythia8/init -2212 2212 8000.");
            if (generator.beam_a() != -2212 || generator.beam_b() != 2212 ||
                std::abs(generator.energy() - 8000.) > 1.e-8)
                throw std::runtime_error("init command ignored beam PDGs or energy");
            command("/generator/pythia8/init 2212 -2212 7000.");
            if (generator.beam_a() != 2212 || generator.beam_b() != -2212 ||
                std::abs(generator.energy() - 7000.) > 1.e-8)
                throw std::runtime_error("init command ignored beam PDGs or energy");
            expect_error([&] { generator.CallPythiaInit(2212, 2212, 0.); },
                         "Invalid Pythia init arguments");
            expect_error([&] { generator.CallPythiaInit(0, 2212, 9000.); },
                         "Invalid Pythia init arguments");
            expect_error([&] { generator.CallPythiaInit(2212, 2212,
                std::numeric_limits<double>::quiet_NaN()); }, "Invalid Pythia init arguments");
        } else if (name == "missing_mode") {
            expect_error([&] {
                std::unique_ptr<HepMC::GenEvent> event(generator.GenerateHepMCEvent());
            }, "Pythia generation mode is not configured");
        } else if (name == "invalid_ranges") {
            command("/generator/pythia8/QuarkGluon 211");
            auto generate = [&] {
                std::unique_ptr<HepMC::GenEvent> event(generator.GenerateHepMCEvent());
            };
            expect_error(generate, "Invalid or incomplete Pythia single-particle ranges");
            command("/generator/pythia8/minEnergy 10");
            command("/generator/pythia8/maxEnergy 20");
            // Missing eta bounds must still fail deterministically.
            expect_error(generate, "Invalid or incomplete Pythia single-particle ranges");
            command("/generator/pythia8/minEta 1");
            command("/generator/pythia8/maxEta -1");
            expect_error(generate, "Invalid or incomplete Pythia single-particle ranges");
            command("/generator/pythia8/minEta 0");
            command("/generator/pythia8/maxEta 0");
            command("/generator/pythia8/maxEnergy 5");
            expect_error(generate, "Invalid or incomplete Pythia single-particle ranges");
            command("/generator/pythia8/minEnergy -1");
            expect_error(generate, "Invalid or incomplete Pythia single-particle ranges");
            command("/generator/pythia8/minEnergy 10");
            command("/generator/pythia8/maxEnergy 20");
            std::unique_ptr<HepMC::GenEvent> event(generator.GenerateHepMCEvent());
            if (!event || event->particles_size() == 0)
                throw std::runtime_error("valid single-particle configuration must generate an event");
        } else if (name == "eta_range") {
            // Issue #113: species outside a short list, e.g. every antiparticle,
            // were generated at -eta half of the time.
            for (const int pdg : {11, -11, -13, 211, -211, 22, 2212, 321, 111})
                for (const auto& range : {std::pair<double, double>{0.5, 0.8}, {-2., -1.5}}) {
                    configure(generator, pdg, range.first, range.second);
                    for (int i = 0; i < 5; ++i) {
                        const auto particles = final_particles(generator);
                        if (particles.size() != 1 || particles[0].pdg != pdg)
                            throw std::runtime_error("not one particle of PDG code " + std::to_string(pdg));
                        if (particles[0].eta < range.first - 1.e-9 || particles[0].eta > range.second + 1.e-9)
                            throw std::runtime_error("PDG code " + std::to_string(pdg) + " at eta " + std::to_string(particles[0].eta));
                        if (std::abs(particles[0].energy - 20000.) > 1.e-3)
                            throw std::runtime_error("PDG code " + std::to_string(pdg) + ": wrong energy");
                    }
                }
        } else if (name == "species_modes") {
            // Issue #113 (#115): two running modes replaced other species by a
            // pi+ pi0 pair. The pair is now a mode of its own, in every running mode.
            for (const char* mode : {"Standard", "Detector_Response", "TopoClustering_debug"}) {
                Config_reader_var::GetInstance().Type_of_running = mode;
                for (const int pdg : {2212, 111, -11, 22}) {
                    configure(generator, pdg, 0.3, 0.3);
                    const auto particles = final_particles(generator);
                    if (particles.size() != 1 || particles[0].pdg != pdg)
                        throw std::runtime_error(std::string(mode) + " replaced PDG code " + std::to_string(pdg));
                }
                configure(generator, 211111, 0.3, 0.3);
                const auto pair = final_particles(generator);
                if (pair.size() != 2 || pair[0].pdg != 211 || pair[1].pdg != 111)
                    throw std::runtime_error(std::string(mode) + ": 211111 is not a pi+ pi0 pair");
                if (std::abs(std::cos(pair[0].phi - pair[1].phi) + 1.) > 1.e-9)
                    throw std::runtime_error("pion pair not back to back in phi");
                for (const auto& pion : pair)
                    if (std::abs(pion.eta - 0.3) > 1.e-9 || std::abs(pion.energy - 20000.) > 1.e-3)
                        throw std::runtime_error("pion pair: wrong eta or energy");
            }
        } else throw std::runtime_error("unknown test case: " + name);
        std::cout << "PASS " << name << '\n';
    } catch (const std::exception& error) {
        std::cerr << "FAIL: " << error.what() << '\n';
        return 1;
    }
}

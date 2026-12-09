#include "HepMCG4Pythia8Interface.hh"
#include "G4UImanager.hh"

#include <iostream>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>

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
        } else throw std::runtime_error("unknown test case: " + name);
        std::cout << "PASS " << name << '\n';
    } catch (const std::exception& error) {
        std::cerr << "FAIL: " << error.what() << '\n';
        return 1;
    }
}

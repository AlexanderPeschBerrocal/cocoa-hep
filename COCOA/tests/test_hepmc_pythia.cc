#include "HepMCG4Pythia8Interface.hh"
#include "G4UImanager.hh"

#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>

namespace {
class Generator : public HepMCG4Pythia8Interface {
public:
    using HepMCG4Pythia8Interface::GenerateHepMCEvent;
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
        } else throw std::runtime_error("unknown test case: " + name);
        std::cout << "PASS " << name << '\n';
    } catch (const std::exception& error) {
        std::cerr << "FAIL: " << error.what() << '\n';
        return 1;
    }
}

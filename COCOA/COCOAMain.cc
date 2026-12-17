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

#include <cstdlib>
#include <iostream>
#include <fstream>
#include <sstream>
#include <string> 
#include "OutputRunAction.hh"
#include "DetectorConstruction.hh"
#include "PrimaryGeneratorAction.hh"
#include "EventAction.hh"
#include "SteppingAction.hh"

#include "TrackingAction.hh"
#include "G4VisExecutive.hh"
#include "G4UIExecutive.hh"

#include "G4ParticleTable.hh"
#include "G4ParticleDefinition.hh"
#include "G4DecayTable.hh"
#include "G4VDecayChannel.hh"
#include "G4PhaseSpaceDecayChannel.hh"
#include "G4Types.hh"
#include "FTFP_BERT.hh"
#include "QGSP_BERT.hh"
#include "G4RunManager.hh"
#include "G4UImanager.hh"
#include "G4UIcommandStatus.hh"

#include "Config_reader_func.hh"
#include "Config_reader_var.hh"

#include "RunTest.hh"

#include <cstdio>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include "TUrl.h"
#include <iostream>
#include <cstdint>
#include <system_error>

#include "TRandom.h"
#include <unistd.h>
#include <stdexcept>
#include <string>

static void show_usage(std::string name)
{
	std::cerr << "Usage: \n" << name << " <option(s)> "
			  << "Options:\n"
			  << "\t--config (-c) <str>\t path to json configuration file\n"
			  << "\t--macro (-m) <str>\t path to Geant4, Pythia8, or HepMC macro file for event generation (can be set in json configuration file)\n"
			  << "\t--output (-o) <str>\t path (incl. name) of output ROOT file to be written (can be set in json configuration file)\n"
			  << "\t--input (-i) <str>\t path to HepMC (.hmc) input file (overrides the default path set in the HepMC macro file)\n"
			  << "\t--seed (-s) <int>\t set random seed\n"
			  << "\t--nevents (-n) <int>\t number of events to generate (default is taken from macro).\n"
			  << "\t--geometry-variation (-g) <str>\t path to a tracker geometry variation file (overrides Geometry_definition.Tracker_geometry_variation; see config/geometry_variations/README.md)\n"
			  << "\t--help (-h)\t show this message\n"
			  << "no <option(s)> will call UI interactive command submission\n" 
			  << std::endl;
}


// The error can occur in the middle of an event, when Geant4's run state
// cannot be torn down safely and the output file is incomplete anyway. Report
// it and leave immediately with status 1, skipping all destructors.
[[noreturn]] static void fatal_error(const std::string &message)
{
	G4cout << G4endl;
	G4cerr << "COCOA: fatal error: " << message << G4endl;
	std::cout.flush();
	std::cerr.flush();
	std::fflush(nullptr);
	std::_Exit(1);
}

// Fail before the geometry is built and any event is simulated if the ROOT
// output cannot be written. OutputRunAction checks the opened file again.
static void check_output_writable(const std::string &path)
{
	namespace fs = std::filesystem;
	// TFile reads the name as a URL: "out.root?reproducible" writes out.root,
	// so the checks below would test a file that is not the one replaced
	// (issue #181). Only a plain local file name is accepted, so that the
	// checked, the written and the recorded path (RunInfo.output_path) agree.
	const TUrl url(path.c_str(), kTRUE);
	if (std::string(url.GetProtocol()) != "file" || url.GetOptions()[0] != '\0' ||
	    url.GetAnchor()[0] != '\0' || path != url.GetFile())
		fatal_error("output path " + path + " is not a plain local file name: ROOT would write '" +
		            url.GetFile() + "' (protocol '" + url.GetProtocol() + "', options '" +
		            url.GetOptions() + "', anchor '" + url.GetAnchor() +
		            "'); '?', '#' and URL prefixes are not supported");
	const fs::path file(path);
	fs::path directory = file.parent_path();
	if (directory.empty())
		directory = ".";
	std::error_code error;
	if (fs::is_directory(file, error))
		fatal_error("output path " + path + " is a directory");
	if (!fs::is_directory(directory, error))
		fatal_error("output directory " + directory.string() + " (for " + path + ") does not exist");
	// Creating or replacing a file needs write and search permission.
	if (access(directory.c_str(), W_OK | X_OK) != 0)
		fatal_error("output directory " + directory.string() + " (for " + path + ") is not writable");
	if (fs::exists(file, error) && access(file.c_str(), W_OK) != 0)
		fatal_error("output file " + path + " exists and is not writable");
}

// 32-bit seed for ROOT's gRandom from the run seed (issue #31): splitmix64,
// never 0 (TRandom3::SetSeed(0) would seed from the clock).
static unsigned int RootRandomSeed(long long run_seed)
{
	std::uint64_t z = static_cast<std::uint64_t>(run_seed) + 0x9E3779B97F4A7C15ULL;
	z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
	z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
	z ^= z >> 31;
	const unsigned int seed = static_cast<unsigned int>(z ^ (z >> 32));
	return seed == 0 ? 1u : seed;
}

int main(int argc, char **argv)
{
	std::string path_to_config = "./config/config_lowres.json";
	time_t systime = time(NULL);
	G4long seed = (long)systime;
	G4UIExecutive *ui = nullptr;
	std::string root_file_path = "";
	std::string macro_file_path = "";
	std::string input_file_path = "";
	std::string geometry_variation_path = "";
	int nEvents = -1;

	if (argc == 1)
	{
		ui = new G4UIExecutive(argc, argv);
	}
	else if (argc == 2)
	{
		std::string arg = argv[1];
		if (arg == "--help" || arg == "-h")
		{
			show_usage(argv[0]);
			return 0;
		}
		else
		{
			std::cerr << "Option "<< arg <<" does not exist!" << std::endl;
			show_usage(argv[0]);
		}
		return 0;
	}
	else
	{
		for (int i = 1; i < argc; ++i)
		{
			std::string arg = argv[i];
			if (arg == "--output" || arg == "-o")
			{
				if (i + 1 < argc) // Make sure we aren't at the end of argv
				{
					i++;
					root_file_path = argv[i];
				}
				else
				{
					std::cerr << "--output option requires one argument." << std::endl;
					return 1;
				}
			}
			else if (arg == "--macro" || arg == "-m")
			{
				if (i + 1 < argc) // Make sure we aren't at the end of argv
				{
					i++;
					macro_file_path = argv[i];
				}
				else
				{
					std::cerr << "--macro option requires one argument." << std::endl;
					return 1;
				}
			}
			else if (arg == "--seed" || arg == "-s")
			{
				if (i + 1 < argc) // Make sure we aren't at the end of argv
				{
					i++;
					seed = std::stol(argv[i]);
				}
				else
				{
					std::cerr << "--seed option requires one argument." << std::endl;
					return 1;
				}
			}
			else if (arg == "--nevents" || arg == "-n")
			{
				if (i + 1 < argc) // Make sure we aren't at the end of argv
				{
					i++;
					nEvents = stoi(argv[i]);
				}
				else
				{
					std::cerr << "--nevents option requires one argument." << std::endl;
					return 1;
				}
			}
			else if (arg == "--config" || arg == "-c")
			{
				if (i + 1 < argc) // Make sure we aren't at the end of argv
				{
					i++;
					path_to_config = argv[i];
				}
				else
				{
					std::cerr << "--config option requires one argument." << std::endl;
					return 1;
				}
			}
			else if (arg == "--geometry-variation" || arg == "-g")
			{
				if (i + 1 < argc) // Make sure we aren't at the end of argv
				{
					i++;
					geometry_variation_path = argv[i];
				}
				else
				{
					std::cerr << "--geometry-variation option requires one argument." << std::endl;
					return 1;
				}
			}
			else if (arg == "--input" || arg == "-i")
			{
				if (i + 1 < argc) // Make sure we aren't at the end of argv
				{
					i++;
					input_file_path = argv[i];
				}
				else
				{
					std::cerr << "--input option requires one argument." << std::endl;
					return 1;
				}
			}
			else if (arg == "--help" || arg == "-h")
			{
				show_usage(argv[0]);
				return 0;
			}
			else
			{
				std::cerr << "Option "<< arg <<" does not exist!" << std::endl;
				show_usage(argv[0]);
				return 1;
			}
		}
	}
	Config_reader_var &config_var = Config_reader_var::GetInstance();
	// Value types are checked by the reader (issue #179); a JsonCpp exception
	// that still escapes is reported as a configuration error, not SIGABRT.
	try
	{
		Config_reader_func config_json_func(path_to_config, config_var, geometry_variation_path == "");
	}
	catch (const std::exception &error)
	{
		fatal_error("configuration " + path_to_config + ": invalid value: " + error.what());
	}
	if (geometry_variation_path != "")
	{
		try
		{
			config_var.tracker_variation = TrackerGeometryVariation::FromFile(geometry_variation_path);
		}
		catch (const std::exception &error)
		{
			std::cerr << "ERROR: " << error.what() << std::endl;
			return 1;
		}
	}
	G4cout << config_var.tracker_variation.Summary() << G4endl;

	// Resolve the output path before the geometry is constructed, so that files
	// derived from it (geometry JSON/GDML) follow a --output override.
	if (root_file_path != "")
		config_var.Output_file_path = root_file_path;
	else
		root_file_path = config_var.Output_file_path;
	if (!config_var.check_geometry_overlap_only)
	{
		if (root_file_path == "")
			fatal_error("no ROOT output path: give --output or Output_file_path");
		check_output_writable(root_file_path);
	}

	// Provenance for the RunInfo tree.
	config_var.run_seed = seed;
	config_var.n_events_requested = nEvents;
	for (int i = 0; i < argc; ++i)
		config_var.command_line += (i ? " " : "") + std::string(argv[i]);

	//* choose the Random engine
	CLHEP::HepRandom::setTheEngine(new CLHEP::RanecuEngine());
	G4Random::setTheSeed(seed);

	CLHEP::HepRandom::setTheSeed(seed);
	// ROOT's gRandom (TRandom3) drives calorimeter noise, the sampling-fraction
	// decision per step and track smearing/efficiency. It is seeded from the
	// run seed (issue #31), through a fixed hash so that its stream differs
	// from CLHEP's; TRandom3 takes 32 bits and treats 0 as "seed from time".
	config_var.root_random_seed = RootRandomSeed(seed);
	gRandom->SetSeed(config_var.root_random_seed);
	// }
	Geometry_definition geometry = config_var.low_resolution;
	if (config_var.Use_high_granularity)
	{
		geometry = config_var.high_resolution;
	}

	G4RunManager *runManager = new G4RunManager;

	// User Initialization classes (mandatory)
	//
	G4VUserDetectorConstruction *detector = new DetectorConstruction(geometry);
	runManager->SetUserInitialization(detector);

	//
	G4VUserPhysicsList *physics = new FTFP_BERT;
	runManager->SetUserInitialization(physics);

	// Geometry construction errors (e.g. overlapping volumes moved by a
	// variation or the layer backing) stop the run like other fatal errors.
	try
	{
		runManager->Initialize();
	}
	catch (const std::exception &error)
	{
		fatal_error(error.what());
	}

	if (config_var.check_geometry_overlap_only)
	{
		G4cout << "Check_Geometry_overlap_only is set: geometry constructed and checked, "
		       << "no events are simulated." << G4endl;
		return 0;
	}

	G4VUserPrimaryGeneratorAction *gen_action = new PrimaryGeneratorAction;
	runManager->SetUserAction(gen_action);

	if (root_file_path == "")
	{
		G4cout<<"root_file_path is not given!"<<G4endl;
		return 1;
	}
	
	OutputRunAction *outputrunaction = new OutputRunAction(root_file_path, config_var.Save_truth_particle_graph);
	runManager->SetUserAction(outputrunaction);
	//
	G4UserEventAction *event_action = new EventAction();
	runManager->SetUserAction(event_action);
	//

	G4UserTrackingAction *track_action = new TrackingAction;
	runManager->SetUserAction(track_action);

	G4UserSteppingAction *stepping_action = new SteppingAction(geometry);
	runManager->SetUserAction(stepping_action);

	G4VisManager *visManager = new G4VisExecutive;
	visManager->Initialize();

	//get the pointer to the User Interface manager
	G4UImanager *UImanager = G4UImanager::GetUIpointer();

	// Invalid generator input or settings throw (see HepMCG4Interface,
	// HepMCG4AsciiReader and HepMCG4Pythia8Interface). Report them and exit
	// with status 1 instead of letting std::terminate abort the process.
	try
	{
	if (!ui)
	{ // batch mode

		if ((macro_file_path == ""))
		{
			if (config_var.Macro_file_path!="")
				macro_file_path = config_var.Macro_file_path;
			else 
			{
				G4cout<<"macro_file_path is not given!"<<G4endl;
				return 1;
			}
		}
		
		config_var.macro_path_used = macro_file_path;
		visManager->SetVerboseLevel("quiet");

		// A command that Geant4 rejects (unknown command, wrong or missing
		// arguments, wrong state) only sets ApplyCommand's return value. In
		// batch mode that must stop the run, not continue with the previous
		// settings.
		auto apply_command = [UImanager, &config_var](const std::string &command)
		{
			config_var.macro_applied += command + "\n";
			const G4int status = UImanager->ApplyCommand(G4String(command));
			if (status == fCommandSucceeded)
				return;
			std::string reason;
			switch ((status / 100) * 100)
			{
			case fCommandNotFound: reason = "command not found"; break;
			case fIllegalApplicationState: reason = "illegal application state"; break;
			case fParameterOutOfRange: reason = "parameter out of range"; break;
			case fParameterUnreadable: reason = "parameter unreadable or missing"; break;
			case fParameterOutOfCandidates: reason = "parameter not among the allowed values"; break;
			case fAliasNotFound: reason = "alias not found"; break;
			default: reason = "status " + std::to_string(status); break;
			}
			throw std::runtime_error("macro command failed (" + reason + "): " + command);
		};

		// Pythia accepts Random:seed only in [1, 900000000] (0 would mean a
		// time-based, irreproducible seed). Seeds in that range are passed on
		// unchanged, so seeded samples stay reproducible. Other values, such
		// as the time-based default (~1.8e9), are mapped into it.
		constexpr G4long pythia_seed_max = 900000000;
		G4long pythia_seed = seed;
		if (pythia_seed < 1 || pythia_seed > pythia_seed_max)
		{
			pythia_seed = 1 + ((seed % pythia_seed_max) + pythia_seed_max) % pythia_seed_max;
			G4cout << "Random seed " << seed << " is outside Pythia's range [1, "
			       << pythia_seed_max << "]: using Pythia seed " << pythia_seed << G4endl;
		}
		apply_command("/generator/pythia8/setSeed " + std::to_string(pythia_seed));
		//UImanager->ApplyCommand(G4String("/control/execute ") + macro_file_path);

		// Read the macro once, byte for byte, and run the commands from that
		// snapshot. RunInfo.macro_text is the same snapshot: re-reading the
		// path at the end lost a piped macro (/dev/stdin) and could record a
		// file edited during the run (issue #180).
		{
			ifstream macro_stream(macro_file_path, std::ios::binary);
			if (!macro_stream)
				throw std::runtime_error("cannot open macro file: " + macro_file_path);
			std::ostringstream bytes;
			bytes << macro_stream.rdbuf();
			if (macro_stream.bad())
				throw std::runtime_error("cannot read macro file: " + macro_file_path);
			config_var.macro_text = bytes.str();
		}
		std::istringstream filestream(config_var.macro_text);
		string line;

		//Parse the file line by line in order to overwrite with user input (e.g. nEvents)
		while ( std::getline(filestream, line) )
		{
			// Ignore surrounding whitespace (including a Windows CR) and blank lines.
			const auto first = line.find_first_not_of(" \t\r");
			if (first == std::string::npos) continue;
			line = line.substr(first, line.find_last_not_of(" \t\r") - first + 1);
			// Skip comments before the special cases below, so that a
			// commented-out /run/beamOn or open command is not executed.
			if (line[0] == '#') continue;

			if ( (nEvents > 0) && (line.find( "/run/beamOn" ) != std::string::npos) )
			{
				config_var.macro_applied += "/run/beamOn " + std::to_string(nEvents) + "\n";
				runManager->BeamOn(nEvents);
			}
			else if ( (input_file_path != "") && (line.find("/generator/hepmcAscii/open") != std::string::npos) )
			{
				if (input_file_path.find(".hmc") != std::string::npos)
				{
					apply_command("/generator/hepmcAscii/open " + input_file_path);
				}
				else
				{
					G4cout << "Input file is not a HepMC file (.hmc)!" << G4endl;
					return 1;
				}
			}
			else
			{
				G4cout << "Applying command: " <<  line << G4endl;
				apply_command(line);
			}
		}
	}
	else
	{ // interactive mode : define UI session
		UImanager->ApplyCommand("/control/execute init_vis.mac");
		// if (ui->IsGUI())
		// {
		// 	UImanager->ApplyCommand("/control/execute gui.mac");
		// }

		ui->SessionStart();
		delete ui;
	}
	}
	catch (const std::exception &error)
	{
		fatal_error(error.what());
	}
	catch (...)
	{
		fatal_error("unknown exception");
	}

	// Free the store: user actions, physics_list and detector_description are
	//                 owned and deleted by the run manager, so they should not
	//                 be deleted in the main() program !

	////////////////////////////
	// Test output if desired //
	////////////////////////////

	int exit_code = 0;

	test_t test_type = test_t::kNONE;
	if ( config_var.run_hadron_test )
	    test_type = kHADRON;
	if ( config_var.run_piZero_test )
	    test_type = kPI_ZERO;

	if ( test_type )
	    exit_code = RunTest( test_type );
	
	
	delete visManager;
	delete runManager;
	//  delete UImanager;

	return exit_code;
}

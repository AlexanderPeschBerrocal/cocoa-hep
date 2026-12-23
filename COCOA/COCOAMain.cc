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
#include "CSVReader.hh"
#include "Path_utils.hh"
#include "HepMCG4AsciiReader.hh"

#include "RunTest.hh"

#include <cstdio>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include "TSystem.h"
#include "TUrl.h"
#include <iostream>
#include <cstdint>
#include <charconv>
#include <iterator>
#include <limits>
#include <set>
#include <system_error>
#include <vector>

#include "TRandom.h"
#include "Root_random_seed.hh"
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
			  << "\t--nevents (-n) <int>\t number of events for every /run/beamOn of the macro (default: the macro's counts; 0: set up geometry and physics only)\n"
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

// Stops the run if a file cannot be created or replaced at the path. `what`
// names it in the message ("output", "geometry GDML output"). With `recreate`
// an existing file is deleted and created again, which needs write permission
// for the directory too; otherwise it is overwritten in place.
static void check_file_writable(const std::string &what, const std::string &path, bool recreate)
{
	namespace fs = std::filesystem;
	const fs::path file(path);
	fs::path directory = file.parent_path();
	if (directory.empty())
		directory = ".";
	std::error_code error;
	if (fs::is_directory(file, error))
		fatal_error(what + " path " + path + " is a directory");
	if (!fs::is_directory(directory, error))
		fatal_error(what + " directory " + directory.string() + " (for " + path + ") does not exist");
	const bool exists = fs::exists(file, error);
	// Creating or replacing a file needs write and search permission.
	if ((recreate || !exists) && access(directory.c_str(), W_OK | X_OK) != 0)
		fatal_error(what + " directory " + directory.string() + " (for " + path + ") is not writable");
	if (exists && access(file.c_str(), W_OK) != 0)
		fatal_error(what + " file " + path + " exists and is not writable");
}

// The geometry file of this kind ("json" or "gdml") that the geometry
// construction will write, checked before the geometry is built: Geant4's GDML
// writer aborted without naming the file (issue #346).
static std::string geometry_output(const std::string &explicit_path, const std::string &output_path,
                                   const std::string &suffix)
{
	const std::string path = DetectorConstruction::GeometryOutputPath(explicit_path, output_path, suffix);
	if (path.empty())
		fatal_error("no path for the geometry " + suffix + " file: give Geometry_" + suffix +
		            "_path, --output or Output_file_path");
	const bool gdml = suffix == "gdml";
	const std::string what = gdml ? "geometry GDML output" : "geometry JSON output";
	std::error_code error;
	// The GDML export deletes an existing file; a device or pipe must stay.
	if (gdml && std::filesystem::exists(path, error) && !std::filesystem::is_regular_file(path, error) &&
	    !std::filesystem::is_directory(path, error))
		fatal_error(what + " path " + path + " is not a regular file");
	check_file_writable(what, path, gdml);
	return path;
}

// Fail before the geometry is built and any event is simulated if the ROOT
// output cannot be written. OutputRunAction checks the opened file again.
static void check_output_writable(const std::string &path)
{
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
	// TFile also expands environment variables and '~' in the name
	// (TSystem::ExpandPathName), after these checks: "$VAR.root" replaced a
	// read-only file named by $VAR, and RunInfo recorded the unexpanded name
	// (issue #268). Such names are rejected.
	TString expanded(path.c_str());
	const bool expansion_failed = gSystem->ExpandPathName(expanded);
	if (expansion_failed || std::string(expanded.Data()) != path)
		fatal_error("output path " + path + " contains an environment variable or '~', which ROOT would " +
		            (expansion_failed ? std::string("fail to expand")
		                              : "expand to '" + std::string(expanded.Data()) + "'") +
		            "; give the expanded path");
	check_file_writable("output", path, true);
}

// The whole argument must be a decimal integer in [minimum, maximum]: stol and
// stoi read "1e3" as 1 and "5.2" as 5, and threw on "ten" (issue #151).
static bool parse_integer(const std::string &text, long long minimum, long long maximum, long long &value)
{
	const char *begin = text.data(), *end = text.data() + text.size();
	const auto [stop, error] = std::from_chars(begin, end, value);
	return begin != end && error == std::errc() && stop == end && value >= minimum && value <= maximum;
}

// A macro line as Geant4's macro reader (G4UIbatch) applies it: tokens
// separated by blanks, a double-quoted string is one token, and a token that
// starts with '#' begins a comment. "/control/echo next # /run/beamOn 1" is the
// command "/control/echo next" (issue #150).
static std::vector<std::string> macro_tokens(const std::string &line)
{
	std::vector<std::string> tokens;
	std::size_t i = 0;
	while (i < line.size())
	{
		if (line[i] == ' ' || line[i] == '\t' || line[i] == '\r') { ++i; continue; }
		if (line[i] == '#') break;
		std::string token;
		bool quoted = false;
		for (; i < line.size() && (quoted || (line[i] != ' ' && line[i] != '\t' && line[i] != '\r')); ++i)
		{
			if (line[i] == '"') quoted = !quoted;
			token += line[i];
		}
		tokens.push_back(token);
	}
	return tokens;
}

static std::string join_tokens(const std::vector<std::string> &tokens)
{
	std::string text;
	for (const auto &token : tokens)
		text += (text.empty() ? "" : " ") + token;
	return text;
}

// One command of a batch macro, with the commands of nested macros in place
// of their /control/execute (issue #309).
struct MacroCommand
{
	std::vector<std::string> tokens;
	std::string source;   // file:line
};

// The value Geant4 passes to a command with one string parameter
// (/control/execute, /generator/hepmcAscii/open): the words after the
// command, joined by single blanks ("open one  file.hmc" opens "one file.hmc").
static std::string command_argument(const std::vector<std::string> &tokens)
{
	return join_tokens(std::vector<std::string>(tokens.begin() + 1, tokens.end()));
}

// Reads a macro file byte for byte. A directory opens as a stream but reads as
// empty, so it is rejected explicitly; an empty file is a valid macro.
static std::string read_macro_file(const std::string &path, const std::string &where)
{
	std::error_code error;
	if (std::filesystem::is_directory(path, error))
		fatal_error(where + "macro " + path + " is a directory");
	std::ifstream stream(path, std::ios::binary);
	if (!stream)
		fatal_error(where + "cannot open macro file " + path);
	std::string text((std::istreambuf_iterator<char>(stream)), std::istreambuf_iterator<char>());
	if (stream.bad())
		fatal_error(where + "cannot read macro file " + path);
	return text;
}

// Batch runs apply every command themselves, also those of nested macros, so
// that the --input and --nevents overrides, the path checks and
// RunInfo.macro_applied see the commands Geant4 runs. Geant4 executed nested
// macros internally: their HepMC input could be the ROOT output, and their
// /run/beamOn and open commands escaped the overrides (issue #309). Control
// commands that run macros or commands that COCOA cannot see before the run
// (aliases, loops, conditions, a macro search path, a macro per event) stop
// the run before any file is written.
static void expand_macro(const std::string &text, const std::string &name, std::vector<std::string> &stack,
                         std::vector<MacroCommand> &commands, std::vector<std::string> &nested_files)
{
	// The /control/ commands a batch macro may use besides /control/execute.
	// The others run macros or commands conditionally (/control/loop,
	// /control/ifBatch, /control/doifBatch, ...), change where commands or
	// macros are found (/control/cd, /control/macroPath) or define aliases,
	// which COCOA cannot see before the run.
	static const std::set<std::string> control_allowed = {
		"/control/verbose", "/control/echo", "/control/manual", "/control/saveHistory",
		"/control/stopSavingHistory", "/control/useDoublePrecision", "/control/maximumStoredHistory"};
	constexpr std::size_t max_depth = 16;
	std::istringstream lines(text);
	std::string line;
	for (long number = 1; std::getline(lines, line); ++number)
	{
		const auto tokens = macro_tokens(line);
		if (tokens.empty())
			continue;
		const std::string source = name + ":" + std::to_string(number);
		const std::string where = source + ": '" + join_tokens(tokens) + "': ";
		const std::string &command = tokens[0];
		for (const auto &token : tokens)
			if (token.find_first_of("{}") != std::string::npos)
				fatal_error(where + "aliases ({...}) are not supported in batch runs, because COCOA checks "
				            "the macro's inputs and overrides before the run; write the value out");
		// Geant4 reads "/control//execute" as /control/execute.
		if (command.find("//") != std::string::npos)
			fatal_error(where + "a command path with a repeated '/' is not supported in batch runs; write "
			            "it with single '/'");
		if (command.rfind("/control/", 0) == 0 && command != "/control/execute" &&
		    !control_allowed.count(command) && command.rfind("/control/cout/", 0) != 0)
			fatal_error(where + command + " is not supported in batch runs, because COCOA checks the "
			            "macro's inputs and overrides before the run; use /control/execute or write the "
			            "commands out");
		if (command == "/run/beamOn" && tokens.size() > 2)
			fatal_error(where + "a macro run for every event is not supported in batch runs");
		if ((command == "/control/execute" || command == "/generator/hepmcAscii/open") &&
		    command_argument(tokens).find('"') != std::string::npos)
			fatal_error(where + "quoted file names are not supported: Geant4 keeps the quotes in the "
			            "name; write the name without quotes");
		if (command != "/control/execute")
		{
			commands.push_back({tokens, source});
			continue;
		}
		const std::string path = command_argument(tokens);
		if (path.empty())
			fatal_error(where + "no macro file");
		for (const auto &open : stack)
			if (SameFile(open, path))
				fatal_error(where + "macro " + path + " executes itself");
		if (stack.size() >= max_depth)
			fatal_error(where + "macros are nested more than " + std::to_string(max_depth) + " deep");
		const std::string nested = read_macro_file(path, where);
		nested_files.push_back(path);
		stack.push_back(path);
		expand_macro(nested, path, stack, commands, nested_files);
		stack.pop_back();
	}
}

// --input is passed on in a Geant4 command, which would read some names
// differently from the path checked and recorded (#309 review): blanks are
// collapsed, quotes kept and {aliases} replaced. Such names are rejected.
static void check_input_name(const std::string &path)
{
	if (path.find_first_of("\"{}#\t\r\n") != std::string::npos || path.front() == ' ' ||
	    path.back() == ' ' || path.find("  ") != std::string::npos)
		fatal_error("--input '" + path + "': Geant4 would read this name differently; names with quotes, "
		            "braces, '#', tabs, or leading, trailing or repeated blanks are not supported");
}

// A file the HepMC reader will read, and the macro command that makes it.
struct HepmcRead
{
	std::string path;
	std::string source;
};

// Follows the generator state through the expanded macro, as the messengers
// would change it, and returns every file the HepMC reader will read: at an
// open command (without a name it reopens its current file), at first_event,
// and at the first event of a HepMC run, which opens the current file if no
// open command came before (initially HepMCG4AsciiReader's default name). The
// default name was replaced before the reader could refuse it (#309 review).
// With --input, every HepMC run with events must read that file, so its open
// command must come before the run.
static std::vector<HepmcRead> hepmc_reads(const std::vector<MacroCommand> &commands, const std::string &input,
                                          long long n_events)
{
	std::vector<HepmcRead> reads;
	std::string generator = "particleGun";   // PrimaryGeneratorAction's default
	std::string current = HepMCG4AsciiReader::kDefaultFileName;
	bool runs_events = false, runs_hepmc = false;
	for (const auto &command : commands)
	{
		const auto &tokens = command.tokens;
		if (tokens[0] == "/generator/select" && tokens.size() > 1)
			generator = tokens[1];
		else if (tokens[0] == "/generator/hepmcAscii/open")
		{
			if (input != "")
				current = input;
			else if (tokens.size() > 1)
				current = command_argument(tokens);
			reads.push_back({current, command.source});
		}
		else if (tokens[0] == "/generator/hepmcAscii/first_event")
			reads.push_back({current, command.source});
		else if (tokens[0] == "/run/beamOn")
		{
			// Geant4's default is one event; a count it rejects counts as events.
			long long n = 1;
			if (n_events >= 0)
				n = n_events;
			else if (tokens.size() > 1 && !parse_integer(tokens[1], 0, std::numeric_limits<int>::max(), n))
				n = 1;
			if (n <= 0)
				continue;
			runs_events = true;
			if (generator != "hepmcAscii")
				continue;
			runs_hepmc = true;
			reads.push_back({current, command.source});
			if (input != "" && current != input)
				fatal_error(command.source + ": this HepMC run reads " + current + ", not the --input file " +
				            input + ": --input replaces the file of an open command, and no open command "
				            "comes before this run");
		}
	}
	if (input != "" && runs_events && !runs_hepmc)
		fatal_error("--input " + input + " was given, but the macro runs no HepMC events "
		            "(/generator/select hepmcAscii before /run/beamOn)");
	return reads;
}

// No output may replace an input or another output of the same job (issue
// #149): "-c x.json -o x.json" turned the configuration into a ROOT file, and a
// geometry JSON at the ROOT output path was lost. Checked before any file is
// written; an old output of an earlier job is still replaced.
struct PathRole
{
	std::string role;
	std::string path;
	bool output;
};

static void check_path_roles(const std::vector<PathRole> &roles)
{
	for (std::size_t i = 0; i < roles.size(); ++i)
		for (std::size_t j = i + 1; j < roles.size(); ++j)
		{
			const PathRole &a = roles[i], &b = roles[j];
			if (a.path.empty() || b.path.empty() || (!a.output && !b.output))
				continue;
			if (SameFile(a.path, b.path))
				fatal_error(a.role + " " + a.path + " and " + b.role + " " + b.path + " are the same file; " +
				            (a.output && b.output ? "one output would replace the other"
				                                  : "the output would replace the input"));
		}
}

// Counts the events asked for by every BeamOn (macro, nested macro or the
// --nevents override) and the events completed, so that main() can tell a
// run that did not happen from an intended setup-only run (issue #150).
// In batch mode a job has one run with events: every run recreates the ROOT
// output, so a second /run/beamOn replaced the first run's events (issue
// #100). /run/beamOn 0 (setup only) may come before or after it.
class CountingRunManager : public G4RunManager
{
public:
	void BeamOn(G4int n_event, const char *macroFile = nullptr, G4int n_select = -1) override
	{
		if (single_run && n_event > 0 && events_requested > 0)
			throw std::runtime_error("a second /run/beamOn with events (" + std::to_string(n_event) + ", after " +
			                         std::to_string(events_requested) + ") would replace the ROOT output of the "
			                         "first run; use one /run/beamOn per job, with the total number of events");
		// Every /run/beamOn of the macro gets the --nevents count; any other
		// would be a command the override did not see (#309 review).
		if (required_events >= 0 && n_event != required_events)
			throw std::runtime_error("a /run/beamOn with " + std::to_string(n_event) + " events escaped the "
			                         "--nevents " + std::to_string(required_events) + " override");
		++beam_on_calls;
		if (n_event > 0) events_requested += n_event;
		G4RunManager::BeamOn(n_event, macroFile, n_select);
		if (n_event > 0 && currentRun != nullptr && currentRun->GetRunID() != last_counted_run)
		{
			last_counted_run = currentRun->GetRunID();
			events_completed += currentRun->GetNumberOfEvent();
		}
	}
	bool single_run = false;   // batch mode
	long long required_events = -1;   // --nevents, or -1
	long long beam_on_calls = 0;
	long long events_requested = 0;
	long long events_completed = 0;

private:
	G4int last_counted_run = -1;
};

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
					long long value = 0;
					if (!parse_integer(argv[i], std::numeric_limits<G4long>::min(),
					                   std::numeric_limits<G4long>::max(), value))
					{
						std::cerr << "--seed: '" << argv[i] << "' is not an integer" << std::endl;
						return 1;
					}
					seed = value;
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
					long long value = 0;
					// 0 is a setup-only run (geometry and physics, no events);
					// omitting the option keeps the macro's counts.
					if (!parse_integer(argv[i], 0, std::numeric_limits<G4int>::max(), value))
					{
						std::cerr << "--nevents: '" << argv[i] << "' is not a non-negative integer" << std::endl;
						return 1;
					}
					nEvents = static_cast<int>(value);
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

	// Batch mode: the macro is read once, here, byte for byte, and the
	// commands run from that snapshot. RunInfo.macro_text is the same
	// snapshot: re-reading the path at the end lost a piped macro (/dev/stdin)
	// and could record a file edited during the run (issue #180).
	const bool batch = (ui == nullptr) && !config_var.check_geometry_overlap_only;
	std::vector<MacroCommand> macro_commands;
	std::vector<std::string> nested_macros;
	std::vector<HepmcRead> hepmc_inputs;
	if (batch)
	{
		if (macro_file_path == "")
		{
			if (config_var.Macro_file_path != "")
				macro_file_path = config_var.Macro_file_path;
			else
			{
				G4cout << "macro_file_path is not given!" << G4endl;
				return 1;
			}
		}
		config_var.macro_path_used = macro_file_path;
		config_var.macro_text = read_macro_file(macro_file_path, "");
		std::vector<std::string> stack = {macro_file_path};
		expand_macro(config_var.macro_text, macro_file_path, stack, macro_commands, nested_macros);
		// The overrides must apply to a command of the macro, before anything
		// runs (issues #150 and #309).
		auto has_command = [&macro_commands](const std::string &command)
		{
			for (const auto &c : macro_commands)
				if (c.tokens[0] == command) return true;
			return false;
		};
		if (nEvents >= 0 && !has_command("/run/beamOn"))
			fatal_error("--nevents " + std::to_string(nEvents) + " was given, but the macro " + macro_file_path +
			            " (with its nested macros) has no /run/beamOn command to apply it to");
		if (input_file_path != "" && !has_command("/generator/hepmcAscii/open"))
			fatal_error("--input " + input_file_path + " was given, but the macro " + macro_file_path +
			            " (with its nested macros) has no /generator/hepmcAscii/open command to apply it to");
		if (input_file_path != "")
			check_input_name(input_file_path);
		hepmc_inputs = hepmc_reads(macro_commands, input_file_path, nEvents);
	}

	// Inputs and outputs of this job, before any of them is opened (issue #149).
	{
		std::vector<PathRole> roles = {{"configuration", path_to_config, false}};
		if (batch)
			roles.push_back({"macro", macro_file_path, false});
		for (const auto &nested : nested_macros)
			roles.push_back({"nested macro", nested, false});
		if (std::filesystem::is_regular_file(config_var.tracker_variation.source))
			roles.push_back({"tracker geometry variation", config_var.tracker_variation.source, false});
		if (config_var.tracker_gdml.Enabled())
			roles.push_back({"tracker GDML", config_var.tracker_gdml.file, false});
		// Read when the first run starts, after the checks below (issue #267).
		for (const auto &table : CSVReader::TablePaths())
			roles.push_back({"calibration table", table, false});
		if (input_file_path != "")
			roles.push_back({"HepMC input (--input)", input_file_path, false});
		for (const auto &read : hepmc_inputs)
			roles.push_back({"HepMC input (" + read.source + ")", read.path, false});
		if (!config_var.check_geometry_overlap_only)
			roles.push_back({"ROOT output", root_file_path, true});
		if (config_var.Save_geometry_json)
			roles.push_back({"geometry JSON output", geometry_output(
			                     config_var.Geometry_json_path, config_var.Output_file_path, "json"), true});
		if (config_var.Save_geometry_gdml)
			roles.push_back({"geometry GDML output", geometry_output(
			                     config_var.Geometry_gdml_path, config_var.Output_file_path, "gdml"), true});
		check_path_roles(roles);
		// The HepMC reader checks the file it opens against them again.
		for (const auto &role : roles)
			if (role.output)
				config_var.job_outputs.push_back({role.role, role.path});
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
	// run seed (issue #31), one-to-one for run seeds 1 to 2^32 - 1 (issue #257).
	config_var.root_random_seed = RootRandomSeed::FromRunSeed(seed);
	if (!RootRandomSeed::IsUnique(seed))
		std::cout << "COCOA: warning: run seed " << seed << " is outside 1 to " << RootRandomSeed::kMaxUnique
		          << ": another run seed can give the same calorimeter noise and track smearing" << std::endl;
	gRandom->SetSeed(config_var.root_random_seed);
	// }
	Geometry_definition geometry = config_var.low_resolution;
	if (config_var.Use_high_granularity)
	{
		geometry = config_var.high_resolution;
	}

	CountingRunManager *runManager = new CountingRunManager;
	runManager->single_run = batch;
	if (batch)
		runManager->required_events = nEvents;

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

		// Apply the snapshot command by command, nested macros expanded, with
		// the --nevents and --input overrides. Only the command itself (the
		// first token) selects an override; comments, blank lines and
		// surrounding blanks (also a Windows CR) are dropped as Geant4's macro
		// reader does (issue #150).
		for (const auto &command : macro_commands)
		{
			const auto &tokens = command.tokens;
			const std::string line = join_tokens(tokens);

			if ( (nEvents >= 0) && (tokens[0] == "/run/beamOn") )
			{
				config_var.macro_applied += "/run/beamOn " + std::to_string(nEvents) + "\n";
				runManager->BeamOn(nEvents);
			}
			else if ( (input_file_path != "") && (tokens[0] == "/generator/hepmcAscii/open") )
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

		// The run must have happened as asked (issue #150): a macro without
		// /run/beamOn, or one whose beam command was only text in a comment,
		// used to end with status 0 and no (or an old) ROOT file. A --nevents
		// without /run/beamOn was rejected before the run.
		if (runManager->beam_on_calls == 0)
			throw std::runtime_error("the macro " + macro_file_path + " ran no /run/beamOn: no events were "
			                         "simulated and no ROOT output was written (for a setup-only run use "
			                         "/run/beamOn 0 or --nevents 0)");
		if (runManager->events_completed < runManager->events_requested)
			throw std::runtime_error(std::to_string(runManager->events_requested) + " events were requested, but only " +
			                         std::to_string(runManager->events_completed) + " were simulated");
		if (runManager->events_requested == 0)
			G4cout << "COCOA: no events requested (/run/beamOn 0 or --nevents 0): geometry and physics were set up, "
			       << "no ROOT output was written." << G4endl;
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

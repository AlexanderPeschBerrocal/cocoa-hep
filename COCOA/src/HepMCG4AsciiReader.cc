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
//
/// \file eventgenerator/HepMC/HepMCEx01/src/HepMCG4AsciiReader.cc
/// \brief Implementation of the HepMCG4AsciiReader class
//
//

#include "HepMCG4AsciiReader.hh"
#include "HepMCG4AsciiReaderMessenger.hh"

#include <iostream>
#include <fstream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace {
const std::string kStartListing = "HepMC::IO_GenEvent-START_EVENT_LISTING";
const std::string kEndListing = "HepMC::IO_GenEvent-END_EVENT_LISTING";

bool IsRecord(const std::string& line, char key)
{
  return !line.empty() && line[0] == key && (line.size() == 1 || line[1] == ' ' || line[1] == '\t');
}

std::vector<std::string> Tokens(const std::string& line)
{
  std::istringstream stream(line);
  std::vector<std::string> tokens;
  for (std::string token; stream >> token;) tokens.push_back(token);
  return tokens;
}

// Integer field of a record, or -1 if it is missing or not a non-negative integer.
long CountField(const std::vector<std::string>& tokens, std::size_t index)
{
  if (index >= tokens.size()) return -1;
  try {
    std::size_t used = 0;
    const long value = std::stol(tokens[index], &used);
    return (used == tokens[index].size() && value >= 0) ? value : -1;
  } catch (const std::exception&) {
    return -1;
  }
}
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
HepMCG4AsciiReader::HepMCG4AsciiReader()
  :  filename("xxx.dat"), line_number(0), has_lookahead(false), verbose(0), i_first_event(0)
{
  messenger= new HepMCG4AsciiReaderMessenger(this);
  
}
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
HepMCG4AsciiReader::~HepMCG4AsciiReader()
{
  delete messenger;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
void HepMCG4AsciiReader::Fail(const std::string& reason) const
{
  throw std::runtime_error("Cannot read requested HepMC event from " + filename + ": " + reason);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
void HepMCG4AsciiReader::Initialize()
{
  input.reset();
  has_lookahead = false;
  line_number = 0;
  if (i_first_event < 0)
    throw std::runtime_error("HepMC first_event must be non-negative");
  input.reset(new std::ifstream(filename));
  if (!*input)
    throw std::runtime_error("Cannot open HepMC input file: " + filename);

  for (int i_event = 0; i_event < i_first_event; ++i_event) {
    // Skipped events are owned here, not by HepMC's reader.
    std::unique_ptr<HepMC::GenEvent> skipped(GenerateHepMCEvent());
  }
  
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
bool HepMCG4AsciiReader::NextLine(std::string& line)
{
  if (has_lookahead) {
    line = lookahead;
    has_lookahead = false;
    return true;
  }
  if (!std::getline(*input, line)) {
    if (input->bad())
      Fail("I/O error after line " + std::to_string(line_number));
    return false;
  }
  ++line_number;
  if (!line.empty() && line.back() == '\r') line.pop_back();
  return true;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
// Returns the text of the next event (from its E record up to the next E
// record or the end of the listing) after checking that it is complete: it
// must contain as many V records as its E record declares, and every vertex
// must be followed by as many P records as it declares particles (orphan
// incoming plus outgoing). HepMC2 itself accepts an event that ends early,
// silently dropping the missing particles, and hangs if the file ends before
// the first vertex.
std::string HepMCG4AsciiReader::ReadEventRecord(std::string& event_id)
{
  std::string line;
  long event_line = 0;
  for (;;) {
    if (!NextLine(line))
      Fail("no further event found. The file ends before first_event plus the"
           " requested number of events");
    if (line.empty() || line == kStartListing || line == kEndListing ||
        line.compare(0, 14, "HepMC::Version") == 0)
      continue;
    if (IsRecord(line, 'E')) {
      event_line = line_number;
      break;
    }
    Fail("not in HepMC2 IO_GenEvent format: expected an event (E) record at line " +
         std::to_string(line_number));
  }

  // E number nmpi scale alphaQCD alphaQED process_id signal_vertex n_vertices ...
  const std::vector<std::string> event_tokens = Tokens(line);
  const long declared_vertices = CountField(event_tokens, 8);
  event_id = "event " + (event_tokens.size() > 1 ? event_tokens[1] : "?") +
                               " (line " + std::to_string(event_line) + ")";
  if (declared_vertices < 0)
    Fail(event_id + " has a malformed E record");

  std::string record = line + "\n";
  long vertices = 0, particles = 0, declared_particles = 0;
  long pending = 0;   // particles the current vertex still has to list
  while (NextLine(line)) {
    if (IsRecord(line, 'E') || line == kEndListing || line == kStartListing) {
      lookahead = line;
      has_lookahead = true;
      break;
    }
    if (IsRecord(line, 'V')) {
      if (pending > 0) break;   // previous vertex incomplete; reported below
      // V barcode id x y z ctau n_orphans_in n_out ...
      const std::vector<std::string> tokens = Tokens(line);
      const long orphans = CountField(tokens, 7), outgoing = CountField(tokens, 8);
      if (orphans < 0 || outgoing < 0)
        Fail(event_id + " has a malformed V record at line " + std::to_string(line_number));
      ++vertices;
      pending = orphans + outgoing;
      declared_particles += pending;
    } else if (IsRecord(line, 'P')) {
      if (pending == 0)
        Fail(event_id + " has more particles than its vertices declare (line " +
             std::to_string(line_number) + ")");
      --pending;
      ++particles;
    }
    record += line + "\n";
  }
  if (vertices != declared_vertices || pending != 0)
    Fail(event_id + " is incomplete: it declares " + std::to_string(declared_vertices) +
         " vertices, the file lists " + std::to_string(vertices) +
         "; the listed vertices declare " + std::to_string(declared_particles) +
         " particles, the file lists " + std::to_string(particles) +
         ". The file is probably truncated");
  return record;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
HepMC::GenEvent* HepMCG4AsciiReader::GenerateHepMCEvent()
{
  if (!input) Initialize();
  // HepMC parses one complete event from memory, so it cannot run past it.
  std::string event_id;
  const std::string record = ReadEventRecord(event_id);
  std::istringstream event_text(kStartListing + "\n" + record + kEndListing + "\n");
  HepMC::IO_GenEvent parser(event_text);
  std::unique_ptr<HepMC::GenEvent> evt(new HepMC::GenEvent());
  const bool filled = parser.fill_next_event(evt.get());
  if (!filled || parser.error_type() != HepMC::IO_Exception::OK ||
      (parser.rdstate() & (std::ios::failbit | std::ios::badbit)))
    Fail("HepMC could not parse " + event_id +
         (parser.error_message().empty() ? std::string() : ": " + parser.error_message()));

  if(verbose>0) evt-> print();

  return evt.release();
}

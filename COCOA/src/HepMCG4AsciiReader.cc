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
#include "Config_reader_var.hh"
#include "Path_utils.hh"

#include "TMD5.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <locale>
#include <fstream>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace {
const std::string kStartListing = "HepMC::IO_GenEvent-START_EVENT_LISTING";
const std::string kEndListing = "HepMC::IO_GenEvent-END_EVENT_LISTING";
// Optional event records before the first vertex, in the order HepMC2 reads them.
const std::string kHeaderRecords = "NUCHF";

bool IsRecord(const std::string& line, char key)
{
  return !line.empty() && line[0] == key && (line.size() == 1 || line[1] == ' ' || line[1] == '\t');
}

bool IsBlank(const std::string& line)
{
  return line.find_first_not_of(" \t") == std::string::npos;
}

std::vector<std::string> Tokens(const std::string& line)
{
  std::istringstream stream(line);
  std::vector<std::string> tokens;
  for (std::string token; stream >> token;) tokens.push_back(token);
  return tokens;
}

// A line between events: a listing marker, or the version line as HepMC writes
// it ("HepMC::Version 2.06.11"). Any line that only began with
// "HepMC::Version" ended the event before (issue #265).
bool IsBoundary(const std::string& line)
{
  if (line == kStartListing || line == kEndListing) return true;
  if (line.compare(0, 14, "HepMC::Version") != 0) return false;
  const std::vector<std::string> tokens = Tokens(line);
  return tokens.size() == 2 && tokens[0] == "HepMC::Version" &&
         tokens[1].find_first_of("0123456789") == 0 &&
         tokens[1].find(':') == std::string::npos;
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

// A HepMC2 weight: the whole token is a finite number. HepMC2 reads "2abc" as
// 2 and "foo" or "nan" as 0 without an error (issue #263).
bool IsWeight(const std::string& token)
{
  std::istringstream stream(token);
  stream.imbue(std::locale::classic());
  double value = 0.;
  return (stream >> value) && (stream >> std::ws).eof() && std::isfinite(value);
}

// A random state: the whole token is an integer.
bool IsRandomState(const std::string& token)
{
  try {
    std::size_t used = 0;
    std::stol(token, &used);
    return used == token.size();
  } catch (const std::exception&) {
    return false;
  }
}

// The quoted names of an N record (N n_names "name" ...). Returns false unless
// the record holds exactly n_names quoted names, all different, and nothing
// else: HepMC2 kept only one of two equal names, losing a weight, and ignored
// text after the last name (issue #263).
bool ParseWeightNames(const std::string& line, std::vector<std::string>& names)
{
  const std::vector<std::string> tokens = Tokens(line);
  const long n_names = CountField(tokens, 1);
  if (n_names < 0) return false;
  // After the record key and the count.
  std::size_t pos = line.find_first_not_of(" \t", 1);
  pos = line.find_first_of(" \t", pos);
  names.clear();
  std::set<std::string> seen;
  for (long i = 0; i < n_names; ++i) {
    pos = line.find_first_not_of(" \t", pos);
    if (pos == std::string::npos || line[pos] != '"') return false;
    const std::size_t end = line.find('"', pos + 1);
    if (end == std::string::npos) return false;
    const std::string name = line.substr(pos + 1, end - pos - 1);
    if (!seen.insert(name).second) return false;
    names.push_back(name);
    pos = end + 1;
  }
  return line.find_first_not_of(" \t", pos) == std::string::npos;
}
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
HepMCG4AsciiReader::HepMCG4AsciiReader()
  :  filename(kDefaultFileName), line_number(0), has_lookahead(false), verbose(0), i_first_event(0)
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
  // The file Geant4 passes, also from a nested macro, must not be an output
  // of the job (issue #309). COCOAMain checks the macro's open commands before
  // the run; this catches any name it resolved differently.
  for (const auto& [role, path] : Config_reader_var::GetInstance().job_outputs)
    if (SameFile(filename, path))
      throw std::runtime_error("HepMC input " + filename + " and " + role + " " + path +
                               " are the same file; the output would replace the input");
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
std::string HepMCG4AsciiReader::NextEventsMD5(long n_events)
{
  if (!input) Initialize();
  std::error_code error;
  if (!std::filesystem::is_regular_file(filename.c_str(), error) || !input->good())
    return "";
  const std::streampos position = input->tellg();
  const long saved_line_number = line_number;
  const bool saved_has_lookahead = has_lookahead;
  if (position == std::streampos(-1)) {
    input->clear();
    return "";
  }

  TMD5 md5;
  std::string line;
  // As in ReadEventRecord(), an event ends at the next E record or at a listing
  // marker. Text after the marker is never read by the job, so it must not count.
  long events = 0;
  bool in_event = false;
  while (NextLine(line)) {
    if (IsBoundary(line)) {
      if (events == n_events) break;
      in_event = false;
    }
    if (IsRecord(line, 'E')) {
      if (++events > n_events) break;
      in_event = true;
    }
    if (!in_event || IsBlank(line)) continue;
    line += '\n';
    md5.Update(reinterpret_cast<const UChar_t*>(line.data()), line.size());
  }
  md5.Final();

  input->clear();   // the last event ends at the end of the file
  input->seekg(position);
  if (!*input) Fail("cannot return to the first event of the run");
  line_number = saved_line_number;
  has_lookahead = saved_has_lookahead;   // lookahead itself is unchanged
  return md5.AsString();
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
// Returns the text of the next event (from its E record up to the next E
// record or the end of the listing) after checking that it is complete: it
// must contain as many V records as its E record declares, and every vertex
// must be followed by as many P records as it declares particles (orphan
// incoming plus outgoing). HepMC2 itself accepts an event that ends early,
// silently dropping the missing particles, and hangs if the file ends before
// the first vertex.
// Only the records HepMC2 reads are accepted, in the order it reads them: the
// optional N, U, C, H and F records (each at most once, in this order) before
// the first vertex, then V and P records. HepMC2 hangs on any other line
// before the first vertex (issue #169). The U record must name supported units
// (MEV or GEV, MM or CM): HepMC2 only prints an error for others and keeps
// reading, and a second U record would silently rescale the event (issue #168).
std::string HepMCG4AsciiReader::ReadEventRecord(std::string& event_id)
{
  std::string line;
  long event_line = 0;
  for (;;) {
    if (!NextLine(line))
      Fail("no further event found. The file ends before first_event plus the"
           " requested number of events");
    if (IsBlank(line) || IsBoundary(line))
      continue;
    if (IsRecord(line, 'E')) {
      event_line = line_number;
      break;
    }
    Fail("not in HepMC2 IO_GenEvent format: expected an event (E) record at line " +
         std::to_string(line_number));
  }

  // E number nmpi scale alphaQCD alphaQED process_id signal_vertex n_vertices
  //   beam1 beam2 n_random [random states] n_weights [weights]
  const std::vector<std::string> event_tokens = Tokens(line);
  const long declared_vertices = CountField(event_tokens, 8);
  event_id = "event " + (event_tokens.size() > 1 ? event_tokens[1] : "?") +
                               " (line " + std::to_string(event_line) + ")";
  if (declared_vertices < 0)
    Fail(event_id + " has a malformed E record");
  // HepMC2 reads a declared weight without a value as a weight and ignores
  // values after the last one, so the E record must list exactly the random
  // states and weights it declares, each a valid number (issue #263). The
  // counts are compared with the fields present, never added, so that a huge
  // count cannot overflow.
  const long fields = static_cast<long>(event_tokens.size());
  const long n_random = CountField(event_tokens, 11);
  if (n_random < 0 || n_random > fields - 13)
    Fail(event_id + " has a malformed E record: no valid random-state count, or fewer fields than"
         " it declares random states");
  const long n_weights = CountField(event_tokens, 12 + n_random);
  if (n_weights < 0)
    Fail(event_id + " has a malformed E record: no valid weight count after " +
         std::to_string(n_random) + " random states");
  if (n_weights != fields - 13 - n_random)
    Fail(event_id + " has a malformed E record: it declares " + std::to_string(n_weights) +
         " weights, but " + std::to_string(fields - 13 - n_random) + " fields follow the weight count");
  for (long i = 0; i < n_random; ++i)
    if (!IsRandomState(event_tokens[12 + i]))
      Fail(event_id + " has a malformed E record: random state " + std::to_string(i) + " '" +
           event_tokens[12 + i] + "' is not an integer");
  for (long i = 0; i < n_weights; ++i)
    if (!IsWeight(event_tokens[13 + n_random + i]))
      Fail(event_id + " has a malformed E record: weight " + std::to_string(i) + " '" +
           event_tokens[13 + n_random + i] + "' is not a finite number");

  std::string record = line + "\n";
  long vertices = 0, particles = 0, declared_particles = 0;
  long pending = 0;   // particles the current vertex still has to list
  std::size_t next_header = 0;   // index in kHeaderRecords of the next allowed record
  while (NextLine(line)) {
    if (IsRecord(line, 'E') || IsBoundary(line)) {
      lookahead = line;
      has_lookahead = true;
      break;
    }
    if (IsBlank(line))
      continue;
    const std::string where = " at line " + std::to_string(line_number);
    const std::size_t header = kHeaderRecords.find(line[0]);
    if (header != std::string::npos && IsRecord(line, line[0])) {
      if (vertices > 0)
        Fail(event_id + " has a " + line.substr(0, 1) + " record after its first vertex" + where);
      if (header < next_header)
        Fail(event_id + " has a repeated or misplaced " + line.substr(0, 1) + " record" + where +
             " (the records before the first vertex must be at most one each of N, U, C, H, F,"
             " in this order)");
      next_header = header + 1;
      if (line[0] == 'N') {
        // HepMC2 stalls when the number of names differs from the number of
        // weights in the E record (issue #263).
        std::vector<std::string> names;
        if (!ParseWeightNames(line, names))
          Fail(event_id + " has a malformed N record" + where +
               ": it must give the number of weight names, then exactly that many different names"
               " in double quotes, and nothing else");
        if (static_cast<long>(names.size()) != n_weights)
          Fail(event_id + " names " + std::to_string(names.size()) + " weights in its N record" + where +
               ", but its E record lists " + std::to_string(n_weights));
      }
      if (line[0] == 'U') {
        const std::vector<std::string> units = Tokens(line);
        if (units.size() != 3 || (units[1] != "MEV" && units[1] != "GEV") ||
            (units[2] != "MM" && units[2] != "CM"))
          Fail(event_id + " has unsupported units '" + line + "'" + where +
               " (supported: U MEV|GEV MM|CM)");
      }
      if (line[0] == 'C') {
        // Written to the output (gen_cross_section_pb); HepMC2 reads text as 0.
        const std::vector<std::string> values = Tokens(line);
        if (values.size() != 3 || !IsWeight(values[1]) || !IsWeight(values[2]))
          Fail(event_id + " has a malformed C record" + where +
               ": it must give the cross section and its error in pb, both finite numbers");
      }
      record += line + "\n";
      continue;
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
    } else {
      Fail(event_id + " has an unexpected line" + where + ": '" + line +
           "' (HepMC2 IO_GenEvent events contain only N, U, C, H, F, V and P records;"
           " comments are not supported)");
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

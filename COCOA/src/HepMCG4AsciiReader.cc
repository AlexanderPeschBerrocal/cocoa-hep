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
#include <stdexcept>

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
HepMCG4AsciiReader::HepMCG4AsciiReader()
  :  filename("xxx.dat"), asciiInput(nullptr), verbose(0), i_first_event(0)
{
  messenger= new HepMCG4AsciiReaderMessenger(this);
  
}
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
HepMCG4AsciiReader::~HepMCG4AsciiReader()
{
  delete asciiInput;
  delete messenger;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
void HepMCG4AsciiReader::Initialize()
{
  delete asciiInput;
  asciiInput = nullptr;
  if (i_first_event < 0)
    throw std::runtime_error("HepMC first_event must be non-negative");
  // Let each reader own a fresh file stream. HepMC stores parsing state on
  // streams, so reopening a reused stream after EOF can retain stale state.
  asciiInput = new HepMC::IO_GenEvent(filename, std::ios::in);
  if (asciiInput->rdstate() & (std::ios::failbit | std::ios::badbit))
    throw std::runtime_error("Cannot open HepMC input file: " + filename);

  for (int i_event = 0; i_event < i_first_event; ++i_event) {
    // Skipped events are owned here, not by HepMC's reader.
    std::unique_ptr<HepMC::GenEvent> skipped(GenerateHepMCEvent());
  }
  
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
HepMC::GenEvent* HepMCG4AsciiReader::GenerateHepMCEvent()
{
  if (!asciiInput) Initialize();
  std::unique_ptr<HepMC::GenEvent> evt(new HepMC::GenEvent());
  const bool filled = asciiInput->fill_next_event(evt.get());
  if (asciiInput->error_type() != HepMC::IO_Exception::OK)
    throw std::runtime_error("Cannot read requested HepMC event from " + filename +
                             ": " + asciiInput->error_message());
  // HepMC2 skips text that is not an event block and reports the end of the
  // file without an error message, so an exhausted file and one that is not
  // in IO_GenEvent format look the same here.
  if (!filled)
    throw std::runtime_error("Cannot read requested HepMC event from " + filename +
                             ": no further event found. The file ends before first_event"
                             " plus the requested number of events, or is not in HepMC2"
                             " IO_GenEvent format");

  if(verbose>0) evt-> print();

  return evt.release();
}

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

#include "G4UIcmdWithABool.hh"
#include "G4UIcmdWithAnInteger.hh"
#include "G4UIcmdWithAString.hh"
#include "G4UIcmdWithoutParameter.hh"
#include "G4UIcommand.hh"
#include "G4UImanager.hh"
#include "G4UIcommandStatus.hh"
#include <cmath>
#include <locale>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
#include <algorithm>
#include "G4UIdirectory.hh"
#include "G4UIparameter.hh"
#include "PrimaryGeneratorMessenger.hh"
#include "PrimaryGeneratorAction.hh"

PrimaryGeneratorMessenger::PrimaryGeneratorMessenger
                            (PrimaryGeneratorAction* genaction)
  : G4UImessenger(),
    fPrimaryAction(genaction)
{
  fDir= new G4UIdirectory("/generator/");
  fDir-> SetGuidance("Control commands for primary generator");

  //verbose= new G4UIcmdWithAnInteger("/generator/verbose", this);
  //verbose-> SetGuidance("set verbose level (0,1,2)");
  //verbose-> SetParameterName("verbose", false, false);
  //verbose-> SetDefaultValue(0);
  //verbose-> SetRange("verbose>=0 && verbose<=2");

  fSelect= new G4UIcmdWithAString("/generator/select", this);
  fSelect-> SetGuidance("fSelect generator type");
  fSelect-> SetParameterName("generator_type", false, false);
  fSelect-> SetCandidates("particleGun pythia8 hepmcAscii");
  fSelect-> SetDefaultValue("particleGun");

  // Geantino material scan (particleGun): uniform eta and phi ranges (issue #49).
  fGeantinoDir = new G4UIdirectory("/generator/geantino/");
  fGeantinoDir->SetGuidance("Direction ranges of the geantino material scan (particleGun)");
  auto range_command = [this](const char* path, const char* guidance, const char* bounds,
                              const char* default_bounds) {
    auto* command = new G4UIcommand(path, this);
    command->SetGuidance(guidance);
    // One string parameter that receives the whole argument list: SetNewValue
    // parses the two bounds and rejects anything after them (a unit such as
    // "deg", a third number, text; issue #199). With two numeric parameters
    // and an optional trailing one, Geant4 replaced a trailing "!" by that
    // parameter's default, so "0 1 !" was accepted (issue #287). Geant4
    // strips an inline comment ("# ...") before the command sees it.
    auto* parameter = new G4UIparameter(bounds, 's', false);
    parameter->SetGuidance(default_bounds);
    command->SetParameter(parameter);
    return command;
  };
  fGeantinoEta = range_command("/generator/geantino/eta",
                               "Pseudorapidity range '<min> <max>'; each geantino draws eta uniformly in [min, max].",
                               "eta_range", "two numbers, default -3 3, |eta| <= 10");
  fGeantinoPhi = range_command("/generator/geantino/phi",
                               "Azimuth range '<min> <max>' in rad; each geantino draws phi uniformly in [min, max].",
                               "phi_range", "two numbers in rad, default 0 6.283185307179586, |phi| <= 2 pi");
}

PrimaryGeneratorMessenger::~PrimaryGeneratorMessenger()
{
  delete fSelect;
  delete fGeantinoEta;
  delete fGeantinoPhi;
  delete fGeantinoDir;

  delete fDir;
}

void PrimaryGeneratorMessenger::SetNewValue(G4UIcommand* command,
                                              G4String newValues)
{
  if ( command==fSelect) {
    fPrimaryAction-> SetGenerator(newValues);
    G4cout << "current generator type: "
            << fPrimaryAction-> GetGeneratorName() << G4endl;
  } else if ( command == fGeantinoEta || command == fGeantinoPhi ) {
    // Exactly two whitespace-separated tokens, each a complete number. Reading
    // the doubles straight from the line split one token into two bounds:
    // "0.1.3" was taken as 0.1 and .3 (issue #287). An inline comment
    // ("# ...") after the bounds is allowed.
    std::istringstream line(newValues);
    std::vector<std::string> tokens;
    for (std::string token; line >> token && token[0] != '#';)
      tokens.push_back(token);
    auto number = [](const std::string& token, double& value) {
      std::istringstream in(token);
      in.imbue(std::locale::classic());
      return static_cast<bool>(in >> value) && in.peek() == std::istringstream::traits_type::eof();
    };
    double low = 0, high = 0;
    const bool parsed = tokens.size() == 2 && number(tokens[0], low) && number(tokens[1], high);
    const bool is_eta = command == fGeantinoEta;
    // |eta| <= 10 keeps the span finite and the direction well defined.
    // |phi| <= 2 pi allows [0, 2 pi] and [-pi, pi]; the bound is exact
    // (issue #287): 6.283185307179586, the double nearest to 2 pi that
    // M_PI gives, is accepted, anything larger is not.
    const double limit = is_eta ? 10. : 2. * M_PI;
    if ( !parsed || !std::isfinite(low) || !std::isfinite(high) || low > high ||
         std::max(std::abs(low), std::abs(high)) > limit ) {
      G4ExceptionDescription message;
      message << command->GetCommandPath() << " needs exactly two numbers min <= max (in rad for phi, no unit)"
              << ( is_eta ? " with |eta| <= 10" : " with |phi| <= 2 pi" ) << ", got '" << newValues << "'";
      // Reported as a failed command; COCOAMain stops the run with status 1.
      command->CommandFailed(fParameterOutOfRange, message);
      return;
    }
    if ( is_eta )
      fPrimaryAction->SetGeantinoEtaRange(low, high);
    else
      fPrimaryAction->SetGeantinoPhiRange(low, high);
  }
}

G4String PrimaryGeneratorMessenger::GetCurrentValue(G4UIcommand* command)
{
  G4String cv, st;
  if (command == fSelect) {
    cv= fPrimaryAction-> GetGeneratorName();
  } else if (command == fGeantinoEta) {
    cv = std::to_string(fPrimaryAction->GetGeantinoEtaMin()) + " " + std::to_string(fPrimaryAction->GetGeantinoEtaMax());
  } else if (command == fGeantinoPhi) {
    cv = std::to_string(fPrimaryAction->GetGeantinoPhiMin()) + " " + std::to_string(fPrimaryAction->GetGeantinoPhiMax());
  }

 return cv;
}

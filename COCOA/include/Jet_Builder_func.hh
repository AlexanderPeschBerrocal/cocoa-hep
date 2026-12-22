#ifndef __JET_BUILDER_FUNC_H__
#define __JET_BUILDER_FUNC_H__


#include <vector>
#include <stdio.h>
#include <iostream>
#include <map>

#include "fastjet/PseudoJet.hh"
#include "fastjet/ClusterSequence.hh"
#include "Config_reader_var.hh"
#include "Jet_Builder_data.hh"

class Jet_Builder_func
{

public:
    void build_jets(std::vector<fastjet::PseudoJet> &input_jets, Jet_Builder_data &jet_data, Jet_parameters jet_par);
    void reset();
    fastjet::ClusterSequence *cs;
    // The jet algorithms and recombination schemes COCOA can build with one
    // radius (Jet_parameters.algorithm and .recombination_scheme). The
    // configuration reader rejects any other name before the run (issue #83);
    // genkt and ee_genkt (need an exponent), ee_kt (no radius) and
    // external_scheme (needs a recombiner) are not supported.
    static const std::map<std::string, fastjet::JetAlgorithm> &algorithms();
    static const std::map<std::string, fastjet::RecombinationScheme> &recombination_schemes();
    static fastjet::JetAlgorithm algorithm(const std::string &algo);
    static fastjet::RecombinationScheme recombination_scheme(const std::string &reco);
};
#endif // __JET_BUILDER_FUNC_H__

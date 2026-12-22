#include "Jet_Builder_func.hh"

void Jet_Builder_func::build_jets(std::vector<fastjet::PseudoJet> &input_jets,
				  Jet_Builder_data &jet_data,
				  Jet_parameters jet_par)
{
	fastjet::JetDefinition jet_def = fastjet::JetDefinition(algorithm(jet_par.algorithm),
								jet_par.radius,
								recombination_scheme(jet_par.recombination_scheme),
								fastjet::Best);
	cs = new fastjet::ClusterSequence(input_jets, jet_def);
	jet_data.jets = sorted_by_pt(cs->inclusive_jets(jet_par.ptmin));
	jet_data.set_n_constituents( input_jets.size() );
}
void Jet_Builder_func::reset()
{
	delete cs;
}
const std::map<std::string, fastjet::JetAlgorithm> &Jet_Builder_func::algorithms()
{
	static const std::map<std::string, fastjet::JetAlgorithm> names = {
		{"kt_algorithm", fastjet::kt_algorithm},
		{"cambridge_algorithm", fastjet::cambridge_algorithm},
		{"antikt_algorithm", fastjet::antikt_algorithm}};
	return names;
}
const std::map<std::string, fastjet::RecombinationScheme> &Jet_Builder_func::recombination_schemes()
{
	static const std::map<std::string, fastjet::RecombinationScheme> names = {
		{"E_scheme", fastjet::E_scheme},
		{"pt_scheme", fastjet::pt_scheme},
		{"pt2_scheme", fastjet::pt2_scheme},
		{"Et_scheme", fastjet::Et_scheme},
		{"Et2_scheme", fastjet::Et2_scheme},
		{"BIpt_scheme", fastjet::BIpt_scheme},
		{"BIpt2_scheme", fastjet::BIpt2_scheme},
		{"WTA_pt_scheme", fastjet::WTA_pt_scheme},
		{"WTA_modp_scheme", fastjet::WTA_modp_scheme}};
	return names;
}
// The names are validated when the configuration is read; .at() only guards
// against a caller that bypasses the reader.
fastjet::JetAlgorithm Jet_Builder_func::algorithm(const std::string &algo)
{
	return algorithms().at(algo);
}
fastjet::RecombinationScheme Jet_Builder_func::recombination_scheme(const std::string &reco)
{
	return recombination_schemes().at(reco);
}

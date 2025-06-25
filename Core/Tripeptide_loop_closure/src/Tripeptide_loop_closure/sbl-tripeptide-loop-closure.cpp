//#include "Workflow_for_tripeptide_loop_closure.hpp"
#define CGAL_USE_MPFI

#include <SBL/CSB/TLC_engine.hpp>
#include "TLC_types.hpp"

using namespace SBL::CSB;

/*
* add options
* parses options and set the TLC_interface
* loads the protein
* creates the engine with the interface
* runs
*/

typedef typename TLC_traits::Polypeptide_chain_representation Polypeptide_chain_representation;
typedef typename TLC_traits::Protein_representation           Protein_representation;
typedef typename TLC_traits::Protein_representation_loader Protein_representation_loader;

typedef typename TLC_traits::TLC_options                      TLC_options;


typedef T_Tripeptide_loop_closure_engine<TLC_traits> Tripeptide_loop_closure_engine;

int main(int argc, char *argv[])
{

  TLC_options options; // class specifying all theoptions: see TLC_types.hpp
  Protein_representation_loader prot_loader; // used to parse the PDB file and build the protein

  // add TLC specific options  to the command line parser
  boost::program_options::options_description description("TLC constraints Loader");
  description.add( prot_loader.add_options() );
  
  boost::program_options::variables_map vm;
  TLC_options::parse_command_line(argc, argv, description, vm, options);
  
  // prepare the loader to load the protein
  typename Protein_representation_loader::Molecular_covalent_structure_loader& prl_mcsl = prot_loader.get_molecular_covalent_structure_loader();
  prl_mcsl.set_loaded_file_paths({options.m_pdb_fpath});
  // prl_mcsl.set_loaded_occupancy_mode(3);
  prl_mcsl.set_loaded_occupancy_mode(1);  // todo xfc check OP_MAX); // xfc; was 3: OP_NONE

  // load the protein
  std::ostream* out = &std::cout; // todo: filestream
  prot_loader.load(false, *out);
  
  // pass the protein instance to the interface, so as to identify the correct chain 
  options.set_protein_and_pcrep( prot_loader.get_protein_representations()[0] );
  
  // run the overall algorithm
  Tripeptide_loop_closure_engine eng(options);
  bool verbose = true;
  eng.run(verbose, std::cout);
  
  return 0;
}


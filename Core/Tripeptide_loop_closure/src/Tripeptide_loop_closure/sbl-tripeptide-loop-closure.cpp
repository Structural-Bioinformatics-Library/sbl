//#include "Workflow_for_tripeptide_loop_closure.hpp"
#define CGAL_USE_MPFI

#include <SBL/CSB/TLC_engine.hpp>

using namespace SBL::CSB;

int main(int argc, char *argv[])
{

  TLC_options interf; // class specifying all theoptions: see TLC_types.hpp
  Protein_representation_loader prot_loader; // used to parse the PDB file and build the protein

  // add TLC specific options  to the command line parser
  boost::program_options::options_description description("TLC constraints Loader");
  description.add( prot_loader.add_options() );
  
  boost::program_options::variables_map vm;
  TLC_options::parse_command_line(argc, argv, description, vm, interf);
  
  // prepare the loader to load the protein
  typename Protein_representation_loader::Molecular_covalent_structure_loader& prl_mcsl = prot_loader.get_molecular_covalent_structure_loader();
  prl_mcsl.set_loaded_file_paths({interf.m_pdb_fpath});
  // prl_mcsl.set_loaded_occupancy_mode(3);
  prl_mcsl.set_loaded_occupancy_mode(1);  // todo xfc check OP_MAX); // xfc; was 3: OP_NONE

  // load the protein
  std::ostream* out = &std::cout; // todo: filestream
  prot_loader.load(false, *out);
  
  // pass the protein instance to the interface, so as to identify the correct chain 
  interf.set_protein_and_pcrep( prot_loader.get_protein_representations()[0] );
  
  // run the overall algorithm
  Tripeptide_loop_closure_engine eng(interf);
  bool verbose = true;
  eng.run(verbose, std::cout);
  
  return 0;
}


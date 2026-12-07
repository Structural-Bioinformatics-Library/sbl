//#include "Workflow_for_tripeptide_loop_closure.hpp"
#define CGAL_USE_MPFI

#include <CGAL/Gmpfr.h>

#include <SBL/CSB/TLC_engine.hpp>
#include <SBL/CSB/TLC_traits.hpp>

using namespace SBL::CSB;

// Selected types used in main()

typedef T_TLC_traits<double, CGAL::Gmpfr> TLC_traits;

typedef typename TLC_traits::Polypeptide_chain_representation Polypeptide_chain_representation;
typedef typename TLC_traits::Protein_representation           Protein_representation;
typedef typename TLC_traits::Protein_representation_loader    Protein_representation_loader;
typedef typename TLC_traits::TLC_options                      TLC_options;


typedef T_Tripeptide_loop_closure_engine<TLC_traits> Tripeptide_loop_closure_engine;

int main(int argc, char *argv[])
{
// 1. load options and the protein
  TLC_options options; // class specifying all theoptions: see TLC_types.hpp
  Protein_representation_loader protein_loader; // used to parse the PDB file and build the protein

  // add TLC specific options  to the command line parser
  boost::program_options::options_description description("TLC constraints Loader");
  description.add( protein_loader.add_options() );
  
  boost::program_options::variables_map vm;
  TLC_options::parse_command_line(argc, argv, description, vm, options);
  
  // prepare the loader to load the protein
  typename Protein_representation_loader::Molecular_covalent_structure_loader& mcsl = protein_loader.get_molecular_covalent_structure_loader();
  // Protein_loader::Molecular_covalent_structure_loader& mcsl = loader.get_molecular_covalent_structure_loader();
  auto& files = mcsl.get_loaded_file_paths();
  options.pdb_fpath() = files[0];
  // mcsl.set_loaded_file_paths({options.pdb_fpath() });
  // auto mode = mcsl.get_loaded_occupancy_mode()
  // mcsl.set_loaded_occupancy_mode(OP_MAX);
  
  // load the protein
  std::ostream* out = &std::cout; // todo: filestream
  protein_loader.load(true, *out);
  auto& chains = mcsl.get_loaded_chains(); 
  char chainid = chains[0][0][0]; // first file / first chain / first char
  
  // 2.run the overall algorithm
  Tripeptide_loop_closure_engine eng(protein_loader.get_protein_representations()[0], chainid, options);
  eng.run(options.verbose(), std::cout);
  
  return 0;
}


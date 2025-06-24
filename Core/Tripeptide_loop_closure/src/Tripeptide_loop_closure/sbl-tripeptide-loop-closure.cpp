//#include "Workflow_for_tripeptide_loop_closure.hpp"
#include "TLC_engine.hpp"

// This function is adding specific options to the Protein_representation_loader (which already has its own options)
void parse_command_line(int argc, char *argv[],boost::program_options::variables_map& vm,  Protein_representation_loader& loader, TLC_interface& interf)
{
  bool help = false;
  
  // Step 1: options
  // NB: these options mirror the data members from the class TLC_interface
  //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
  boost::program_options::options_description description("TLC constraints Loader");
  description.add_options()("filename,f", boost::program_options::value<boost::filesystem::path>(), "Input pdb file(must have .pdb suffix).")
    ("standard-internals,s", boost::program_options::bool_switch()->default_value(false),  "Use standard internal values")
    ("user-defined-internals,i", boost::program_options::value<boost::filesystem::path>(),  "specify internal values using a file")
    ("anchor-positions-file", boost::program_options::value<boost::filesystem::path>(),  "specify anchor positions using a file")
    ("chainid", boost::program_options::value<char>(), "id of the chain in which the loop is found")
    ("resids", boost::program_options::value<std::string>(), "resids(idn) concateneted with eventual insertion codes(cn) in the format id1c1-id2c2-id3c3")
    ("precision-factor,p", boost::program_options::value<double>(), "Allocated space to the mantissa is multiplied by this factor")
    ("show-whole-protein", boost::program_options::bool_switch()->default_value(false),  "add all atom lines outside the concerned segment to output")
    ("show-side-chains", boost::program_options::bool_switch()->default_value(false),  "rotate gap residues in between selected residues together with their side chain and add their side chain to output")
    ("help,h", boost::program_options::bool_switch(&help)->implicit_value(true)->default_value(false), "Print this help message");
  description.add( loader.add_options() );
  
  // add options to vm
  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);
  
  if(argc == 1 || help) {
    std::cout << description << std::endl;
    exit(EXIT_FAILURE);
  }
  
  // Step 2: load-info into TLC_interface
  //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
  assert(vm.count("filename"));
  interf.set_pdb_fpath( vm["filename"].as<boost::filesystem::path>().string() );
  
  assert(vm.count("chainid"));
  interf.set_chainid( vm["chainid"].as<char>() );
  
  // set resids
  assert(vm.count("resids"));
  interf.set_resids( vm["resids"].as<std::string>() );

  // precision factor ???
  double pf = vm.count("anchor-positions-file")!=0 ? vm["precision-factor"].as<double>() : 1;
  interf.set_precision_factor(pf);
  
  // NB: default mode is interf.m_constraints_type = TLC_CONSTRAINTS_DATA
  if(vm["standard-internals"].as<bool>())
    interf.set_constraints_type( TLC_CONSTRAINTS_STD );
  else if(vm.count("user-defined-internals")!=0){
    interf.get_IC_fpath() = vm["user-defined-internals"].as<boost::filesystem::path>().string();
    interf.set_constraints_type( TLC_CONSTRAINTS_FILE_IC );
  }

  if(vm.count("anchor-positions-file")!=0)
    interf.get_anchors_fpath() +=vm["anchor-positions-file"].as<boost::filesystem::path>().string(); // xfc2 += ???

  interf.set_show_side_chains( vm["show-side-chains"].as<bool>() );
  interf.set_show_whole_protein( vm["show-whole-protein"].as<bool>() );

  // ??? ((SBL::Modules::Tripeptide_loop_closure_module&)get_module(v)).get_prefix()=""; // xfc ???
  if(vm.count("output-prefix")!=0)
    interf.set_output_prefix(          vm["output-prefix"].as<std::string>() );

  std::string od = vm.count("directory-output")!=0 ? vm["directory-output"].as<std::string>() : "";
  interf.set_output_directory( od );
}


int main(int argc, char *argv[])
{

  TLC_interface interf; // class specifying all theoptions: see TLC_traits.hpp
  Protein_representation_loader prot_loader; // used to parse the PDB file and build the protein

  // add TLC specific options  to the command line parser
  boost::program_options::variables_map vm;
  parse_command_line(argc, argv, vm, prot_loader, interf);
  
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


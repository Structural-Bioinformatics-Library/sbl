//#include "Workflow_for_tripeptide_loop_closure.hpp"
#include "TLC_engine.hpp"


void parse_command_line(int argc, char *argv[],boost::program_options::variables_map& vm,  Protein_loader& loader)
{

  boost::program_options::options_description description("Constraints Loader");
  description.add_options()("filename,f", boost::program_options::value<boost::filesystem::path>(), "Input pdb file(must have .pdb suffix).")
    ("standard-internals,s", boost::program_options::bool_switch()->default_value(false),  "Use standard internal values")
    ("user-defined-internals,i", boost::program_options::value<boost::filesystem::path>(),  "specify internal values using a file")
    ("anchor-positions-file", boost::program_options::value<boost::filesystem::path>(),  "specify anchor positions using a file")
    ("data-internals", boost::program_options::bool_switch()->default_value(true),  "Use the internals found in data(all backbone atoms in the loop must be present in the file).")
    ("resids", boost::program_options::value<std::string>(), "resids(idn) concateneted with eventual insertion codes(cn) in the format id1c1-id2c2-id3c3")
    ("chainid", boost::program_options::value<char>(), "id of the chain in which the loop is found")
    ("precision-factor,p", boost::program_options::value<double>(), "Allocated space to the mantissa is multiplied by this factor")
    ("show-whole-protein", boost::program_options::bool_switch()->default_value(false),  "add all atom lines outside the concerned segment to output")
    ("show-side-chains", boost::program_options::bool_switch()->default_value(false),  "rotate gap residues in between selected residues together with their side chain and add their side chain to output");
  description.add( loader.add_options() );
  
  // add options to vm
  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);
  
  if(argc == 1 || help) {
    std::cout << description << std::endl;
    exit(EXIT_FAILURE);
  }
  
  // Step 2: load-info into TLC_interface
  assert(vm.count("filename"));
  interf.set_pdb_fpath( vm["filename"].as<boost::filesystem::path>().string() );
  
  // check inter.set_IC_fpath( )      loader->get_internal_file_path()="";
 

 assert(vm.count("chainid"));
  interf.set_chainid( vm["chainid"].as<char>() );
  
  // set resids
  assert(vm.count("resids"));
  interf.set_resids( vm["resids"].as<std::string>() );

  // precision factor ???
  double pf = vm.count("anchor-positions-file")!=0 ? vm["precision-factor"].as<double>() : 1;
  interf.set_precision_factor(pf);

 
      loader->use_data()=vm["data-internals"].as<bool>();
      if(vm["standard-internals"].as<bool>()){
          loader->use_standard_internal()=vm["standard-internals"].as<bool>();
          loader->use_internal_file()=false;
          loader->use_data()=false;
      }
      else if(vm.count("user-defined-internals")!=0)
      {
         loader->use_data()=false;
         loader->use_internal_file()=true;
         loader->get_internal_file_path()=vm["user-defined-internals"].as<boost::filesystem::path>().string();
      }
      else
        loader->use_data()=vm["data-internals"].as<bool>();
      if(vm.count("anchor-positions-file")!=0)
      {
         loader->use_anchor_file()=true;
         loader->get_internal_file_path()+=vm["anchor-positions-file"].as<boost::filesystem::path>().string();
      }
      else
          loader->use_anchor_file()=false;

       inter.set_show_side_chains( vm["show-side-chains"].as<bool>() );
       interf.set_show_whole_protein( vm["show-whole-protein"].as<bool>() );




      ((SBL::Modules::Tripeptide_loop_closure_module&)get_module(v)).get_prefix()="";
      if(vm.count("output-prefix")!=0)
         ((SBL::Modules::Tripeptide_loop_closure_module&)get_module(v)).get_prefix()=vm["output-prefix"].as<std::string>();
      ((SBL::Modules::Tripeptide_loop_closure_module&)get_module(v)).get_outputfolder()="";
      if(vm.count("directory-output")!=0)
         ((SBL::Modules::Tripeptide_loop_closure_module&)get_module(v)).get_outputfolder()=vm["directory-output"].as<std::string>();

      // Step 3

	  typename Protein_loader::Molecular_covalent_structure_loader& prl_mcsl = loader.get_molecular_covalent_structure_loader();
	  prl_mcsl.set_loaded_file_paths({m_pdb_file_path});

	  // prl_mcsl.set_loaded_occupancy_mode(3);
	  prl_mcsl.set_loaded_occupancy_mode(1);  // todo xfc check OP_MAX); // xfc; was 3: OP_NONE
	  loader.load(false, out);


	  // Todo: create TLC_interface
	  m_prot = loader.get_protein_representations()[0];
}


int main(int argc, char *argv[])
{
  // Workflow_for_Tripeptide_loop_closure workflow;
  // workflow.parse_command_line(argc, argv);
  // workflow.set_loader_options(argc, argv);
  // workflow.load();
  // workflow.initialize();
  // workflow.start();

  Protein_loader loader;
  Protein_loader::Molecular_covalent_structure_loader& mcsl = loader.get_molecular_covalent_structure_loader();

  // xfc todo define loader() for protein
  boost::program_options::variables_map vm;
  parse_command_line(argv, argc, vm, loader);

  // if (vm.count("mode")){}

  Tripeptide_loop_closure_engine eng;

  std::ostream* out = &std::cout; // todo: filestream
  bool verbose = true;
  eng.run(verbose, std::cout);
  
  return 0;
}


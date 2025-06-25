#define CGAL_USE_MPFI
#define CMAKE_BUILD_TYPE Release

//! [includes]
#include <SBL/IO/Tripeptide_constraints_loader_from_pdb.hpp>
#include <SBL/Modules/Tripeptide_loop_closure_module.hpp>
namespace boost_po = boost::program_options;


class WordDelimitedBydash : public std::string
{};
std::istream& operator>>(std::istream& is, WordDelimitedBydash& output)
{
   std::getline(is, output, '-');
   return is;
}

class Workflow_for_Tripeptide_loop_closure : public SBL::Modules::Module_based_workflow
{
public:
  SBL::Modules::Module_based_workflow::Vertex v;
  SBL::IO::Tripeptide_constraints_loader_from_pdb* loader;
  Workflow_for_Tripeptide_loop_closure(): SBL::Modules::Module_based_workflow("workflow_Tripeptide_loop_closure")
  {
    v = this->register_module<SBL::Modules::Tripeptide_loop_closure_module>("Tripeptide loop closure");
    this->set_start_module(v);
    loader = this->add_loader<SBL::IO::Tripeptide_constraints_loader_from_pdb>("Tripeptide constraints loader");
  }
  void set_loader_options(int argc, char *argv[])
  {

      boost::program_options::variables_map vm;
      boost::program_options::options_description  description=*get_options();
      boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
      boost::program_options::notify(vm);
      loader->get_chain_id()=vm["chainid"].as<char>();

      std::istringstream iss(vm["resids"].as<std::string>());
      std::vector<std::string> resids((std::istream_iterator<WordDelimitedBydash>(iss)),std::istream_iterator<WordDelimitedBydash>());
      loader->get_res_ids()=resids;
      if(vm.count("anchor-positions-file")!=0)
        loader->get_precision_factor()=vm["precision-factor"].as<double>();
      else
          loader->get_precision_factor()=1;
      loader->get_pdb_file_path()=vm["filename"].as<boost::filesystem::path>().string();
      loader->get_internal_file_path()="";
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

      ((SBL::Modules::Tripeptide_loop_closure_module&)get_module(v)).show_side_chains()=vm["show-side-chains"].as<bool>();
      ((SBL::Modules::Tripeptide_loop_closure_module&)get_module(v)).show_whole_protein()=vm["show-whole-protein"].as<bool>();
      ((SBL::Modules::Tripeptide_loop_closure_module&)get_module(v)).get_prefix()="";
      if(vm.count("output-prefix")!=0)
         ((SBL::Modules::Tripeptide_loop_closure_module&)get_module(v)).get_prefix()=vm["output-prefix"].as<std::string>();
      ((SBL::Modules::Tripeptide_loop_closure_module&)get_module(v)).get_outputfolder()="";
      if(vm.count("directory-output")!=0)
         ((SBL::Modules::Tripeptide_loop_closure_module&)get_module(v)).get_outputfolder()=vm["directory-output"].as<std::string>();
  }

  void initialize()
  {
      ((SBL::Modules::Tripeptide_loop_closure_module&)get_module(v)).get_pdb_file_path()=loader->get_pdb_file_path();
      ((SBL::Modules::Tripeptide_loop_closure_module&)get_module(v)).get_res_ids()=loader->get_res_ids();
      ((SBL::Modules::Tripeptide_loop_closure_module&)get_module(v)).get_chain_id()=loader->get_chain_id();
      ((SBL::Modules::Tripeptide_loop_closure_module&)get_module(v)).get_P0()=loader->get_P0();
      ((SBL::Modules::Tripeptide_loop_closure_module&)get_module(v)).get_constraints()=loader->get_constraints();
      //((SBL::Modules::Tripeptide_loop_closure_module&)get_module(v)).prot= &(loader->prot);
  }
};


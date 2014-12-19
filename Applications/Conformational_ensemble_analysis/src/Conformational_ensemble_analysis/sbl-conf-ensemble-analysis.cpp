#include "Conformational_ensemble_analysis_traits.hpp"
#include <SBL/Modules/Module_manager_base.hpp>

  
    
// // typedef T_Conformational_ensemble_density_function_from_neighbors<K>              Elevated_graph_function;
// // typedef T_Conformational_ensemble_density_function_from_distance_to_neighbors<K>  Elevated_graph_function;
// typedef T_Conformational_ensemble_density_function_from_inverse_distance_to_neighbors<K>  Elevated_graph_function;
// // typedef T_Conformational_ensemble_density_function_from_gaussian<K>               Elevated_graph_function;



// The manager
//i===============================================================================
// First, define the manager of this application, which uses a file
// loader for conformations in a file
class My_manager : public SBL::Modules::Module_manager_base
{

public:

  typedef SBL::Modules::Module_manager_base Base;

  // The file loader used for loading integers
  Conformations_loader        conformations_loader;

  Sampling_diversity_module   sampling_diversity;
  NNG_module                  build_nng;
  MST_module                  mst_of_nng;
  Watershed_transform_module  clustering_engine;
  Maxima_to_reference_module  maxima_to_ref;

  // Initialize the manager by initializing the input of the MST for NNG _module class
  My_manager() : Base("sbl-conf-ensemble-analysis")
  {
    Base::add_helper("Various analysis on conformational ensembles: sampling diversity, density-based clustering, comparison to reference sets of critical points.\nThe input consists of conformations in PDB or Point_d format.");
    
    //add the file loader to the manager
    Base::register_loader(conformations_loader);

    Base::register_module(sampling_diversity, Sampling_diversity_input(conformations_loader), 
			  "Sampling diversity analysis...", true);
    Base::register_module(build_nng, NNG_input(conformations_loader), 
			  "Building the Nearest Neighbor Graph of the Conformation Ensemble...", true);
    Base::register_module(mst_of_nng, MST_input(build_nng), 
			  "Minimal Spanning Tree of the input Nearest Neighbor Graph...", false);
    Base::register_module(clustering_engine, Watershed_transform_input(build_nng), 
			  "Clustering Analysis of the NNG using Watershed Transform...", true);
    Base::register_module(maxima_to_ref, Maxima_to_reference_input(build_nng, clustering_engine), 
			  "Compares the Maxima from the clustering to reference samples...", true);

  }

  void dump_xml_summary(){

    // m_output_prefix + 
    std::string filename =  "test_conf_ea.xml";
    std::ofstream out(filename.c_str());

    boost::archive::xml_oarchive* ar_conf_ensemble_analysis  = new  typename boost::archive::xml_oarchive(out);

    *ar_conf_ensemble_analysis << boost::serialization::make_nvp("sampling_diversity", sampling_diversity);
    *ar_conf_ensemble_analysis << boost::serialization::make_nvp("mst_of_nng", mst_of_nng);
    *ar_conf_ensemble_analysis << boost::serialization::make_nvp("maxima_to_ref", maxima_to_ref);
 
    
    delete ar_conf_ensemble_analysis;
  }

};//end My_manager


// Main
//i===============================================================================
int main(int argc, char *argv[])
{
  My_manager manager;
  manager.parse_command_line(argc, argv);
  manager.run_application();
  manager.dump_xml_summary();
  
  return 0;
}

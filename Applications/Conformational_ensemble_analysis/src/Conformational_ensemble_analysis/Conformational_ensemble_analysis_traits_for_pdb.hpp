#ifndef _CONFORMATIONAL_ENSEMBLE_ANALYSIS_TRAITS_FOR_PDB_HPP_
#define _CONFORMATIONAL_ENSEMBLE_ANALYSIS_TRAITS_FOR_PDB_HPP_

#include <SBL/Models/Elevated_sample.hpp>
#include <SBL/Models/PDB_file_loader.hpp>

#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>

#include "Conformational_ensemble_density_functions.hpp"
#include <SBL/GT/Morse_theory_based_watershed_transform.hpp>

#include "Conformational_ensemble_sampling_diversity_module.hpp"
#include <SBL/Modules/Nearest_neighbors_graph_builder_module.hpp>
#include "Conformational_ensemble_MST_module.hpp"
#include <SBL/Modules/Morse_theory_based_watershed_transform_module.hpp>
#include "Conformational_ensemble_maxima_to_reference_module.hpp"

//List of classes
struct Conformational_ensemble_analysis_traits_for_pdb;
class Sampling_diversity_input;
class NNG_input;
class MST_input;
class Watershed_transform_input;
class Maxima_to_reference_input;

struct Conformational_ensemble_analysis_traits_for_pdb
{

  //Required by all the modules
  typedef SBL::Models::T_Elevated_sample<> Conformation;

  //Required by sampling diversity: representation of an atom of the conformation
  typedef CGAL::Cartesian<double>::Point_3 Point_3;

  //Nearest Neighbors Graph definition:
  typedef boost::property<boost::edge_weight_t, Conformation::Kernel::FT>                                    Edge_property;

  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, Conformation, Edge_property>   Nearest_neighbors_graph;

  typedef SBL::CSB::T_Least_RMSD_cartesian<Conformation>                                                     Nearest_neighbors_distance;

  typedef SBL::CSB::T_Least_RMSD_cartesian<Conformation>                                                     Distance;

  template <class DistanceType>
  struct Nearest_neighbors_query : public SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >
  {
    inline Nearest_neighbors_query(DistanceType& dist) : SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >(dist){}
  };//end struct Nearest_neighbors_query 
  
  //For Watershed Transform Engine
  struct Elevated_graph_traits
  {

    typedef Conformation::Kernel                                                        K;

    typedef Nearest_neighbors_graph                                                     Graph;
    
    // typedef T_Conformational_ensemble_density_function_from_neighbors<K>              Elevated_graph_function;
    // typedef T_Conformational_ensemble_density_function_from_distance_to_neighbors<K>  Elevated_graph_function;
    typedef T_Conformational_ensemble_density_function_from_inverse_distance_to_neighbors<K>  Elevated_graph_function;
    // typedef T_Conformational_ensemble_density_function_from_gaussian<K>               Elevated_graph_function;
  };

};//end Conformational_ensemble_analysis_traits_for_pdb


typedef SBL::Models::T_PDB_file_loader<>                    Conformations_loader;

// Sampling Diversity Module
//i===============================================================================
class Sampling_diversity_input : public SBL::Modules::Module_input
{
  Conformations_loader* file_loader_ptr;
  std::vector<Conformational_ensemble_analysis_traits_for_pdb::Conformation> conformations;
public:
  inline Sampling_diversity_input(Conformations_loader& file_loader)
    : file_loader_ptr(&file_loader)
  {}
  inline Sampling_diversity_input(void)
    : file_loader_ptr(NULL)
  {assert(false);}

  inline std::vector<Conformational_ensemble_analysis_traits_for_pdb::Conformation>::iterator points_begin() 
  {
    assert(file_loader_ptr != NULL); 
    if(conformations.empty())
      for(unsigned i =  0; i < this->file_loader_ptr->get_number_of_data(); i++)
      	this->make_conformation(this->file_loader_ptr->get_data(i).get_model(this->file_loader_ptr->get_model_number()).atoms_begin(),
				this->file_loader_ptr->get_data(i).get_model(this->file_loader_ptr->get_model_number()).atoms_end(),
				std::back_inserter(conformations));
    return conformations.begin();
  }
  inline std::vector<Conformational_ensemble_analysis_traits_for_pdb::Conformation>::iterator points_end() 
  {
    assert(file_loader_ptr != NULL);
    if(conformations.empty())
      for(unsigned i =  0; i < this->file_loader_ptr->get_number_of_data(); i++)
      	this->make_conformation(this->file_loader_ptr->get_data(i).get_model(this->file_loader_ptr->get_model_number()).atoms_begin(),
				this->file_loader_ptr->get_data(i).get_model(this->file_loader_ptr->get_model_number()).atoms_end(),
				std::back_inserter(conformations));
    return conformations.end();
  }

  template <class InputIterator, class OutputIterator>
  OutputIterator make_conformation(InputIterator begin, InputIterator end, OutputIterator out)const
  {
    std::vector<typename Conformational_ensemble_analysis_traits_for_pdb::Conformation::Kernel::FT> coordinates;
    for(InputIterator it = begin; it != end; it++)
      {
	coordinates.push_back((*it).x());
	coordinates.push_back((*it).y());
	coordinates.push_back((*it).z());
      }
    *out = typename Conformational_ensemble_analysis_traits_for_pdb::Conformation(coordinates.size(), coordinates.begin(), coordinates.end());
    return out;    
  }
}; 

typedef SBL::Modules::T_Conformational_ensemble_sampling_diversity_module
<Sampling_diversity_input, Conformational_ensemble_analysis_traits_for_pdb>        Sampling_diversity_module;

// NNG Module input and the module itself
//i===============================================================================
class NNG_input : public SBL::Modules::Module_input
{
  Conformations_loader* file_loader_ptr;
  std::vector<Conformational_ensemble_analysis_traits_for_pdb::Conformation> conformations;
public:

  //Second define the constructor that will initialize these data
  //structures,
  NNG_input(Conformations_loader& file_loader)
    : file_loader_ptr(&file_loader)
  {}
  NNG_input()
    : file_loader_ptr(NULL)
  {assert(false);}

  inline std::vector<Conformational_ensemble_analysis_traits_for_pdb::Conformation>::iterator points_begin() 
  {
    assert(file_loader_ptr != NULL); 
    if(conformations.empty())
      for(unsigned i =  0; i < this->file_loader_ptr->get_number_of_data(); i++)
      	this->make_conformation(this->file_loader_ptr->get_data(i).get_model(this->file_loader_ptr->get_model_number()).atoms_begin(),
				this->file_loader_ptr->get_data(i).get_model(this->file_loader_ptr->get_model_number()).atoms_end(),
				std::back_inserter(conformations));
    return conformations.begin();
  }
  inline std::vector<Conformational_ensemble_analysis_traits_for_pdb::Conformation>::iterator points_end() 
  {
    assert(file_loader_ptr != NULL);
    if(conformations.empty())
      for(unsigned i =  0; i < this->file_loader_ptr->get_number_of_data(); i++)
      	this->make_conformation(this->file_loader_ptr->get_data(i).get_model(this->file_loader_ptr->get_model_number()).atoms_begin(),
				this->file_loader_ptr->get_data(i).get_model(this->file_loader_ptr->get_model_number()).atoms_end(),
				std::back_inserter(conformations));
    return conformations.end();
  }

  template <class InputIterator, class OutputIterator>
  OutputIterator make_conformation(InputIterator begin, InputIterator end, OutputIterator out)const
  {
    std::vector<typename Conformational_ensemble_analysis_traits_for_pdb::Conformation::Kernel::FT> coordinates;
    for(InputIterator it = begin; it != end; it++)
      {
	coordinates.push_back((*it).x());
	coordinates.push_back((*it).y());
	coordinates.push_back((*it).z());
      }
    *out = typename Conformational_ensemble_analysis_traits_for_pdb::Conformation(coordinates.size(), coordinates.begin(), coordinates.end());
    return out;    
  }
    
};

typedef SBL::Modules::T_Nearest_neighbors_graph_builder_module
<NNG_input, Conformational_ensemble_analysis_traits_for_pdb>                       NNG_module;

// Module input for the MST computation of the NNG and the module itself
//i===============================================================================
class MST_input : public SBL::Modules::Module_input
{
  NNG_module* nng_builder_module_ptr;  
public:
  inline MST_input(NNG_module& nng_builder_module)
    : nng_builder_module_ptr(&nng_builder_module)
  {}
  
  inline Conformational_ensemble_analysis_traits_for_pdb::Nearest_neighbors_graph& get_nearest_neighbors_graph(void)
  {return this->nng_builder_module_ptr->get_nearest_neighbors_graph();}
};


typedef SBL::Modules::T_Conformational_ensemble_MST_module
<MST_input, Conformational_ensemble_analysis_traits_for_pdb>                       MST_module;

// The module input and the module itself
//i===============================================================================
class Watershed_transform_input : public SBL::Modules::Module_input
{
  NNG_module* nng_builder_module_ptr;
public:

  //Second define the constructor that will initialize these data
  //structures,
  Watershed_transform_input(NNG_module& nng_builder_module)
    : nng_builder_module_ptr(&nng_builder_module)
  {}

  Conformational_ensemble_analysis_traits_for_pdb::Nearest_neighbors_graph& get_graph(){return this->nng_builder_module_ptr->get_nearest_neighbors_graph();}    
};

typedef SBL::Modules::T_Morse_theory_based_watershed_transform_module
<Watershed_transform_input, Conformational_ensemble_analysis_traits_for_pdb, true> Watershed_transform_module;

// The module input and the module itself
//i===============================================================================
class Maxima_to_reference_input : public SBL::Modules::Module_input
{
  NNG_module* nng_builder_module_ptr;
  Watershed_transform_module* clustering_module_ptr;
  std::map<unsigned, Conformational_ensemble_analysis_traits_for_pdb::Conformation> maxima;

public:

  //Second define the constructor that will initialize these data
  //structures,
  Maxima_to_reference_input(NNG_module& nng_builder_module, Watershed_transform_module& clustering_module)
    : nng_builder_module_ptr(&nng_builder_module),
      clustering_module_ptr(&clustering_module)
  {}

  std::map<unsigned, Conformational_ensemble_analysis_traits_for_pdb::Conformation>&
  get_maxima()
  {
    if(maxima.empty())
      {
	std::vector<boost::graph_traits<Conformational_ensemble_analysis_traits_for_pdb::Nearest_neighbors_graph>::vertex_descriptor>
	  maxima_vertices;
	clustering_module_ptr->get_watershed_transform_for_maxima().get_maxima(std::back_inserter(maxima_vertices));
	for(unsigned i = 0; i < maxima_vertices.size(); i++)
	  maxima.insert(std::make_pair(maxima_vertices[i], nng_builder_module_ptr->get_nearest_neighbors_graph()[maxima_vertices[i]]));
      }
    return maxima;
  }

};

typedef SBL::Modules::T_Conformational_ensemble_maxima_to_reference_module
<Maxima_to_reference_input, Conformational_ensemble_analysis_traits_for_pdb> Maxima_to_reference_module;



#endif

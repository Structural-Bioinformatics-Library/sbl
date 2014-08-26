#ifndef _ENERGY_LANDSCAPE_ANALYSIS_TRAITS_HPP_
#define _ENERGY_LANDSCAPE_ANALYSIS_TRAITS_HPP_

#include <SBL/Models/Elevated_sample.hpp>
#include "Numbers_file_loader.hpp"
#include <SBL/Models/Points_d_file_loader.hpp>
#include "Transition_graph_loader.hpp"

#include <SBL/CSB/Transition_graph_traits_with_vertex_transitions.hpp>
#include <SBL/CSB/Transition_graph_traits_with_edge_transitions.hpp>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include <SBL/CADS/Elevated_graph_traits.hpp>
#include <SBL/GT/Morse_theory_based_watershed_transform.hpp>

#include "Energy_landscape_transition_graph_topology_module.hpp"
#include "Energy_landscape_transition_graph_landmarks_paths_module.hpp"
#include <SBL/Modules/Morse_theory_based_watershed_transform_module.hpp>

#include <SBL/IO/Transition_graph_serialize.hpp>



//List of classes
struct Energy_landscape_analysis_traits;
class Transition_graph_topology_input;
class Landmark_paths_input;
class Watershed_transform_input;

struct Energy_landscape_analysis_traits
{

  typedef SBL::Models::T_Elevated_sample<>                               EL_sample;

  typedef EL_sample*                                                     EL_sample_rep;

  typedef SBL::CSB::T_Least_RMSD_cartesian<EL_sample>                    Distance;

  //  typedef SBL::CSB::T_Transition_graph_traits_with_vertex_transitions
  //<EL_sample_rep, double, boost::vecS, boost::vecS>                      Transition_graph_traits;
  typedef SBL::CSB::T_Transition_graph_traits_with_edge_transitions
  <EL_sample_rep, double, boost::vecS, boost::vecS>                      Transition_graph_traits;
  typedef SBL::CSB::T_Transition_graph_traits_with_vertex_transitions
  <EL_sample_rep, double, boost::vecS, boost::vecS>                      Transition_graph_traits_vertex;
  
  //For Watershed Transform Engine
  struct Elevated_graph_traits
  {

    typedef EL_sample::Kernel                                                    K;

    typedef Transition_graph_traits_vertex::Graph                                       Graph;

    struct Get_energy
    {
      typedef double FT;
      inline const FT& operator()(const EL_sample_rep& sample)const
      {
	return SBL::Models::get_sample(sample).get_height();
      }
    };//end struct Get_energy

    typedef SBL::CADS::T_Elevated_graph_function<Get_energy>                     Elevated_graph_function;
  };//end struct Elevated_graph_traits

};//end Energy_landscape_analysis_traits


typedef SBL::Models::T_Transition_graph_loader
<boost::archive::xml_iarchive,
 Energy_landscape_analysis_traits::Transition_graph_traits>  Transition_graph_loader;

typedef SBL::Models::T_Numbers_file_loader< Energy_landscape_analysis_traits::EL_sample::Kernel::FT>  Energies_loader;

// Sampling Diversity Module
//i===============================================================================
class Transition_graph_topology_input : public SBL::Modules::Module_input
{

public:
  Transition_graph_loader* m_loader;
  Energies_loader*         m_energies_loader;
  const std::vector<char>& m_modes;
  
  inline Transition_graph_topology_input(Transition_graph_loader* loader, Energies_loader* energies_loader, const std::vector<char>& modes)
    : m_loader(loader),
      m_energies_loader(energies_loader),
      m_modes(modes)
  {
  }


  inline Energy_landscape_analysis_traits::Transition_graph_traits::Graph*
  get_transition_graph(void)
  {
    for(unsigned i = 0; i < m_modes.size(); i++)
      if(m_modes[i] == 't')
	{
#warning (The energies are actually stored in the transition graph, but it would be better to store them in another file, and to loadthem here.)
	  return &this->m_loader->get_data();
	}
    return NULL;
  }
}; 

typedef SBL::Modules::T_Energy_landscape_transition_graph_topology_module
<Transition_graph_topology_input, Energy_landscape_analysis_traits>        Transition_graph_topology_module;


// Landmark Paths Module
//i===============================================================================
class Landmark_paths_input : public SBL::Modules::Module_input
{

public:

  Transition_graph_loader* m_loader;
  const std::vector<char>& m_modes;
  inline Landmark_paths_input(Transition_graph_loader* loader, const std::vector<char>& modes)
    : m_loader(loader),
      m_modes(modes)
  {
  }


  inline Energy_landscape_analysis_traits::Transition_graph_traits::Graph*
  get_graph(void)
  {
    for(unsigned i = 0; i < m_modes.size(); i++)
      if(m_modes[i] == 'l')
	return &this->m_loader->get_data();
    return NULL;
  }
}; 

typedef SBL::Modules::T_Energy_landscape_transition_graph_landmarks_paths_module
<Landmark_paths_input, Energy_landscape_analysis_traits>        Landmark_paths_module;


// The module input and the module itself
//i===============================================================================
class Watershed_transform_input : public SBL::Modules::Module_input
{
public:

  Transition_graph_loader* m_loader;
  const std::vector<char>& m_modes;
  Energy_landscape_analysis_traits::Transition_graph_traits_vertex::Graph m_G;

  SBL::CSB::T_Transition_graph_converter<Energy_landscape_analysis_traits::Transition_graph_traits,
					 Energy_landscape_analysis_traits::Transition_graph_traits_vertex> m_converter;

  //Second define the constructor that will initialize these data
  //structures,
  Watershed_transform_input(Transition_graph_loader* loader, const std::vector<char>& modes)
    : m_loader(loader),
      m_modes(modes)
  {
  }


  inline Energy_landscape_analysis_traits::Transition_graph_traits_vertex::Graph&
  get_graph(void)
  {
    for(unsigned i = 0; i < m_modes.size(); i++)
      if(m_modes[i] == 'p')
	{
	  if(boost::num_vertices(this->m_G) == 0)
	    this->m_converter(this->m_loader->get_data(), this->m_G);
	}
    return this->m_G;
  }
};

typedef SBL::Modules::T_Morse_theory_based_watershed_transform_module
<Watershed_transform_input, Energy_landscape_analysis_traits, false> Watershed_transform_module;

#endif

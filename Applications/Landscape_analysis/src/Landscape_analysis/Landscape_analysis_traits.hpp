#ifndef _LANDSCAPE_ANALYSIS_TRAITS_HPP_
#define _LANDSCAPE_ANALYSIS_TRAITS_HPP_


/**
\file Landscape_analysis_traits.hpp

   \brief Instantiations of the types in Core with types in Models for using Landscape_analysis_traits.

   \author Tom Dreyfus

 */

//Biological models

#ifndef _SBL_MODELS_POINTS_D_FILE_LOADER_HPP_
#include <SBL/Models/Points_d_file_loader.hpp>
#endif

#ifndef _SBL_MODELS_TRANSITION_PATHS_FILE_LOADER_HPP_
#include <SBL/Models/Transition_paths_file_loader.hpp>
#endif

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

//List of classes
template <class MolecularConformation>
struct T_Landscape_analysis_traits;


/**
   \addPackageComponent{Landscape_analysis_traits, T_Landscape_analysis_traits
   ,
   Traits class defining the types used in the package,

   \tparam MolecularConformation Representation of a molecular conformation as a d-dimensional point.
 }
*/
template <class MolecularConformation>
struct T_Landscape_analysis_traits
{

  //Types

public:

  typedef T_Landscape_analysis_traits<MolecularConformation>   Self;

  typedef MolecularConformation                                                Conformation;
    
  typedef SBL::Models::T_Points_d_file_loader<Conformation>                    Conformations_file_loader;

  enum Morse_index
    {
      MORSE_UNDEFINED = -1,
      MORSE_MINIMUM = 0,
      MORSE_SADDLE_1= 1
    };

  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, 
				std::pair<Morse_index, Conformation> >         Transition_graph;

  typedef boost::graph_traits<Transition_graph>                                Transition_graph_traits;
    
  typedef SBL::Models::T_Transition_paths_file_loader
  <typename Transition_graph_traits::vertex_descriptor>                        Transition_paths_file_loader;

};//end struct T_Landscape_analysis_traits

#endif

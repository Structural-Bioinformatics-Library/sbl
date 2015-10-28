#ifndef _LANDSCAPE_ANALYSIS_TRAITS_HPP_
#define _LANDSCAPE_ANALYSIS_TRAITS_HPP_


/**
\file Landscape_analysis_traits.hpp

   \brief Instantiations of the types in Core with types in Models for using Landscape_analysis_traits.

   \author Tom Dreyfus

 */

#ifndef _SBL_MODELS_POINTS_D_FILE_LOADER_HPP_
#include <SBL/Models/Points_d_file_loader.hpp>
#endif

#ifndef _SBL_MODELS_TRANSITION_PATHS_FILE_LOADER_HPP_
#include <SBL/Models/Transition_paths_file_loader.hpp>
#endif

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

#ifndef _SBL_CSB_LEAST_RMSD_CARTESIAN_HPP_
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#endif

#ifndef _SBL_CADS_UNION_FIND_HPP__
#include <SBL/CADS/Union_find.hpp>
#endif

//List of classes
template <class MolecularConformation>
struct T_Landscape_analysis_traits;


/**
   \sbl_add_package_main_class{Landscape_analysis_traits, T_Landscape_analysis_traits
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

  typedef T_Landscape_analysis_traits<MolecularConformation>                   Self;

  typedef MolecularConformation                                                Conformation;

  typedef typename Conformation::R::FT                                         FT;
    
  typedef SBL::Models::T_Points_d_file_loader<Conformation>                    Conformations_file_loader;

  enum Morse_index
    {
      MORSE_UNDEFINED = -1,
      MORSE_MINIMUM = 0,
      MORSE_SADDLE_1= 1
    };

  typedef std::pair<Morse_index, Conformation>                                 Vertex_property;

  typedef boost::property<boost::edge_weight_t, FT>                            Edge_property;

  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, 
				Vertex_property, Edge_property>                Transition_graph;

  typedef boost::graph_traits<Transition_graph>                                Transition_graph_traits;
    
  typedef SBL::Models::T_Transition_paths_file_loader
  <typename Transition_graph_traits::vertex_descriptor>                        Transition_paths_file_loader;

  typedef SBL::CSB::T_Least_RMSD_cartesian<Conformation>                       Lrmsd;

  typedef SBL::CADS::Union_find_default                                        Union_find;

};//end struct T_Landscape_analysis_traits

#endif

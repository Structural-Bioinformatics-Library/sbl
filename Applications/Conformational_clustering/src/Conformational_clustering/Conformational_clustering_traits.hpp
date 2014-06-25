#ifndef _CONFORMATIONAL_CLUSTERING_TRAITS_HPP_
#define _CONFORMATIONAL_CLUSTERING_TRAITS_HPP_ 

/**
   \file Conformational_clustering_traits.hpp

   \brief Instantiations of the types in Core with types in Models for Conformational_clustering.

   \author Tom Dreyfus

 */

#ifndef _SBL_MODELS_POINTS_D_FILE_LOADER_HPP_
#include <SBL/Models/Points_d_file_loader.hpp>
#endif

#ifndef _SBL_CADS_ELEVATED_GRAPH_TRAITS_HPP_
#include "SBL/CADS/Elevated_graph_traits.hpp"
#endif

#ifndef _SBL_GT_MORSE_THEORY_BASED_WATERSHED_TRANSFORM_HPP_
#include <SBL/GT/Morse_theory_based_watershed_transform.hpp>
#endif

#ifndef _SBL_CADS_ANN_METRIC_SPACE_PROXIMITY_TREE_HPP_
#include "SBL/CADS/ANN_metric_space_proximity_tree.hpp"
#endif

#ifndef _SBL_CADS_ANN_META_HPP_
#include "SBL/CADS/ANN_meta.hpp"
#endif

#ifndef _SBL_MODULES_MORSE_THEORY_BASED_WATERSHED_TRANSFORM_MODULE_HPP_
#include <SBL/Modules/Morse_theory_based_watershed_transform_module.hpp>
#endif

#ifndef _SBL_MODULES_NEAREST_NEIGHBORS_GRAPH_BUILDER_MODULE_HPP_
#include <SBL/Modules/Nearest_neighbors_graph_builder_module.hpp>
#endif

//List of classes
template <class SampleRep, class DistanceBase, class ElevatingFunction>
class T_Conformational_clustering_traits;
template <class Traits> struct T_NNG_builder_module;
template <class Traits> struct T_Watershed_transform_module;


/**
   \addPackageComponent{Conformational_clustering, T_Conformational_clustering_traits
   ,
   Traits class defining the types used in the package,

   \tparam SampleRep Representation of a sample in a d-dimensional
   space.  There is no strict requirement on the representation of a
   sample\, so any model can be used at this point. A simple example
   of sample is the d-dimensional point from the CGAL library
   (CGAL::Point_d)\, allowing to represent for example a molecular
   conformation.
   

   \tparam FileLoader Model of a loader for a file containing the
   input samples.  A number of models are avalaible from the package
   \refPackage{FileLoader}. The \refPackage{FileLoader} has to comply
   with the SampleRep model (if SampleRep is CGAL::Point_d\, then the
   file loader will be a loader of CGAL::Point_d\, e.g
   SBL::Models::T_Points_d_file_loader).

   \tparam DistanceFunction Distance between two samples (e.g\, the
   euclidean distance in dimension d).  It is a functor taking as
   arguments two points and returning the distance between the
   points. It has to define the Point type (here\, a pointer over a
   sample)\, and the number type FT used for representing the
   distance.
   
   \tparam ElevatedGraphTraits Traits class defining the types for
   using an elevated graph. As referred in the package
   \refPackage{Elevated_graph_traits}\, an elevated graph is just a
   graph with a function defined over the vertices and edges of the
   graph: if a vertex is the argument\, the height of the vertex is
   returned; if an edge is the argument\, the pseudo-gradient is
   returned. Three example of elevating functions are proposed:
   T_Conformational_clustering_density_function_from_neighbors\,
   T_Conformational_clustering_density_function_from_distance_to_neighbors\,
   T_Conformational_clustering_density_function_from_gaussian . By
   default\, the second one is used.
   
 }
*/
template <class SampleRep, class DistanceBase, class ElevatingFunction>
class T_Conformational_clustering_traits
{

      //Types

public:

  typedef SampleRep                                                              Sample;

  typedef SBL::Models::T_Points_d_file_loader<Sample>                            File_loader;

  typedef DistanceBase                                                           Nearest_neighbors_distance;

  typedef boost::adjacency_list<boost::vecS, boost::vecS, 
				boost::undirectedS,
				Sample, 
				boost::property<boost::edge_weight_t, typename DistanceBase::FT> >    Nearest_neighbors_graph;
  
  template <class DistanceType>
  struct Nearest_neighbors_query : public SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >
  {
    inline Nearest_neighbors_query(DistanceType& dist) : SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >(dist){}
  };

  struct Elevated_graph_traits
  {
    typedef Nearest_neighbors_graph Graph;

    typedef ElevatingFunction Elevated_graph_function;
  };

  //! Maxima version of the engine used for building the clusters of samples (see \refPackage{Morse_theory_based_watershed_transform}).
  typedef SBL::GT::T_Morse_theory_based_watershed_transform_for_maxima<Elevated_graph_traits> Watershed_transform;

  //! @}

};//end class T_Conformational_clustering_traits

///////////////////////////////////////////////////////////////////////////////////////////////////:::
//Input of  NNG Builder module
template <class Traits>
struct T_NNG_builder_module : public SBL::Modules::T_Nearest_neighbors_graph_builder_module<Traits>
{
  struct Module_input : public SBL::Modules::T_Nearest_neighbors_graph_builder_module<Traits>::Module_input
  {

    //Attributes of the module input: 
    //-- Base::points

    typedef typename SBL::Modules::T_Nearest_neighbors_graph_builder_module<Traits>::Module_input Base;
    typename Traits::File_loader* file_loader_ptr;
    inline Module_input(typename Traits::File_loader& file_loader)
      : Base(),
	file_loader_ptr(&file_loader)
    {
    }
    inline void build(void)
    {
      if(this->file_loader_ptr->get_number_of_data() == 1)
	std::copy(this->file_loader_ptr->get_data().begin(), this->file_loader_ptr->get_data().end(),
		  std::back_inserter(Base::points));
    }
  };//end struct Module_input
};

///////////////////////////////////////////////////////////////////////////////////////////////////:::
//Input of  NNG Builder module
template <class Traits>
struct T_Watershed_transform_module : public SBL::Modules::T_Morse_theory_based_watershed_transform_module<Traits>
{
  struct Module_input : public SBL::Modules::T_Morse_theory_based_watershed_transform_module<Traits>::Module_input
  {

    //Attributes of the module input: 
    //-- Base::graph

    typedef typename SBL::Modules::T_Morse_theory_based_watershed_transform_module<Traits>::Module_input Base;
    T_NNG_builder_module<Traits>* nng_builder_module_ptr;
    inline Module_input(T_NNG_builder_module<Traits>& nng_builder_module)
      : Base(),
	nng_builder_module_ptr(&nng_builder_module)
    {
    }
    inline void build(void)
    {
      Base::graph = &this->nng_builder_module_ptr->get_nearest_neighbors_graph();
    }
  };//end struct Module_input
};


#endif

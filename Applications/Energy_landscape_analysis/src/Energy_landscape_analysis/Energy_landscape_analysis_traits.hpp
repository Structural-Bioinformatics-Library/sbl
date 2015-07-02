#ifndef _ENERGY_LANDSCAPE_ANALYSIS_TRAITS_HPP_
#define _ENERGY_LANDSCAPE_ANALYSIS_TRAITS_HPP_

#include <SBL/Models/Elevated_sample.hpp>

#include <SBL/CSB/Transition_graph_traits_standard.hpp>

#include <SBL/CSB/Transition_graph_traits_compressed.hpp>

#include <SBL/CSB/Least_RMSD_cartesian.hpp>

#include <SBL/CADS/Elevated_graph_traits.hpp>

#include <SBL/IO/Transition_graph_serialize.hpp>

#include <SBL/Models/Sample_manipulators.hpp>

#include <SBL/IO/Index_wrapper.hpp>


//List of classes
template <class Kernel>
class T_Energy_landscape_analysis_traits;

template <class Kernel>
class T_Energy_landscape_analysis_traits
{
public:

  typedef SBL::Models::T_Elevated_sample<SBL::Models::T_Sample_as_point_d<typename Kernel::FT> >            EL_sample;

  typedef EL_sample                                                      EL_sample_rep;

  typedef SBL::CSB::T_Least_RMSD_cartesian<EL_sample>                    Distance;

  typedef SBL::CSB::T_Transition_graph_traits_compressed
  <EL_sample_rep, double, boost::vecS, boost::vecS>                      Transition_graph_traits;
  typedef SBL::CSB::T_Transition_graph_traits_standard
  <EL_sample_rep, double, boost::vecS, boost::vecS>                      Transition_graph_traits_standard;

  typedef typename Transition_graph_traits::Graph                        Transition_graph;


  //For Watershed Transform Engine

  typedef typename Transition_graph_traits_standard::Graph               Nearest_neighbors_graph;

  class Distance_graph_function
  {
  public:
    typedef typename Kernel::FT FT;
    typedef typename boost::graph_traits<Nearest_neighbors_graph>::vertex_descriptor Vertex;
    typedef SBL::IO::T_Index_wrapper<Vertex>                                         Point;
  private:
    const Nearest_neighbors_graph* m_graph;
  public:
    inline Distance_graph_function(const Nearest_neighbors_graph* graph = NULL)
      : m_graph(graph)
    {
      assert(graph != NULL);
    }
    inline FT operator()(const Point& u, const Point& v)const
    {
      return Distance()(SBL::Models::get_sample((*this->m_graph)[u.index()]), SBL::Models::get_sample((*this->m_graph)[v.index()]));
    } 
  };

  class Morse_function
  {
  public:
    typedef typename Kernel::FT FT;
    typedef typename Transition_graph_traits_standard::Vertex Vertex;
    typedef SBL::IO::T_Index_wrapper<Vertex>                  Point;
  private:
    Nearest_neighbors_graph* m_G;
  public:
    inline Morse_function(Nearest_neighbors_graph* G = NULL) : m_G(G){}
    inline const FT& operator()(const Point& u)const
    {
      return SBL::Models::get_sample((*this->m_G)[u.index()]).get_height();
    }
  };//end class Morse_function

};//end class T_Energy_landscape_analysis_traits

#endif

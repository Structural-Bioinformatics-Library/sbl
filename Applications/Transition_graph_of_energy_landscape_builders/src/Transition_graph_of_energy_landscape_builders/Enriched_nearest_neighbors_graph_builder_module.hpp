// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                 Christine Roth <christine.roth@inria.fr>
//                
//
          
#ifndef _ENRICHED_NEAREST_NEIGHBORS_GRAPH_BUILDER_MODULE_HPP_
#define _ENRICHED_NEAREST_NEIGHBORS_GRAPH_BUILDER_MODULE_HPP_

/**
   \file Enriched_nearest_neighbors_graph_builder_module.hpp

   \brief Module inheriting from the NNG module and adding points linked to specified vertices of the constructed NNG.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth
 */

#ifndef _SBL_MODULES_NEAREST_NEIGHBORS_GRAPH_BUILDER_MODULE_HPP_
#include <SBL/Modules/Nearest_neighbors_graph_builder_module.hpp>
#endif

namespace SBL
{

  namespace Modules
  {


    //List of classes
    template <class ModuleTraits> class T_Enriched_nearest_neighbors_graph_builder_module;


    /**
       \sbl_add_package_internal_class{Transition_graph_of_energy_landscape_builders,
       \class T_Enriched_nearest_neighbors_graph_builder_module
      
       \brief Module inheriting from the NNG module and adding points linked to specified vertices of the constructed NNG.
      
       \details Module inheriting from the NNG module and adding points linked to specified vertices of the constructed NNG.

       \tparam ModuleTraits Traits class defining the types required by the NNG module\, see SBL::Modules::T_Nearest_neighbors_graph_builder_module .
       }
    */
    template <class ModuleTraits>
    class T_Enriched_nearest_neighbors_graph_builder_module : public T_Nearest_neighbors_graph_builder_module<ModuleTraits>
    {

      //Types

    public:

      typedef T_Enriched_nearest_neighbors_graph_builder_module<ModuleTraits>  Self;

      typedef T_Nearest_neighbors_graph_builder_module<ModuleTraits>           Base;

      typedef typename ModuleTraits::Nearest_neighbors_graph                   Nearest_neighbors_graph;

      typedef typename ModuleTraits::Nearest_neighbors_distance                Nearest_neighbors_distance;

      typedef typename boost::graph_traits<Nearest_neighbors_graph>::vertex_descriptor Vertex;

      typedef typename boost::graph_traits<Nearest_neighbors_graph>::vertex_iterator Vertices_iterator;
      
      typedef typename Nearest_neighbors_distance::Point                       FT;

      typedef typename Nearest_neighbors_distance::Point                       Point;

      typedef std::vector<Point>                                               Points_vector;

      typedef std::vector<FT>                                                  FT_vector;

      typedef std::vector<std::pair<unsigned, unsigned> >                      Edges_vector;

    private:

      typedef typename SBL::GT::Nearest_neighbors_graph_builder_with_edge_weight NNG_builder;

      //! \name Attributes
      //! @{

    private:

      //Input

      Points_vector*                 m_additional_points;

      Edges_vector*                  m_edges;


      //! @}
      //! \name Constructors / Destructors
      //! @{
    
    public:

      inline T_Enriched_nearest_neighbors_graph_builder_module(void);

      inline T_Enriched_nearest_neighbors_graph_builder_module(const Self& other);

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      inline Self* clone(void)const;

      inline std::string get_name(void) const override;
      
      //! run the model following the input options.
      inline void run(unsigned verbose, std::ostream& out) override;

      //! @}
      //! \name Access
      //! @{
    
    public:

      inline Points_vector*& get_additional_points(void);

      inline Edges_vector*& get_edges(void);

      //! @}

    };//end class T_Enriched_nearest_neighbors_graph_builder_module

    //Implementation

    template <class ModuleTraits>
    T_Enriched_nearest_neighbors_graph_builder_module<ModuleTraits>::
    T_Enriched_nearest_neighbors_graph_builder_module(void)
      : Base(),
	m_additional_points(NULL),
	m_edges(NULL)
    {
    }

    template <class ModuleTraits>
    T_Enriched_nearest_neighbors_graph_builder_module<ModuleTraits>::
    T_Enriched_nearest_neighbors_graph_builder_module(const Self& other)
      : Base(other),
	m_additional_points(NULL),
	m_edges(NULL)
    {
    }

    template <class ModuleTraits>
    T_Enriched_nearest_neighbors_graph_builder_module<ModuleTraits>*
    T_Enriched_nearest_neighbors_graph_builder_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }

    template <class ModuleTraits>
    std::string T_Enriched_nearest_neighbors_graph_builder_module<ModuleTraits>::
    get_name(void)const
    {
      return "Transition_graph_of_energy_landscape_builders";
    }

    template <class ModuleTraits>
    void T_Enriched_nearest_neighbors_graph_builder_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      Base::run(verbose, out);

      //here, add the additional points
      if(this->get_edges() != NULL && this->get_additional_points() != NULL)
	{
	  std::map<unsigned , unsigned> sample_to_quench(this->m_edges->begin(), this->m_edges->end());
	  
	  unsigned nb_samples = boost::num_vertices(this->get_nearest_neighbors_graph());

	  for(unsigned i = 0; i < this->get_additional_points()->size(); i++)
	    boost::add_vertex((*this->get_additional_points())[i], this->get_nearest_neighbors_graph());
	    
      
	  Vertices_iterator end = boost::vertices(this->get_nearest_neighbors_graph()).second;
	  unsigned i = 0;
	  for(Vertices_iterator it = boost::vertices(this->get_nearest_neighbors_graph()).first; it != end && i < nb_samples; it++, i++)
	    if(sample_to_quench[*it] != *it)
	      {
		Vertex v = sample_to_quench[*it] + nb_samples;
		boost::add_edge(*it, v,
				Nearest_neighbors_distance()(this->get_nearest_neighbors_graph()[*it], 
							     this->get_nearest_neighbors_graph()[v]),
				this->get_nearest_neighbors_graph());
	      }
	}
    }
    
    template <class ModuleTraits>
    typename T_Enriched_nearest_neighbors_graph_builder_module<ModuleTraits>::Points_vector*&
    T_Enriched_nearest_neighbors_graph_builder_module<ModuleTraits>::
    get_additional_points(void)
    {
      return this->m_additional_points;
    }
    
    template <class ModuleTraits>
    typename T_Enriched_nearest_neighbors_graph_builder_module<ModuleTraits>::Edges_vector*&
    T_Enriched_nearest_neighbors_graph_builder_module<ModuleTraits>::
    get_edges(void)
    {
      return this->m_edges;
    }
  
  }//end namespace Modules

}//end namespace SBL

  

#endif

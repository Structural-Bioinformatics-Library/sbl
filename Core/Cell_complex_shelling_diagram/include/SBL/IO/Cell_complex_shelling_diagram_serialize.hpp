#ifndef _SBL_IO_CELL_COMPLEX_SHELLING_DIAGRAM_SERIALIZE_HPP_
#define _SBL_IO_CELL_COMPLEX_SHELLING_DIAGRAM_SERIALIZE_HPP_

/**
   \file Cell_complex_shelling_diagram_serialize.hpp
   \brief Serialization of the shelling diagram of a 2D cell complex.
   \author Frederic Cazals and Tom Dreyfus
   \details
   <b>Namespace</b>: boost/serialization\n

   <b>Dependency level</b>: 3\n
 
   <b>Dependency list</b> :

   \li SBL/IO/Directed_acyclic_graph_with_layers_serialize.hpp

   \li SBL/CADS/Cell_complex_shelling_diagram.hpp
 
   <b>External Dependency list</b> : 

   \li boost/serialization

*/

#ifndef _SBL_CADS_CELLC_OMPLEX_SHELLING_DIAGRAM_HPP_
#include <SBL/CADS/Cell_complex_shelling_diagram.hpp>
#endif

#ifndef _SBL_IO_DIRECTED_ACYCLIC_GRAPH_WITH_LAYERS_SERIALIZE_HPP_
#include <SBL/IO/Directed_acyclic_graph_with_layers_serialize.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_LIST_HPP_
#define _BOOST_SERIALIZATION_LIST_HPP_
#include <boost/serialization/list.hpp>
#endif

namespace boost
{

  namespace serialization
  {

    template <class Archive, class Cell, class IsLowerCell>
    void serialize(Archive& ar, SBL::CADS::T_Shelling_diagram_vertex_property<Cell, IsLowerCell>& P, const unsigned BOOST_PFTO int version)
    {
      boost::serialization::serialize(ar, 
				      boost::serialization::base_object<typename SBL::CADS::T_Shelling_diagram_vertex_property<Cell, IsLowerCell>::Base>(P),
				      version);
    }

    template <class Archive, class Cell, class IsLowerCell>
    void serialize(Archive& ar, SBL::CADS::T_Cell_complex_shelling_diagram<Cell, IsLowerCell>& G, const unsigned BOOST_PFTO int version)
    {
      boost::serialization::serialize(ar, 
				      boost::serialization::base_object<typename SBL::CADS::T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::Base>(G),
				      version);
      for(typename SBL::CADS::T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::Shells_iterator
	    it = G.shells_begin(); it != G.shells_end(); it++)
	{
	  std::list<Cell> cells;
	  unsigned order;
	  if(!G.is_empty_shell(*it))
	    {
	      order = G.get_shelling_order_of_shell(*it);
	      std::copy(G.cells_begin(*it), G.cells_end(*it), std::back_inserter(cells));
	    }
	  ar & boost::serialization::make_nvp("shelling_order_of_shell", order);
	  ar & boost::serialization::make_nvp("cells_of_shell", cells);
	  if(G.is_empty_shell(*it))
	    G.add_cells_to_shell(cells.begin(), cells.end(), *it);

	}
    }


  }

}

#endif

#ifndef _SBL_IO_CELL_COMPLEX_SHELLING_DIAGRAM_SERIALIZE_HPP_
#define _SBL_IO_CELL_COMPLEX_SHELLING_DIAGRAM_SERIALIZE_HPP_

/**
   \file Cell_complex_shelling_diagram_serialize.hpp
   \brief Serialization of the eponym data structure.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: SBL::IO\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> : \n

   \li Cell_complex_shelling_diagram

   <b>External Dependency list</b> : 

   \li boost/serialization   

*/

#ifndef _SBL_CADS_CELL_COMPLEX_SHELLING_DIAGRAM_HPP_
#include <SBL/CADS/Cell_complex_shelling_diagram.hpp>
#endif

#ifndef _SBL_CADS_DIRECTED_ACYCLIC_GRAPH_WITH_LAYERS_SERIALIZE_HPP_
#include <SBL/CADS/Directed_acyclic_graph_with_layers_serialize.hpp>
#endif

namespace boost
{

  namespace serialization
  {
    template <class Archive, class Cell, class IsLowerCell>
    void save(Archive& ar, const SBL::CADS::T_Cell_complex_shelling_diagram<Cell, IsLowerCell>& shelling, const unsigned int version)
    {
      ar << boost::serialization::make_nvp("base", boost::serialization::base_object<typename SBL::CADS::T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::Base>(shelling));

      for(typename SBL::CADS::T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::Shells_iterator
	    it = shelling.shells_begin(); it != shelling.shells_end(); it++)
	{
	  std::list<typename SBL::CADS::T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::Cell> cells;
	  for(typename SBL::CADS::T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::Cells_of_shell_iterator 
		jt = shelling.cells_begin(*it); jt != shelling.cells_end(*it); jt++)
	    cells.push_back(*jt);
	  ar << boost::serialization::make_nvp("cells_of_shell", cells);
	}
    }

    template <class Archive, class Cell, class IsLowerCell>
    void load(Archive& ar, SBL::CADS::T_Cell_complex_shelling_diagram<Cell, IsLowerCell>& shelling, const unsigned int version)
    {
      shelling.clear();
      ar >> boost::serialization::make_nvp("base", boost::serialization::base_object<typename SBL::CADS::T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::Base>(shelling));

      for(typename SBL::CADS::T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::Shells_iterator
	    it = shelling.shells_begin(); it != shelling.shells_end(); it++)
	{
	  (*this)[*it].set_shelling_order(shelling.get_shelling_order_of_shell(*it));
	  (*this)[*it].set_union_find(shelling.m_union_find);
	  std::list<typename SBL::CADS::T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::Cell> cells;
	  ar >> boost::serialization::make_nvp("cells_of_shell", cells);

	  typename SBL::CADS::T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::Union_find_vertex* u = shelling.m_union_find.make_set(cells.front());
	  for(typename std::list<typename SBL::CADS::T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::Cell>::const_iterator
		jt = (cells.begin()++); jt != cells.end(); jt++)
	    {
	      typename SBL::CADS::T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::Union_find_vertex* 
		v = shelling.m_union_find.make_set(*jt);
	      shelling.m_union_find.union_sets(u, v);
	    }
	  (*this)[*it].set_vertex(shelling.m_union_find.find_set(u));
	}
    }

    template <class Archive, class Cell, class IsLowerCell>
    void serialize(Archive& ar, SBL::CADS::T_Cell_complex_shelling_diagram<Cell, IsLowerCell>& shelling, const unsigned int version)
    {
      boost::serialization::split_free(ar, shelling, version);
    }
    
  }//end namespace serialization

}//end namespace boost

#endif
  

#ifndef _SBL_IO_CELL_COMPLEX_SHELLING_DIAGRAM_DOT_HPP_
#define _SBL_IO_CELL_COMPLEX_SHELLING_DIAGRAM_DOT_HPP_

/**
   \file Cell_complex_shelling_diagram_dot.hpp
   \brief Serialization of the eponym data structure.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: SBL::IO\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> : \n

   \li Cell_complex_shelling_diagram

   <b>External Dependency list</b> : 
   

*/

#ifndef _SBL_CADS_CELL_COMPLEX_SHELLING_DIAGRAM_HPP_
#include <SBL/CADS/Cell_complex_shelling_diagram.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    template <class Cell, class IsLowerCell>
    void save_in_dot_format(std::ostream& out, const SBL::CADS::T_Shelling_diagram_vertex_property<Cell, IsLowerCell>& property)
    {
      out << "label=\"";
      if(property.has_vertex())
	out << property.get_number_of_cells();
      else
	out << "0";
      out << "\",shape=box,style=filled,fillcolor=\"" << property.get_color();
    }

    template <class Cell, class IsLowerCell>
    void save_in_dot_format(std::ostream& out, const SBL::CADS::T_Cell_complex_shelling_diagram<Cell, IsLowerCell>& shelling)
    {
      save_in_dot_format(out, (typename SBL::CADS::T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::Base)shelling, false);
    }
    
  }//end namespace IO

}//end namespace SBL

#endif

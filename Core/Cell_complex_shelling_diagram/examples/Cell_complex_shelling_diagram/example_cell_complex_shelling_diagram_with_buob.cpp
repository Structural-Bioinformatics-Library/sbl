#include <SBL/CADS/Cell_complex_shelling_diagram.hpp>
//#include <SBL/IO/Cell_complex_shelling_diagram_dot.hpp>
//#include <SBL/IO/Cell_complex_shelling_diagram_serialize.hpp>
#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>
#include <SBL/GT/Union_of_balls_boundary_3_builder.hpp>
#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#include <boost/iterator/transform_iterator.hpp>


struct Cell_complex_2_traits
{

  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<SBL::Models::Default_atom_with_epick_traits> Alpha_complex;

  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex>           Cell_complex;

  typedef SBL::GT::T_Union_of_balls_boundary_3_builder<Cell_complex>                   Complex_builder;

  typedef Cell_complex::Face_handle                                               Cell;

  struct Get_cell
  {
    typedef Cell result_type;
    inline Cell operator()(Cell_complex::Face& f)const
    {return Cell_complex::face_handle(&f);}
  };

  typedef boost::transform_iterator<Get_cell, 
				    Cell_complex::Face_iterator>                Cells_iterator;

  struct Get_pair_of_cells
  {
    typedef std::pair<Cell, Cell> result_type;
    inline std::pair<Cell, Cell> operator()(Cell_complex::Halfedge& h)const
    {return std::make_pair(h.face(), h.opposite()->face());}
  };

  typedef boost::transform_iterator<Get_pair_of_cells, 
				    Cell_complex::Halfedge_iterator>           Cell_boundaries_iterator;

  static inline bool is_at_boundary(Cell_complex& complex, Cell cell){return false;}
  static inline Cells_iterator cells_begin(Cell_complex& complex)
  {return Cells_iterator(complex.faces_begin(), Get_cell());}
  static inline Cells_iterator cells_end(Cell_complex& complex)
  {return Cells_iterator(complex.faces_end(), Get_cell());}
  static inline Cell_boundaries_iterator cell_boundaries_begin(Cell_complex& complex)
  {return Cell_boundaries_iterator(complex.halfedges_begin(), Get_pair_of_cells());}
  static inline Cell_boundaries_iterator cell_boundaries_end(Cell_complex& complex)
  {return Cell_boundaries_iterator(complex.halfedges_end(), Get_pair_of_cells());}
};

typedef SBL::CADS::T_Cell_complex_shelling_diagram<Cell_complex_2_traits::Cell> Shelling_diagram;

int main(void)
{
  Cell_complex_2_traits::Cell_complex    complex;
  Cell_complex_2_traits::Complex_builder builder;
  builder(complex);
  Shelling_diagram forest;
  forest.build<Cell_complex_2_traits>(complex);

  forest.save_dot(std::cout);
  

  return 0;
}

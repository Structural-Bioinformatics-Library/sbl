#include <SBL/CADS/Cell_complex_shelling_diagram.hpp>
#include <SBL/IO/Cell_complex_shelling_diagram_dot.hpp>

struct Cell_complex_2_traits
{
  typedef int Cell;

  typedef int Cell_complex;

  typedef std::vector<Cell>::const_iterator Cells_iterator;

  typedef std::vector<std::pair<Cell, Cell> >::const_iterator Cell_boundaries_iterator;

  static inline bool is_at_boundary(const Cell_complex& complex, Cell cell){return false;}
  static inline Cells_iterator cells_begin(const Cell_complex& complex){return Cells_iterator();}
  static inline Cells_iterator cells_end(const Cell_complex& complex){return Cells_iterator();}
  static inline Cell_boundaries_iterator cell_boundaries_begin(const Cell_complex& complex){return Cell_boundaries_iterator();}
  static inline Cell_boundaries_iterator cell_boundaries_end(const Cell_complex& complex){return Cell_boundaries_iterator();}
};

typedef SBL::CADS::T_Cell_complex_shelling_diagram<Cell_complex_2_traits::Cell> Shelling_diagram;

int main(void)
{
  Cell_complex_2_traits::Cell_complex complex;
  Shelling_diagram forest;
  forest.build<Cell_complex_2_traits>(complex);
  Shelling_diagram forest_copy;
  for(Shelling_diagram::Shells_iterator it = forest.shells_begin(); it != forest.shells_end(); it++)
    forest.get_number_of_cells_in_shell(*it);

  forest.copy(forest_copy);
  forest.save_dot(std::cout);
  return 0;
}

#ifndef _PERSISTENCE_DIAGRAM_TRAITS_HPP_
#define _PERSISTENCE_DIAGRAM_TRAITS_HPP_

#ifndef _STL_UTILITY_
#define _STL_UTILITY_
#include <utility>
#endif

//List of classes
template <class NumberType, class IndexType>
struct T_Persistence_diagram_traits;

template <class NumberType, class IndexType>
struct T_Persistence_diagram_traits
{

  typedef IndexType                                                  Index_type;

  typedef NumberType                                                 FT;

  typedef std::pair<Index_type, Index_type>                          Edge;

  typedef std::pair<FT, IndexType>                                   Weighted_vertex;

  typedef std::pair<FT, Edge>                                        Weighted_edge;

};//end Persistence_diagram_traits


#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

namespace std
{
  template <class T>
  std::ostream& operator<<(std::ostream& out, const std::pair<T, T>& pair)
  {
    out << pair.first << " " << pair.second;
    return out;
  }
}

#endif

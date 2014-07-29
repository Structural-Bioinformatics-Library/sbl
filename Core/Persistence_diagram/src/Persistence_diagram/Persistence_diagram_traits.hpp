#ifndef _PERSISTENCE_DIAGRAM_TRAITS_HPP_
#define _PERSISTENCE_DIAGRAM_TRAITS_HPP_

//List of classes
template <class NumberType, class IndexType>
struct T_Persistence_diagram_traits;

template <class NumberType, class IndexType>
struct T_Persistence_diagram_traits
{

  typedef IndexType                                                  Index_type;

  typedef NumberType                                                 FT;

  typedef std::pair<Index_type, Index_type>                          Edge;

  typedef std::pair<Edge, FT>                                        Weighted_edge;

};//end Persistence_diagram_traits


#endif

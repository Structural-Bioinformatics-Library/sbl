#ifndef _CADS_DISTANCE_WITH_UNION_FIND_HPP_
#define _CADS_DISTANCE_WITH_UNION_FIND_HPP_

#ifndef _STL_LIMITS_
#define _STL_LIMITS_
#include <limits>
#endif

#ifndef _CADS_UNION_FIND_HPP_
#include "ABS-core/CADS/Union_find.hpp"
#endif

namespace CADS
{

//List of classes
template<class Distance> class T_Distance_with_union_find;

template<class _Distance> 
class T_Distance_with_union_find
{

  //Types

public:

  typedef _Distance                                 Distance;

  typedef T_Distance_with_union_find<Distance>      Self;

  typedef Union_find_default                        Union_find;

  typedef typename Distance::FT                     FT;

  enum Union_find_mode
  {
    NO_MODE,
    INFINITE_IN_SAME_CC_MODE,
    INFINITE_IN_DIFF_CC_MODE
  };

  //Attributes

private:

  Union_find      m_union_find;

  Distance*       m_distance;

  bool            m_is_internal_distance;

  Union_find_mode m_union_find_mode;

  //Constructors / Destructors

public:

  T_Distance_with_union_find(Union_find_mode union_find_mode = NO_MODE);

  T_Distance_with_union_find(Distance& distance,
			     Union_find_mode union_find_mode = NO_MODE);

  ~T_Distance_with_union_find(void);

  //Functor

public:

  FT operator()(unsigned p, unsigned q);

  //Accessors
  
 public:
  
  bool is_without_union_find(void)const;
  
  bool is_infinite_in_same_cc(void)const;
  
  bool is_infinite_in_diff_cc(void)const;

  unsigned get_number_of_point_sets(void)const;

 private:
  
  FT get_distance(unsigned p, unsigned q);

  FT get_distance_in_same_connected_component(unsigned p, unsigned q);

  FT get_distance_in_different_connected_components(unsigned p, unsigned q);

  bool are_in_same_connected_component(unsigned p, unsigned q);

  //Modifiers

public:
    
  void set_infinite_in_same_cc_mode(void);
  
  void set_infinite_in_diff_cc_mode(void);
  
  void set_no_union_find_mode(void);

  void add_points(unsigned k);

  void union_point_sets(unsigned p, unsigned q);
  
};//end class T_Distance_with_union_find

//Implementation

template<class Distance>
T_Distance_with_union_find<Distance>::
T_Distance_with_union_find(Union_find_mode union_find_mode)
  : m_distance(new Distance()),
    m_is_internal_distance(true),
    m_union_find_mode(union_find_mode)
{
}

template<class Distance>
T_Distance_with_union_find<Distance>::
T_Distance_with_union_find(Distance& distance,
			   Union_find_mode union_find_mode)
  : m_distance(&distance),
    m_is_internal_distance(false),
    m_union_find_mode(union_find_mode)
{
}

template<class Distance>
T_Distance_with_union_find<Distance>::
~T_Distance_with_union_find(void)
{
  if(this->m_is_internal_distance)
    delete this->m_distance;
}

template<class Distance>
typename T_Distance_with_union_find<Distance>::FT 
T_Distance_with_union_find<Distance>::
operator()(unsigned p, unsigned q)
{
  if(this->are_in_same_connected_component(p, q))
    return this->get_distance_in_same_connected_component(p, q);
  else 
    return this->get_distance_in_different_connected_components(p, q);
}
  
template<class Distance>
bool
T_Distance_with_union_find<Distance>::
is_without_union_find(void)const
{
  return this->m_union_find_mode == NO_MODE;
}
  
template<class Distance>
bool
T_Distance_with_union_find<Distance>::
is_infinite_in_same_cc(void)const
{
  return this->m_union_find_mode == INFINITE_IN_SAME_CC_MODE;
}
  
template<class Distance>
bool
T_Distance_with_union_find<Distance>::
is_infinite_in_diff_cc(void)const
{
  return this->m_union_find_mode == INFINITE_IN_DIFF_CC_MODE;
} 

template<class Distance> 
unsigned
T_Distance_with_union_find<Distance>::
get_number_of_point_sets(void)const
{
  return this->m_union_find.get_number_of_independent_sets();
} 

template<class Distance>
typename T_Distance_with_union_find<Distance>::FT 
T_Distance_with_union_find<Distance>::
get_distance(unsigned p, unsigned q)
{
  return (*this->m_distance)(p, q);
}

template<class Distance>
typename T_Distance_with_union_find<Distance>::FT 
T_Distance_with_union_find<Distance>::
get_distance_in_same_connected_component(unsigned p, unsigned q)
{
  if(this->is_infinite_in_same_cc())
    return std::numeric_limits<FT>::infinity();
  else
    return this->get_distance(p, q);
}

template<class Distance>
typename T_Distance_with_union_find<Distance>::FT 
T_Distance_with_union_find<Distance>::
get_distance_in_different_connected_components(unsigned p,
					       unsigned q)
{
  if(this->is_infinite_in_diff_cc())
    return std::numeric_limits<FT>::infinity();
  else
    return this->get_distance(p, q);
}

template<class Distance>
bool
T_Distance_with_union_find<Distance>::
are_in_same_connected_component(unsigned p, unsigned q)
{
  return 
    this->m_union_find.find_set(this->m_union_find[p]) ==
    this->m_union_find.find_set(this->m_union_find[q]);
}
  
template<class Distance>
void
T_Distance_with_union_find<Distance>::
set_infinite_in_same_cc_mode(void)
{
  this->m_union_find_mode = INFINITE_IN_SAME_CC_MODE;
}
  
template<class Distance>
void
T_Distance_with_union_find<Distance>::
set_infinite_in_diff_cc_mode(void)
{
  this->m_union_find_mode = INFINITE_IN_DIFF_CC_MODE;
}
  
template<class Distance>
void
T_Distance_with_union_find<Distance>::
set_no_union_find_mode(void)
{
  this->m_union_find_mode = NO_MODE;
}

template<class Distance>
void
T_Distance_with_union_find<Distance>::
add_points(unsigned k)
{
  for(unsigned i = 0; i < k; i++)
    this->m_union_find.make_set();
}

template<class Distance>
void
T_Distance_with_union_find<Distance>::
union_point_sets(unsigned p, unsigned q)
{
  this->m_union_find.union_sets(this->m_union_find[p], 
				this->m_union_find[q]);
}

};


#endif

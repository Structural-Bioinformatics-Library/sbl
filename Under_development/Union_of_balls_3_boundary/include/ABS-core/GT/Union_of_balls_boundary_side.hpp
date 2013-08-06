#ifndef _GT_UNION_OF_BALLS_BOUNDARY_SIDE_HPP_
#define _GT_UNION_OF_BALLS_BOUNDARY_SIDE_HPP_

//! \file Union_of_balls_boundary_side.hpp
//!
//! \details Dependency level: 0
//!

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _CGAL_ENUM_H_
#define _CGAL_ENUM_H_
#include <CGAL/enum.h>
#endif

#ifndef _GT_TRIANGULATION_TOOLBOX_HPP_
#include "GT/Triangulation_toolbox.hpp"
#endif

#ifndef _CADS_UNION_FIND_ENGINE_HPP_
#include "CADS/Union_find_engine.hpp"
#endif


namespace GT{
    
  //List of classes
  template <class AlphaComplex3, bool EXTERIOR_TAG>  class T_Union_of_balls_boundary_side;   

  template<class _AlphaComplex3, bool EXTERIOR_TAG = true>
  class T_Union_of_balls_boundary_side
  {

    //! \name Public Types
    //! @{
      
  public:
            
    typedef _AlphaComplex3                                  AlphaComplex3;

    //! \brief The class itself.
    typedef T_Union_of_balls_boundary_side
    <AlphaComplex3, EXTERIOR_TAG>                           Self;

    typedef typename AlphaComplex3::Geom_traits::Kernel     Geometric_kernel;

    typedef typename Geometric_kernel::FT                   FT;

    typedef typename Geometric_kernel::Point_3              Point_3;

    //! @}
    //! \name Private Types
    //! @{

  private:

    typedef typename AlphaComplex3::Vertex_handle           Vertex_handle;

    typedef typename AlphaComplex3::Cell_handle             Cell_handle;

    typedef typename AlphaComplex3::Point                   Weighted_point;

    typedef 
    T_Triangulation_toolbox<AlphaComplex3>                  Alpha_complex_toolbox;

    typedef typename Alpha_complex_toolbox::
    Get_weighted_point_from_sphere                          Get_weighted_point_from_sphere;

    typedef CADS::T_Union_find_engine<Cell_handle>          Union_find_engine;

    typedef typename Union_find_engine::
    Vertex_handle                                           UF_vertex_handle;

    typedef std::map<Cell_handle, UF_vertex_handle>         Cell_to_uf_map;

    //! @}
    //! \name Attributes
    //! @{

  private:

    const AlphaComplex3*            m_Ac_ptr;

    Union_find_engine               m_uf;

    Cell_to_uf_map                  m_cells_to_uf;

    int                             m_infinite_index;

    bool                            m_is_external_ac;

    //! @}
    //! \name Constructors
    //! @{

  public:

    template<class InputIterator>
    inline T_Union_of_balls_boundary_side(InputIterator begin, InputIterator end);

    inline T_Union_of_balls_boundary_side(const AlphaComplex3& Ac);

    //! @}
    //! \name Destructors
    //! @{

  public:

    inline ~T_Union_of_balls_boundary_side(void);

    //! @}
    //! \name Functor
    //! @{

  public:

    //! \details The positive side is outside, the negative side is inside.
    inline CGAL::Sign operator()(const Point_3& p)const;

    //! @}
    //! \name Queries
    //! @{

  private:

    inline CGAL::Sign is_in_nearest_ball(const Point_3& p, Cell_handle cell)const;

    //! @}
    //! \name Union-Find
    //! @{

  private:

    void prepare_union_find(void);

    void run_union_find(void);

    //! @}

  };//end class T_Union_of_balls_boundary_side

    //Implementation

  template<class AlphaComplex3, bool EXTERIOR_TAG>
  T_Union_of_balls_boundary_side<AlphaComplex3, EXTERIOR_TAG>::
  T_Union_of_balls_boundary_side(const AlphaComplex3& Ac)
    : m_Ac_ptr(&Ac), m_is_external_ac(true)
  {
    if(EXTERIOR_TAG)
      {
	this->prepare_union_find();
	this->run_union_find();
      }
  }

  template<class AlphaComplex3, bool EXTERIOR_TAG>
  template<class InputIterator>
  T_Union_of_balls_boundary_side<AlphaComplex3, EXTERIOR_TAG>::
  T_Union_of_balls_boundary_side(InputIterator begin, InputIterator end)
    : m_Ac_ptr(new AlphaComplex3
	       (boost::transform_iterator
		<Get_weighted_point_from_sphere, 
		InputIterator>(begin, Get_weighted_point_from_sphere()),
		boost::transform_iterator
		<Get_weighted_point_from_sphere, 
		InputIterator>(end, Get_weighted_point_from_sphere()))),
      m_is_external_ac(false)
  {
    if(EXTERIOR_TAG)
      {
	this->prepare_union_find();
	this->run_union_find();
      }
  }

  template<class AlphaComplex3, bool EXTERIOR_TAG>
  T_Union_of_balls_boundary_side<AlphaComplex3, EXTERIOR_TAG>::
  ~T_Union_of_balls_boundary_side(void)
  {
    if(!this->m_is_external_ac && this->m_Ac_ptr != NULL)
      delete this->m_Ac_ptr;
    this->m_Ac_ptr = NULL;
  }

  template<class AlphaComplex3, bool EXTERIOR_TAG>
  CGAL::Sign
  T_Union_of_balls_boundary_side<AlphaComplex3, EXTERIOR_TAG>::
  operator()(const Point_3& p)const
  {   
    typename AlphaComplex3::Locate_type lt;
    int li, lj;
    Cell_handle cell = this->m_Ac_ptr->locate(p, lt, li, lj);

    //Degenerate cases not supported
    assert(lt != AlphaComplex3::OUTSIDE_AFFINE_HULL);
    
    if(this->m_Ac_ptr->is_infinite(cell))
      return this->is_in_nearest_ball(p, cell);
    
    if(this->m_Ac_ptr->classify(cell) != AlphaComplex3::EXTERIOR)
      return CGAL::ON_NEGATIVE_SIDE;

    if(EXTERIOR_TAG)
      if(this->m_uf.find_set(this->m_cells_to_uf.find(cell)->second) !=  
	 this->m_uf.find_set(this->m_uf[this->m_infinite_index]))
	return CGAL::ON_NEGATIVE_SIDE;
	
    return this->is_in_nearest_ball(p, cell);
  }

  template<class AlphaComplex3, bool EXTERIOR_TAG>
  CGAL::Sign
  T_Union_of_balls_boundary_side<AlphaComplex3, EXTERIOR_TAG>::
  is_in_nearest_ball(const Point_3& p, Cell_handle cell)const
  {
   Vertex_handle v = this->m_Ac_ptr->nearest_power_vertex(Weighted_point(p, 0), cell);
   assert(!this->m_Ac_ptr->is_infinite(v));

   FT d = CGAL::squared_distance(v->point().point(), p);
   if(d > v->point().weight())
     return CGAL::ON_POSITIVE_SIDE;
   else if (d < v->point().weight())
     return CGAL::ON_NEGATIVE_SIDE;
   else
     return CGAL::ON_ORIENTED_BOUNDARY;
  }

  template<class AlphaComplex3, bool EXTERIOR_TAG>
  void
  T_Union_of_balls_boundary_side<AlphaComplex3, EXTERIOR_TAG>::
  prepare_union_find(void)
  {

    for(typename AlphaComplex3::All_cells_iterator 
	  it = this->m_Ac_ptr->all_cells_begin();
	it != this->m_Ac_ptr->all_cells_end(); it++)
      if(this->m_Ac_ptr->classify(it) == AlphaComplex3::EXTERIOR)
	this->m_cells_to_uf.insert(std::make_pair(it, this->m_uf.push_back(it)));
    
  }

  template<class AlphaComplex3, bool EXTERIOR_TAG>
  void
  T_Union_of_balls_boundary_side<AlphaComplex3, EXTERIOR_TAG>::
  run_union_find(void)
  {
    this->m_infinite_index = -1;
    for(unsigned i = 0; i < this->m_uf.size(); i++)
      if(this->m_Ac_ptr->is_infinite(this->m_uf[i].get_data()))
	if(this->m_infinite_index < 0)
	  this->m_infinite_index = i;
	else
	  this->m_uf.union_sets(this->m_uf[this->m_infinite_index], 
				this->m_uf[i]);

    for(typename AlphaComplex3::All_facets_iterator 
	  it = this->m_Ac_ptr->all_facets_begin();
	it != this->m_Ac_ptr->all_facets_end(); it++)
      if(this->m_Ac_ptr->classify(*it) == AlphaComplex3::EXTERIOR)
	this->m_uf.union_sets(this->m_cells_to_uf.find(it->first)->second,
			      this->m_cells_to_uf.find(it->first->neighbor(it->second))->second);
    
  }

}//end namespace GT

#endif

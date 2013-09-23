#ifndef _GT_UNION_OF_BALLS_BOUNDARY_DS_HPP_
#define _GT_UNION_OF_BALLS_BOUNDARY_DS_HPP_

//! \file Union_of_balls_boundary_ds.hpp
//!
//! \details Dependency level: 0
//!

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _BOOST_ITERATOR_TRANSFORM_ITERATOR_HPP_
#define _BOOST_ITERATOR_TRANSFORM_ITERATOR_HPP_
#include <boost/iterator/transform_iterator.hpp>
#endif

#ifndef _CGAL_ENUM_H_
#define _CGAL_ENUM_H_
#include <CGAL/enum.h>
#endif

#ifndef _CGAL_HALFEDGEDS_VERTEX_BASE_H_
#define _CGAL_HALFEDGEDS_VERTEX_BASE_H_
#include <CGAL/HalfedgeDS_vertex_base.h>
#endif

#ifndef _CGAL_HALFEDGEDS_HALFEDGE_BASE_H_
#define _CGAL_HALFEDGEDS_HALFEDGE_BASE_H_
#include <CGAL/HalfedgeDS_halfedge_base.h>
#endif

#ifndef _CGAL_HALFEDGEDS_FACE_BASE_H_
#define _CGAL_HALFEDGEDS_FACE_BASE_H_
#include <CGAL/HalfedgeDS_face_base.h>
#endif

#ifndef _CGAL_HALFEDGEDS_VECTOR_H_
#define _CGAL_HALFEDGEDS_VECTOR_H_
#include <CGAL/HalfedgeDS_vector.h>
#endif

#ifndef _CGAL_EXACT_SPHERICAL_KERNEL_3_H_
#define _CGAL_EXACT_SPHERICAL_KERNEL_3_H_
#include <CGAL/Exact_spherical_kernel_3.h>
#endif

#ifndef _GT_TRIANGULATION_TOOLBOX_HPP_
#include "GT/Triangulation_toolbox.hpp"
#endif

#ifndef _GT_SPHERICAL_KERNEL_TOOLBOX_HPP_
#include "GT/Spherical_kernel_toolbox.hpp"
#endif

namespace GT{
    
  //List of classes
  template <class AlphaComplex3, class Simplex>    class T_Union_of_balls_boundary_item_info;
  template <typename Refs, typename AlphaComplex3> class T_Union_of_balls_boundary_vertex;
  template <typename Refs, typename AlphaComplex3> class T_Union_of_balls_boundary_half_edge;
  template <typename Refs, typename AlphaComplex3> class T_Union_of_balls_boundary_face;
  template <typename AlphaComplex3>                class T_Union_of_balls_boundary_items;
  template <typename AlphaComplex3, 
	    bool ORIENTATION_TAG,
	    typename HalfedgeDSBase>               class T_Union_of_balls_boundary_ds;      



  template<class _AlphaComplex3, class _Simplex>
    struct T_Union_of_balls_boundary_item_info
    {

      //! \name Public Types
      //! @{
      
    public:

      typedef _AlphaComplex3                           AlphaComplex3;
      
      typedef _Simplex                                 Simplex;

      typedef T_Union_of_balls_boundary_item_info
      <AlphaComplex3, Simplex>                         Self;

      typedef typename AlphaComplex3::Cell_handle      Cell_handle;

      typedef std::set<Cell_handle>                    Cell_handle_set;

      typedef typename Cell_handle_set::const_iterator Incident_cell_iterator;

      //! @}
      //! \name Attributes
      //! @{

    private:

      Simplex            m_simplex;

      int                m_index;

      Cell_handle_set    m_cells;

      bool               m_is_exterior;

      //! @}
      //! \name Constructors
      //! @{

    public:

      T_Union_of_balls_boundary_item_info(void);

      T_Union_of_balls_boundary_item_info(const Simplex& simplex, unsigned index);

      //! @}
      //! \name Accessors
      //! @{

    public:

      const Simplex& get_dual_simplex(void)const;

      unsigned get_index(void)const;

      //! @}
      //! \name Queries
      //! @{

    public:

      bool is_incident_cell(Cell_handle cell)const;

      bool is_exterior(void)const;

      //! @}
      //! \name Modifiers
      //! @{
      
    public:
      
      void add_incident_cell(Cell_handle cell, const AlphaComplex3& A);
      
      void set_exterior(bool b);
      
      //! @}
      //! \name Traversals
      //! @{
      
    public:
      
      Incident_cell_iterator incident_cells_begin(void)const;

      Incident_cell_iterator incident_cells_end(void)const;
      
      //! @}
      
    };//end struct T_Union_of_balls_boundary_item_info

    template<class _Refs, class _AlphaComplex3>
    class T_Union_of_balls_boundary_vertex
      : public CGAL::HalfedgeDS_vertex_base<_Refs>,
	public T_Union_of_balls_boundary_item_info<_AlphaComplex3, typename _AlphaComplex3::Facet>
    {

      //! \name Public Types
      //! @{
      
    public:

      typedef _Refs                                                 Refs;
      
      typedef _AlphaComplex3                                        AlphaComplex3;

      //! \brief The class itself.
      typedef T_Union_of_balls_boundary_vertex
      <Refs, AlphaComplex3>                                         Self;

      typedef CGAL::HalfedgeDS_vertex_base<Refs>                    Base;

      typedef typename AlphaComplex3::
      Facet                                                         Facet;

      typedef 
      T_Union_of_balls_boundary_item_info<AlphaComplex3, Facet>     Info;

      //! @}
      //! \name Constructors
      //! @{

    public:

      T_Union_of_balls_boundary_vertex(void);

      T_Union_of_balls_boundary_vertex(const Facet& facet, unsigned index);

      //! @}

    };//end class T_Union_of_balls_boundary_vertex

    template<class _Refs, class _AlphaComplex3>
    class T_Union_of_balls_boundary_half_edge
      : public CGAL::HalfedgeDS_halfedge_base<_Refs>,
	public T_Union_of_balls_boundary_item_info<_AlphaComplex3, typename _AlphaComplex3::Edge>
    {

      //! \name Public Types
      //! @{
      
    public:

      typedef _Refs                                                 Refs;
      
      typedef _AlphaComplex3                                        AlphaComplex3;

      //! \brief The class itself.
      typedef T_Union_of_balls_boundary_half_edge
      <Refs, AlphaComplex3>                                         Self;

      typedef CGAL::HalfedgeDS_halfedge_base<Refs>                  Base;

      typedef typename AlphaComplex3::Edge                          Edge;

      typedef 
      T_Union_of_balls_boundary_item_info<AlphaComplex3, Edge>      Info;

      //! @}
      //! \name Constructors
      //! @{

    public:

      inline T_Union_of_balls_boundary_half_edge(void);

      inline T_Union_of_balls_boundary_half_edge(const Edge& edge, unsigned index);

      //! @}

    };//end class T_Union_of_balls_boundary_half_edge

    template<class _Refs, class _AlphaComplex3>
    class T_Union_of_balls_boundary_face
      : public CGAL::HalfedgeDS_face_base<_Refs>,
	public T_Union_of_balls_boundary_item_info<_AlphaComplex3, typename _AlphaComplex3::Vertex_handle>
    {

      //! \name Public Types
      //! @{
      
    public:

      typedef _Refs                                                 Refs;
      
      typedef _AlphaComplex3                                        AlphaComplex3;

      //! \brief The class itself.
      typedef T_Union_of_balls_boundary_vertex
      <Refs, AlphaComplex3>                                         Self;

      typedef CGAL::HalfedgeDS_face_base<Refs>                      Base;

      typedef typename AlphaComplex3::
      Vertex_handle                                                 Vertex_handle;

      typedef 
      T_Union_of_balls_boundary_item_info<AlphaComplex3, 
					  Vertex_handle>            Info;

      //! @}
      //! \name Constructors
      //! @{

    public:

      T_Union_of_balls_boundary_face(void);

      T_Union_of_balls_boundary_face(const Vertex_handle& vertex_handle,
				     unsigned index);

      //! @}

    };//end class T_Union_of_balls_boundary_face

    template<class _AlphaComplex3>
    class T_Union_of_balls_boundary_items
    {

      //! \name Public Types
      //! @{

    public:
            
      typedef _AlphaComplex3                                              AlphaComplex3;
      
      //! \brief The class itself.
      typedef T_Union_of_balls_boundary_items
      <AlphaComplex3>                                                     Self;

      template <class Refs, class Traits>
      struct Vertex_wrapper
      {
	typedef T_Union_of_balls_boundary_vertex<Refs, AlphaComplex3>     Vertex;
      };

      template <class Refs, class Traits>
      struct Halfedge_wrapper
      {
	typedef T_Union_of_balls_boundary_half_edge<Refs, AlphaComplex3>  Halfedge;
      };

      template <class Refs, class Traits>
      struct Face_wrapper
      {
	typedef T_Union_of_balls_boundary_face<Refs, AlphaComplex3>       Face;
      };
      
      //! @}

    };//end class T_Union_of_balls_boundary_items

  /**
     \brief Halfedge data structure representing the boundary of the union of balls.


  **/
  template<class _AlphaComplex3, bool ORIENTATION_TAG = false,
	   class _HalfedgeDSBase = 
	   CGAL::HalfedgeDS_vector<typename _AlphaComplex3::Geom_traits::Kernel,
				   T_Union_of_balls_boundary_items<_AlphaComplex3> >
	   >
  class T_Union_of_balls_boundary_ds
    : public _HalfedgeDSBase
  {

    //! \name Public Types
    //! @{
      
  public:
            
    typedef _AlphaComplex3                                  AlphaComplex3;
      
    typedef _HalfedgeDSBase                                 HalfedgeDSBase;

    //! \brief The class itself.
    typedef T_Union_of_balls_boundary_ds
    <AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>        Self;

    typedef HalfedgeDSBase                                  Base;

    typedef typename AlphaComplex3::Geom_traits::Kernel     Geometric_kernel;

    typedef T_Union_of_balls_boundary_items
    <AlphaComplex3>                                         Halfedge_DS_items;
      
    typedef typename Geometric_kernel::Point_3              Point_3;

    typedef typename AlphaComplex3::Point                   Weighted_point;

    typedef CGAL::Exact_spherical_kernel_3                  Spherical_kernel;

    typedef typename Base::Face_handle                      Face_handle;

    typedef typename Base::Halfedge_handle                  Halfedge_handle;

    typedef typename Base::Vertex_handle                    Vertex_handle;

    typedef typename Spherical_kernel::Circular_arc_3       Circular_arc_3;

    typedef typename Spherical_kernel::Circular_arc_point_3 Circular_arc_point_3;

    typedef std::list<Halfedge_handle>                      Hole_leader_list;

    typedef typename Hole_leader_list::const_iterator       Hole_leader_iterator;

    typedef std::map<Face_handle, Hole_leader_list>         Face_to_hole_leader_list_map;
    
    typedef std::list<Face_handle>                          Face_connected_component;

    typedef std::vector<Face_connected_component>           Face_connected_component_vector;

    typedef typename Face_connected_component_vector::
    const_iterator                                          Face_connected_component_vector_iterator;

    //! @}
    //! \name Private Types
    //! @{

  private:

    typedef 
    T_Triangulation_toolbox<AlphaComplex3>                  Alpha_complex_toolbox;

    typedef typename Alpha_complex_toolbox::
    Get_weighted_point_from_sphere                          Get_weighted_point_from_sphere;

    typedef 
    T_Spherical_kernel_toolbox<Spherical_kernel>            Spherical_kernel_toolbox;

    typedef typename Spherical_kernel_toolbox::
    Construct_circular_arc_3                                Construct_circular_arc_3;

    typedef typename Spherical_kernel_toolbox::
    Construct_circular_arc_point_3                          Construct_circular_arc_point_3;

    typedef typename Spherical_kernel_toolbox::
    Is_counter_clockwise_oriented                           Is_counter_clockwise_oriented;
      
    typedef std::vector<unsigned>                           Index_vector;

    typedef std::multimap
    <typename AlphaComplex3::Vertex_handle, Face_handle>    AC_vertex_to_hds_face_map;

    typedef typename AC_vertex_to_hds_face_map::
    const_iterator                                          AC_vertex_to_hds_face_iterator;

    //! @}
    //! \name Attributes
    //! @{

  private:

    AlphaComplex3*                  m_Ac_ptr;

    bool                            m_is_external_ac;

    Face_to_hole_leader_list_map    m_holes_map;
    
    Face_connected_component_vector m_cc_of_faces;

    Index_vector                    m_exterior_ccs;

    AC_vertex_to_hds_face_map       m_vertex_to_faces;

    //! @}
    //! \name Constructors
    //! @{

  public:

    inline T_Union_of_balls_boundary_ds(void);

    template<class InputIterator>
    inline T_Union_of_balls_boundary_ds(InputIterator begin, InputIterator end);

    inline T_Union_of_balls_boundary_ds(AlphaComplex3& Ac);

    //! @}
    //! \name Destructors
    //! @{

  public:

    inline ~T_Union_of_balls_boundary_ds(void);

    //! @}
    //! \name Accessors
    //! @{

  public:

    inline const AlphaComplex3& get_alpha_complex(void)const;

    inline Circular_arc_3 get_circular_arc(const Halfedge_handle& edge)const;

    inline Circular_arc_point_3 get_circular_arc_point(const Vertex_handle& v)const;

    inline unsigned get_number_of_holes(Face_handle face)const;

    inline unsigned get_number_of_connected_components_of_faces(void)const;

    inline unsigned get_number_of_exterior_connected_components_of_faces(void)const;

    inline const Face_connected_component& get_exterior_connected_component_of_faces(unsigned i)const;

    //! @}
    //! \name Modifiers
    //! @{

  public:

    inline void set_alpha_complex(AlphaComplex3& Ac);

    template <class InputIterator>
    inline void set_alpha_complex(InputIterator begin, InputIterator end);

    inline Vertex_handle vertices_push_back(const typename AlphaComplex3::Facet& facet);

    inline Halfedge_handle edges_push_back(const typename AlphaComplex3::Edge& edge);

    inline Face_handle faces_push_back(typename AlphaComplex3::Vertex_handle vertex);

    inline void insert_hole(Face_handle face, Halfedge_handle halfedge);

    inline void insert_new_connected_component(void);

    inline void push_back_face_in_connected_component(Face_handle face);

    inline void push_back_exterior_connected_component(unsigned i);

    //! @}
    //! \name Queries
    //! @{

  public:

    inline bool is_internal_alpha_complex(void)const;

    inline bool is_oriented(void)const;

    inline bool is_halfedge_with_left_side_face(Halfedge_handle hds_e, 
						typename AlphaComplex3::Vertex_handle vertex)const;

    //! @}
    //! \name Traversals
    //! @{

  public:

    Hole_leader_iterator holes_begin(Face_handle face)const;

    Hole_leader_iterator holes_end(Face_handle face)const;

    Face_connected_component_vector_iterator connected_components_of_faces_begin(void)const;

    Face_connected_component_vector_iterator connected_components_of_faces_end(void)const;
      
    //! @}

  };//end class T_Union_of_balls_boundary_ds

    //Implementation

  template<class Refs, class AlphaComplex3>
  T_Union_of_balls_boundary_item_info<Refs, AlphaComplex3>::
  T_Union_of_balls_boundary_item_info(void)
    : m_index(-1), m_is_exterior(false)
  {
  }

  template<class Refs, class AlphaComplex3>
  T_Union_of_balls_boundary_item_info<Refs, AlphaComplex3>::
  T_Union_of_balls_boundary_item_info(const Simplex& simplex, unsigned index)
    : m_simplex(simplex), m_index(index), m_is_exterior(false)
  {
  }

  template<class Refs, class AlphaComplex3>
  const typename T_Union_of_balls_boundary_item_info<Refs, AlphaComplex3>::Simplex&
  T_Union_of_balls_boundary_item_info<Refs, AlphaComplex3>::
  get_dual_simplex(void)const
  {
    return this->m_simplex;
  }

  template<class Refs, class AlphaComplex3>
  unsigned
  T_Union_of_balls_boundary_item_info<Refs, AlphaComplex3>::
  get_index(void)const
  {
    assert(this->m_index >= 0);
    return (unsigned)this->m_index;
  }

  template<class Refs, class AlphaComplex3>
  bool
  T_Union_of_balls_boundary_item_info<Refs, AlphaComplex3>::
  is_incident_cell(Cell_handle cell)const
  {
    return this->m_cells.find(cell) != this->m_cells.end();
  }

  template<class Refs, class AlphaComplex3>
  bool
  T_Union_of_balls_boundary_item_info<Refs, AlphaComplex3>::
  is_exterior(void)const
  {
    return this->m_is_exterior;
  }

  template<class Refs, class AlphaComplex3>
  void
  T_Union_of_balls_boundary_item_info<Refs, AlphaComplex3>::
  add_incident_cell(Cell_handle cell, const AlphaComplex3& A)
  {
    assert(A.classify(cell) == AlphaComplex3::EXTERIOR);
    this->m_cells.insert(cell);
  }

  template<class Refs, class AlphaComplex3>
  void
  T_Union_of_balls_boundary_item_info<Refs, AlphaComplex3>::
  set_exterior(bool b)
  {
    this->m_is_exterior = b;
  }

  template<class Refs, class AlphaComplex3>
  typename T_Union_of_balls_boundary_item_info<Refs, AlphaComplex3>::Incident_cell_iterator
  T_Union_of_balls_boundary_item_info<Refs, AlphaComplex3>::
  incident_cells_begin(void)const
  {
    return this->m_cells.begin();
  }

  template<class Refs, class AlphaComplex3>
  typename T_Union_of_balls_boundary_item_info<Refs, AlphaComplex3>::Incident_cell_iterator
  T_Union_of_balls_boundary_item_info<Refs, AlphaComplex3>::
  incident_cells_end(void)const
  {
    return this->m_cells.end();
  }

  template<class Refs, class AlphaComplex3>
  T_Union_of_balls_boundary_vertex<Refs, AlphaComplex3>::
  T_Union_of_balls_boundary_vertex(void)
    : Base()
  {
  }

  template<class Refs, class AlphaComplex3>
  T_Union_of_balls_boundary_vertex<Refs, AlphaComplex3>::
  T_Union_of_balls_boundary_vertex(const Facet& facet, unsigned index)
    : Base(), Info(facet, index)
  {
  }

  template<class Refs, class AlphaComplex3>
  T_Union_of_balls_boundary_half_edge<Refs, AlphaComplex3>::
  T_Union_of_balls_boundary_half_edge(void)
    : Base()
  {
  }

  template<class Refs, class AlphaComplex3>
  T_Union_of_balls_boundary_half_edge<Refs, AlphaComplex3>::
  T_Union_of_balls_boundary_half_edge(const Edge& edge, unsigned index)
    : Base(), Info(edge, index)
  {
  }

  template<class Refs, class AlphaComplex3>
  T_Union_of_balls_boundary_face<Refs, AlphaComplex3>::
  T_Union_of_balls_boundary_face(void)
    : Base()
  {
  }

  template<class Refs, class AlphaComplex3>
  T_Union_of_balls_boundary_face<Refs, AlphaComplex3>::
  T_Union_of_balls_boundary_face(const Vertex_handle& vertex_handle,
				 unsigned index)
    : Base(), Info(vertex_handle, index)
  {
  }

  template<class AlphaComplex3, bool ORIENTATION_TAG, class HalfedgeDSBase>
  T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  T_Union_of_balls_boundary_ds(void)
    : m_Ac_ptr(NULL), m_is_external_ac(true)
  {
  }

  template<class AlphaComplex3, bool ORIENTATION_TAG, class HalfedgeDSBase>
  T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  T_Union_of_balls_boundary_ds(AlphaComplex3& Ac)
    : m_Ac_ptr(&Ac), m_is_external_ac(true)
  {
  }

  template<class AlphaComplex3, bool ORIENTATION_TAG, class HalfedgeDSBase>
  template<class InputIterator>
  T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  T_Union_of_balls_boundary_ds(InputIterator begin, InputIterator end)
    : m_Ac_ptr(new AlphaComplex3
	       (boost::transform_iterator
		<Get_weighted_point_from_sphere, 
		InputIterator>(begin, Get_weighted_point_from_sphere()),
		boost::transform_iterator
		<Get_weighted_point_from_sphere, 
		InputIterator>(end, Get_weighted_point_from_sphere()))),
      m_is_external_ac(false)
  {
  }

  template<class AlphaComplex3, bool ORIENTATION_TAG, class HalfedgeDSBase>
  T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  ~T_Union_of_balls_boundary_ds(void)
  {
    if(!this->m_is_external_ac && this->m_Ac_ptr != NULL)
      delete this->m_Ac_ptr;
    this->m_Ac_ptr = NULL;
  }

  template<class AlphaComplex3, bool ORIENTATION_TAG, class HalfedgeDSBase>
  const typename T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  AlphaComplex3&
  T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  get_alpha_complex(void)const
  {
    assert(this->m_Ac_ptr != NULL);
    return *this->m_Ac_ptr;
  }

  template<class AlphaComplex3, bool ORIENTATION_TAG, class HalfedgeDSBase>
  typename T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  Circular_arc_3
  T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  get_circular_arc(const Halfedge_handle& edge)const
  {
    if(this->m_Ac_ptr->classify(edge->get_dual_simplex()) == AlphaComplex3::SINGULAR)
      return Construct_circular_arc_3()(edge->get_dual_simplex(), *this->m_Ac_ptr);

    else
      {
	typename AlphaComplex3::Edge e = edge->get_dual_simplex();
	if(!this->is_oriented())
	  if(this->is_halfedge_with_left_side_face(edge, e.first->vertex(e.third)))
	    e = typename AlphaComplex3::Edge(e.first, e.third, e.second);
	  
	return Construct_circular_arc_3()(e,
					  edge->opposite()->vertex()->get_dual_simplex(),
					  edge->vertex()->get_dual_simplex(),
					  *this->m_Ac_ptr);
      }
  }

  template<class AlphaComplex3, bool ORIENTATION_TAG, class HalfedgeDSBase>
  typename T_Union_of_balls_boundary_ds
  <AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::Circular_arc_point_3
  T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  get_circular_arc_point(const Vertex_handle& vertex)const
  {
    return Construct_circular_arc_point_3()(vertex->get_dual_simplex(), *this->m_Ac_ptr);
  }

  template<class AlphaComplex3, bool ORIENTATION_TAG, class HalfedgeDSBase>
  unsigned
  T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  get_number_of_holes(Face_handle face)const
  {
    return this->m_holes_map.find(face)->second.size();
  }

  template<class AlphaComplex3, bool ORIENTATION_TAG, class HalfedgeDSBase>
  unsigned 
  T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  get_number_of_connected_components_of_faces(void)const
  {
    return this->m_cc_of_faces.size();
  }

  template<class AlphaComplex3, bool ORIENTATION_TAG, class HalfedgeDSBase>
  unsigned 
  T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  get_number_of_exterior_connected_components_of_faces(void)const
  {
    assert(!this->m_exterior_ccs.empty());
    return this->m_exterior_ccs.size();
  }

  template<class AlphaComplex3, bool ORIENTATION_TAG, class HalfedgeDSBase>
  const typename T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  Face_connected_component&
  T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  get_exterior_connected_component_of_faces(unsigned i)const
  {
    assert(i < this->m_exterior_ccs.size());
    return this->m_cc_of_faces[this->m_exterior_ccs[i] ];
  }

  template<class AlphaComplex3, bool ORIENTATION_TAG, class HalfedgeDSBase>
  void
  T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  set_alpha_complex(AlphaComplex3& Ac)
  {
    this->clear();
    this->m_holes_map.clear();
    this->m_cc_of_faces.clear();
    if(this->m_Ac_ptr != NULL)
      if(!this->m_is_external_ac)
	delete this->m_Ac_ptr;
    this->m_is_external_ac = true;
    this->m_Ac_ptr = &Ac;
  }

  template<class AlphaComplex3, bool ORIENTATION_TAG, class HalfedgeDSBase>
  template<class InputIterator>
  void
  T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  set_alpha_complex(InputIterator begin, InputIterator end)
  {
    this->clear();
    this->m_holes_map.clear();
    this->m_cc_of_faces.clear();
    if(this->m_Ac_ptr != NULL)
      if(!this->m_is_external_ac)
	delete this->m_Ac_ptr;
    this->m_is_external_ac = false;
    this->m_Ac_ptr = new AlphaComplex3();
    Get_weighted_point_from_sphere get_wp;
    for(InputIterator it = begin; it != end; it++)
      this->m_Ac_ptr->insert(get_wp(*it));
  }

  template<class AlphaComplex3, bool ORIENTATION_TAG, class HalfedgeDSBase>
  typename T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::Vertex_handle
  T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  vertices_push_back(const typename AlphaComplex3::Facet& facet)
  {
    return Base::vertices_push_back(typename Base::Vertex(facet, this->size_of_vertices()));
  }
  
  template<class AlphaComplex3, bool ORIENTATION_TAG, class HalfedgeDSBase>
  typename T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::Halfedge_handle
  T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  edges_push_back(const typename AlphaComplex3::Edge& edge)
  {
    return Base::edges_push_back(typename Base::Halfedge(edge, this->size_of_halfedges()),
				 typename Base::Halfedge
				 (typename AlphaComplex3::Edge(edge.first,
							       edge.third,
							       edge.second), 
				  this->size_of_halfedges() + 1));
  }

  template<class AlphaComplex3, bool ORIENTATION_TAG, class HalfedgeDSBase>
  typename T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::Face_handle
  T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  faces_push_back(typename AlphaComplex3::Vertex_handle vertex)
  {
    Face_handle face_handle = Base::faces_push_back
      (typename Base::Face(vertex, this->size_of_faces()));
    this->m_holes_map.insert(std::make_pair(face_handle, Hole_leader_list()));
    this->m_vertex_to_faces.insert(std::make_pair(vertex, face_handle));
    return face_handle;
  }

  template<class AlphaComplex3, bool ORIENTATION_TAG, class HalfedgeDSBase>
  void
  T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  insert_hole(Face_handle face, Halfedge_handle halfedge)
  {
    this->m_holes_map.find(face)->second.push_back(halfedge);
  }

  template<class AlphaComplex3, bool ORIENTATION_TAG, class HalfedgeDSBase>
  void
  T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  insert_new_connected_component(void)
  {
    this->m_cc_of_faces.push_back(Face_connected_component());
  }

  template<class AlphaComplex3, bool ORIENTATION_TAG, class HalfedgeDSBase>
  void
  T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  push_back_face_in_connected_component(Face_handle face)
  {
    this->m_cc_of_faces.back().push_back(face);
  }

  template<class AlphaComplex3, bool ORIENTATION_TAG, class HalfedgeDSBase>
  void
  T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  push_back_exterior_connected_component(unsigned i)
  {
    assert(this->m_cc_of_faces.size() > i);
    this->m_exterior_ccs.push_back(i);
    for(typename Face_connected_component::iterator it = this->m_cc_of_faces.back().begin();
	it != this->m_cc_of_faces.back().end(); it++)
      (*it)->set_exterior(true);
  }

  template<class AlphaComplex3, bool ORIENTATION_TAG, class HalfedgeDSBase>
  bool
  T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  is_internal_alpha_complex(void)const
  {
    return !this->m_is_external_ac;
  }

  template<class AlphaComplex3, bool ORIENTATION_TAG, class HalfedgeDSBase>
  bool
  T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  is_oriented(void)const
  {
    return ORIENTATION_TAG;
  }

  template<class AlphaComplex3, bool ORIENTATION_TAG, class HalfedgeDSBase>
  bool
  T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  is_halfedge_with_left_side_face(Halfedge_handle hds_e, 
				  typename AlphaComplex3::Vertex_handle vertex)const
  {
    assert(this->m_Ac_ptr != NULL);
    assert(this->m_Ac_ptr->classify(hds_e->get_dual_simplex()) == AlphaComplex3::REGULAR);

    Vertex_handle hds_v = hds_e->opposite()->vertex();
    typename AlphaComplex3::Edge  edge = hds_e->get_dual_simplex();
    typename AlphaComplex3::Facet facet = hds_v->get_dual_simplex();
    typename AlphaComplex3::Cell_handle cell = facet.first;
    unsigned i = cell->index(edge.first->vertex(edge.second));
    unsigned j = cell->index(edge.first->vertex(edge.third));
    if(cell->index(vertex) != i)
      std::swap(i, j);
    assert(cell->index(vertex) == i);
    unsigned k = 6 - (facet.second + i + j);
    return Is_counter_clockwise_oriented()(cell, i, j, k, *this->m_Ac_ptr);
  }

  template<class AlphaComplex3, bool ORIENTATION_TAG, class HalfedgeDSBase>
  typename T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::Hole_leader_iterator 
  T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  holes_begin(Face_handle face)const
  {
    return this->m_holes_map.find(face)->second.begin();
  }

  template<class AlphaComplex3, bool ORIENTATION_TAG, class HalfedgeDSBase>
  typename T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::Hole_leader_iterator 
  T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  holes_end(Face_handle face)const
  {
    return this->m_holes_map.find(face)->second.end();
  }

  template<class AlphaComplex3, bool ORIENTATION_TAG, class HalfedgeDSBase>
  typename T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  Face_connected_component_vector_iterator
  T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  connected_components_of_faces_begin(void)const
  {
    return this->m_cc_of_faces.begin();
  }

  template<class AlphaComplex3, bool ORIENTATION_TAG, class HalfedgeDSBase>
  typename T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  Face_connected_component_vector_iterator
  T_Union_of_balls_boundary_ds<AlphaComplex3, ORIENTATION_TAG, HalfedgeDSBase>::
  connected_components_of_faces_end(void)const
  {
    return this->m_cc_of_faces.end();
  }


}//end namespace GT

#endif

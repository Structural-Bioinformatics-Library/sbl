// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
//                 Sébastien Loriot
// Contact       : sbl-contact@inria.fr
//                
//                
#ifndef _SBL_GT_UNION_OF_BALLS_BOUNDARY_3_DATA_STRUCTURE_HPP_
#define _SBL_GT_UNION_OF_BALLS_BOUNDARY_3_DATA_STRUCTURE_HPP_

/** \file Union_of_balls_boundary_3_data_structure.hpp
   \brief Representation of the boundary of the union of 3D balls with a half-edge data structure for CGAL.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 3\n
 
   <b>Dependency list</b> :

   \li SBL/GT/Triangulation_extension_3.hpp
 
   <b>External Dependency list</b> :

   \li CGAL

   \li boost/iterator
*/

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _STL_STDLIB_H_
#define _STL_STDLIB_H_
#include <stdlib.h> 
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

#ifndef _CGAL_SPHERICAL_KERNEL_INTERSECTIONS_H_
#define _CGAL_SPHERICAL_KERNEL_INTERSECTIONS_H_     
#include <CGAL/Spherical_kernel_intersections.h>
#endif

#ifndef _CGAL_BBOX_3_H_
#define _CGAL_BBOX_3_H_     
#include <CGAL/Bbox_3.h>
#endif

#ifndef _CGAL_CARTESIAN_CONVERTER_H_
#define _CGAL_CARTESIAN_CONVERTER_H_     
#include <CGAL/Cartesian_converter.h>
#endif

#ifndef _SBL_GT_TRIANGULATION_EXTENSION_3_HPP_
#include <SBL/GT/Triangulation_extension_3.hpp>
#endif

namespace SBL
{

  namespace GT
  {
    
    //List of classes
    template <class WeightedAlphaComplex3, class Simplex>    class T_Union_of_balls_boundary_3_item_info;
    template <class Refs, class WeightedAlphaComplex3> class T_Union_of_balls_boundary_3_vertex;
    template <class Refs, class WeightedAlphaComplex3> class T_Union_of_balls_boundary_3_half_edge;
    template <class Refs, class WeightedAlphaComplex3> class T_Union_of_balls_boundary_3_face;
    template <class WeightedAlphaComplex3>                class T_Union_of_balls_boundary_3_items;
    template <class WeightedAlphaComplex3, 
	      bool IS_CCW,
	      class HalfedgeDSBase>                       class T_Union_of_balls_boundary_3_data_structure;      
    

    
    /**
       \sbl_add_package_internal_class{Union_of_balls_boundary_3,
     
       \class T_Union_of_balls_boundary_3_item_info
     
       \brief Attached a simplex of the \f$\alpha\f$-complex to an item of the half-edge data structure.

       \tparam WeightedAlphaComplex3 A Model of the 3D Weighted \f$\alpha\f$-complex of the CGAL Library.

       \tparam Simplex A simplex of the \f$\alpha\f$-complex.
       }
     
    */
    template<class WeightedAlphaComplex3, class Simplex>
    class T_Union_of_balls_boundary_3_item_info
    {

      template <class WAC3, bool IS_CCW, class HalfedgeDSBase>
      friend class T_Union_of_balls_boundary_3_data_structure;

    public:

      typedef T_Union_of_balls_boundary_3_item_info
      <WeightedAlphaComplex3, Simplex>                     Self;

      typedef typename WeightedAlphaComplex3::Cell_handle  Cell_handle;

      typedef std::set<Cell_handle>                        Cell_handle_set;

      typedef typename Cell_handle_set::const_iterator     Incident_cell_iterator;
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

      T_Union_of_balls_boundary_3_item_info(void);

      T_Union_of_balls_boundary_3_item_info(const Simplex& simplex, unsigned index);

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
      //! \name Settings
      //! @{
      
    private:

      inline void set_dual_simplex(const Simplex& simplex);

      inline void set_index(unsigned i);

      //! @}
      //! \name Modifiers
      //! @{
      
    public:
      
      void add_incident_cell(Cell_handle cell, const WeightedAlphaComplex3& A);
      
      void set_exterior(bool b);
      
      //! @}
      //! \name Traversals
      //! @{
      
    public:
      
      Incident_cell_iterator incident_cells_begin(void)const;

      Incident_cell_iterator incident_cells_end(void)const;
      
      //! @}
      
    };//end class T_Union_of_balls_boundary_3_item_info
    
    /**
       \sbl_add_package_internal_class{Union_of_balls_boundary_3,
     
       \class T_Union_of_balls_boundary_3_vertex
     
       \brief Representation of a vertex in the half-edge data structure.

       \tparam Ref Internal class.

       \tparam WeightedAlphaComplex3 A Model of the 3D Weighted \f$\alpha\f$-complex of the CGAL Library.
       }
     
    */
    template<class Refs, class WeightedAlphaComplex3>
    class T_Union_of_balls_boundary_3_vertex
      : public CGAL::HalfedgeDS_vertex_base<Refs>,
	public T_Union_of_balls_boundary_3_item_info<WeightedAlphaComplex3, 
						     typename WeightedAlphaComplex3::Facet>
    {
      template <class WAC3, bool IS_CCW, class HalfedgeDSBase>
      friend class T_Union_of_balls_boundary_3_data_structure;
      
    public:

      typedef T_Union_of_balls_boundary_3_vertex
      <Refs, WeightedAlphaComplex3>                                 Self;

      typedef CGAL::HalfedgeDS_vertex_base<Refs>                    Base;

      typedef typename WeightedAlphaComplex3::Facet                 Facet;

      typedef T_Union_of_balls_boundary_3_item_info
      <WeightedAlphaComplex3, Facet>                                Info;

      //! \name Attributes
      //! @{

    private:

      bool m_is_degenerated;

      //! @}
      //! \name Constructors
      //! @{

    public:

      T_Union_of_balls_boundary_3_vertex(void);

      T_Union_of_balls_boundary_3_vertex(const Facet& facet, unsigned index, bool is_degenerated);

      //! @}
      //! \name Settings
      //! @{

    private:

      inline void set_degenerated(bool b);

      //! @}
      //! \name Queries
      //! @{

    public:
      
      //! A vertex is degenerated iff it is the only one intersection of 3 spheres.
      inline bool is_degenerated(void)const;

      //! @}

    };//end class T_Union_of_balls_boundary_3_vertex
    
    /**
       \sbl_add_package_internal_class{Union_of_balls_boundary_3,
     
       \class T_Union_of_balls_boundary_3_half_edge
     
       \brief Representation of a half-edge in the half-edge data structure.

       \tparam Ref Internal class.

       \tparam WeightedAlphaComplex3 A Model of the 3D Weighted \f$\alpha\f$-complex of the CGAL Library.
       }
     
    */
    template<class Refs, class WeightedAlphaComplex3>
    class T_Union_of_balls_boundary_3_half_edge
      : public CGAL::HalfedgeDS_halfedge_base<Refs>,
	public T_Union_of_balls_boundary_3_item_info<WeightedAlphaComplex3, 
						     typename WeightedAlphaComplex3::Edge>
    {
      template <class WAC3, bool IS_CCW, class HalfedgeDSBase>
      friend class T_Union_of_balls_boundary_3_data_structure;
      
    public:

      typedef T_Union_of_balls_boundary_3_half_edge
      <Refs, WeightedAlphaComplex3>                                         Self;

      typedef CGAL::HalfedgeDS_halfedge_base<Refs>                          Base;

      typedef typename WeightedAlphaComplex3::Edge                          Edge;

      typedef 
      T_Union_of_balls_boundary_3_item_info<WeightedAlphaComplex3, Edge>      Info;

      //! \name Attributes
      //! @{

    private:

      bool m_is_degenerated;

      bool m_is_full_circle;

      //! @}
      //! \name Constructors
      //! @{

    public:

      inline T_Union_of_balls_boundary_3_half_edge(void);

      inline T_Union_of_balls_boundary_3_half_edge(const Edge& edge, unsigned index, bool is_full_circle, bool is_degenerated);

      //! @}
      //! \name Settings
      //! @{

    private:

      inline void set_degenerated(bool b);

      inline void set_full_circle(bool b);

      //! @}
      //! \name Queries
      //! @{

    public:
      
      //! A halfedge is a full circle if it incident to no vertex.
      inline bool is_full_circle(void)const;
      
      //! A halfedge is degenerated iff it is the only one intersection point of 2 spheres.
      inline bool is_degenerated(void)const;

      //! The incident vertex is degenerated.
      inline bool is_incident_to_degenerated_vertex(void)const;

      //! The halfedge is a full circle incident to a degenerated vertex.
      inline bool is_degenerated_full_circle(void)const;

      //! @}

    };//end class T_Union_of_balls_boundary_3_half_edge

    /**
       \sbl_add_package_internal_class{Union_of_balls_boundary_3,
     
       \class T_Union_of_balls_boundary_3_face
     
       \brief Representation of a face in the half-edge data structure.

       \tparam Ref Internal class.

       \tparam WeightedAlphaComplex3 A Model of the 3D Weighted \f$\alpha\f$-complex of the CGAL Library.
       }
     
    */
    template<class Refs, class WeightedAlphaComplex3>
    class T_Union_of_balls_boundary_3_face
      : public CGAL::HalfedgeDS_face_base<Refs>,
	public T_Union_of_balls_boundary_3_item_info<WeightedAlphaComplex3, typename WeightedAlphaComplex3::Vertex_handle>
    {
      template <class WAC3, bool IS_CCW, class HalfedgeDSBase>
      friend class T_Union_of_balls_boundary_3_data_structure;
      
    public:

      //! \brief The class itself.
      typedef T_Union_of_balls_boundary_3_vertex
      <Refs, WeightedAlphaComplex3>                                 Self;

      typedef CGAL::HalfedgeDS_face_base<Refs>                      Base;

      typedef typename WeightedAlphaComplex3::
      Vertex_handle                                                 Vertex_handle;

      typedef 
      T_Union_of_balls_boundary_3_item_info<WeightedAlphaComplex3, 
					    Vertex_handle>            Info;

      //! \name Attributes
      //! @{

    private:

      bool m_is_degenerated;

      bool m_is_full_sphere;

      //! @}
      //! \name Constructors
      //! @{

    public:

      T_Union_of_balls_boundary_3_face(void);

      T_Union_of_balls_boundary_3_face(const Vertex_handle& vertex_handle,
				       unsigned index,  bool is_full_sphere, bool is_degenerated);

      //! @}
      //! \name Settings
      //! @{

    private:

      inline void set_degenerated(bool b);

      inline void set_full_sphere(bool b);

      //! @}
      //! \name Queries
      //! @{

    public:
      
      //! A face is a full sphere if it incident to no halfedge.
      inline bool is_full_sphere(void)const;
      
      //! A face is degenerated if it is reduced to a vertex.
      inline bool is_degenerated(void)const;

      //! @}

    };//end class T_Union_of_balls_boundary_3_face

    /**
       \sbl_add_package_internal_class{Union_of_balls_boundary_3,
     
       \class T_Union_of_balls_boundary_3_items
     
       \brief Instantiation of face\, half-edge and vertex tpes of the half-edge data structure.

       \tparam WeightedAlphaComplex3 A Model of the 3D Weighted \f$\alpha\f$-complex of the CGAL Library.
       }
     
    */
    template<class WeightedAlphaComplex3>
    class T_Union_of_balls_boundary_3_items
    {

      //! \name Public Types
      //! @{

    public:

      typedef T_Union_of_balls_boundary_3_items
      <WeightedAlphaComplex3>                                                     Self;

      template <class Refs, class Traits>
      class Vertex_wrapper
      {
      public:
	typedef T_Union_of_balls_boundary_3_vertex<Refs, WeightedAlphaComplex3>     Vertex;
      };

      template <class Refs, class Traits>
      class Halfedge_wrapper
      {
      public:
	typedef T_Union_of_balls_boundary_3_half_edge<Refs, WeightedAlphaComplex3>  Halfedge;
      };

      template <class Refs, class Traits>
      class Face_wrapper
      {
      public:
	typedef T_Union_of_balls_boundary_3_face<Refs, WeightedAlphaComplex3>       Face;
      };
      
      //! @}

    };//end class T_Union_of_balls_boundary_3_items


    /**
       \sbl_add_package_main_class{Union_of_balls_boundary_3,T_Union_of_balls_boundary_3_data_structure,Representation of the boundary of the union of balls.,
       \details Representation of the boundary of the union of balls.

       \tparam WeightedAlphaComplex3 A Model of the 3D Weighted \f$\alpha\f$-complex of the CGAL Library.

       \tparam IS_CCW Tag allowing to orientate in CW or CCW the sense of the half-edges.

       \tparam HalfedgeDSBase Base data structure for the boundary of union of balls.
       }
     
    */
    template<class WeightedAlphaComplex3, 
	     bool IS_CCW = true,
	     class HalfedgeDSBase = 
	     CGAL::HalfedgeDS_vector<typename WeightedAlphaComplex3::Geom_traits::Kernel,
				     T_Union_of_balls_boundary_3_items<WeightedAlphaComplex3> >
	     >
    class T_Union_of_balls_boundary_3_data_structure
      : public HalfedgeDSBase
    {
      
    public:

      //! \brief The class itself.
      typedef T_Union_of_balls_boundary_3_data_structure
      <WeightedAlphaComplex3,
       IS_CCW, HalfedgeDSBase>                               Self;

      typedef HalfedgeDSBase                                          Base;

      //! \sbl_eql{\alpha}-complex representing the input set of 3D balls.
      typedef WeightedAlphaComplex3                                   Weighted_alpha_complex_3;

      typedef typename WeightedAlphaComplex3::Geom_traits::Kernel     Geometric_kernel;
      
      typedef typename Geometric_kernel::Point_3                      Point_3;

      typedef typename WeightedAlphaComplex3::Point                   Weighted_point;
      
      typedef typename Geometric_kernel::FT                           FT;

      typedef typename Base::Face_handle                              Face_handle;

      typedef typename Base::Halfedge_handle                          Halfedge_handle;

      typedef typename Base::Vertex_handle                            Vertex_handle;

      typedef std::list<Halfedge_handle>                              Hole_leader_list;

      typedef typename Hole_leader_list::const_iterator               Hole_leader_iterator;

      typedef std::map<Face_handle, Hole_leader_list>                 Face_to_hole_leader_list_map;
            
      typedef std::list<Face_handle>                                  Face_connected_component;

      typedef std::vector<Face_connected_component>                   Face_connected_component_vector;

      typedef typename Face_connected_component_vector::
      const_iterator                                                  Face_connected_component_vector_iterator;
    private:

      typedef 
      T_Triangulation_extension_3<WeightedAlphaComplex3>              Alpha_complex_extension_3;

      class Get_weighted_point_from_sphere;

      typedef typename Alpha_complex_extension_3::
      Is_counter_clockwise_oriented                                   Is_counter_clockwise_oriented;

      typedef std::vector<unsigned>                                   Index_vector;

      //! \name Attributes
      //! @{

    private:

      //! Only used for initializing the alpha-complex from a range of spheres.
      typename WeightedAlphaComplex3::Triangulation m_T;

      WeightedAlphaComplex3*          m_Ac_ptr;

      bool                            m_is_external_ac;

      Face_to_hole_leader_list_map    m_holes_map;
    
      Face_connected_component_vector m_cc_of_faces;

      Index_vector                    m_exterior_ccs;

      Index_vector                    m_interior_ccs;

      std::vector<int>                m_cavities;

      std::vector<std::set<typename WeightedAlphaComplex3::Cell_handle> > m_cavities_cells;

      unsigned                        m_nb_cavities;

      //! @}
      //! \name Constructors
      //! @{

    public:

      inline T_Union_of_balls_boundary_3_data_structure(void);

      template<class InputIterator>
      inline T_Union_of_balls_boundary_3_data_structure(InputIterator begin, InputIterator end, const FT& alpha = 0);

      inline T_Union_of_balls_boundary_3_data_structure(WeightedAlphaComplex3& Ac);

      //! @}
      //! \name Destructors
      //! @{

    public:

      inline ~T_Union_of_balls_boundary_3_data_structure(void);

      //! @}
      //! \name Accessors
      //! @{

    public:

      inline const WeightedAlphaComplex3& get_alpha_complex(void)const;

      inline unsigned get_number_of_holes(Face_handle face)const;

      inline unsigned get_number_of_connected_components_of_faces(void)const;

      inline const Face_connected_component& get_connected_component_of_faces(unsigned i)const;
      
      inline unsigned get_number_of_exterior_connected_components_of_faces(void)const;

      inline const Face_connected_component& get_exterior_connected_component_of_faces(unsigned i)const;

      inline unsigned get_number_of_interior_connected_components_of_faces(void)const;

      inline const Face_connected_component& get_interior_connected_component_of_faces(unsigned i)const;

      inline unsigned get_number_of_cavities(void)const;

      inline unsigned get_number_of_connected_components_of_faces_of_cavity(unsigned i)const;

      //! @}
      //! \name Modifiers
      //! @{

    private:

      //allows to have a 3D triangulation with vertices with no impact on the alpha-complex.
      inline void add_fake_vertex(void);

      inline void add_fake_vertices(void);

    public:

      inline void set_alpha_complex(WeightedAlphaComplex3& Ac);

      template <class InputIterator>
      inline void set_alpha_complex(InputIterator begin, InputIterator end, const FT& alpha = 0);

      inline Vertex_handle vertices_push_back(const typename WeightedAlphaComplex3::Facet& facet,
					      bool is_degenerated);

      inline Halfedge_handle edges_push_back(const typename WeightedAlphaComplex3::Edge& edge,
					     bool is_degenerated);

      inline Face_handle faces_push_back(typename WeightedAlphaComplex3::Vertex_handle vertex,
					 bool is_degenerated);

      inline void insert_hole(Face_handle face, Halfedge_handle halfedge);

      inline void insert_new_connected_component(void);

      inline void push_back_face_in_connected_component(Face_handle face);

      inline void push_back_exterior_connected_component(unsigned i);

      inline void push_back_interior_connected_component(unsigned i);
      
      inline void add_new_cavity(unsigned i);

      inline void add_cell_to_cavity_of_ith_cc_of_faces(typename WeightedAlphaComplex3::Cell_handle c, unsigned i);

      inline void add_interior_connected_component_to_cavity(unsigned i, unsigned j);

      //! @}
      //! \name Queries
      //! @{

    public:

      inline bool is_internal_alpha_complex(void)const;

      inline bool is_counter_clockwise_oriented(void)const;

      inline bool is_counter_clockwise_oriented(Halfedge_handle hds_e)const;

      template <class SphericalKernel3>
      inline typename SphericalKernel3::Circular_arc_point_3 get_point(Vertex_handle v)const;

      template <class SphericalKernel3>
      inline typename SphericalKernel3::Circle_3 get_supporting_circle(Halfedge_handle h)const;

      template <class SphericalKernel3>
      inline typename SphericalKernel3::Circular_arc_3 get_circular_arc(Halfedge_handle h)const;

      //CGAL::Exact_spherical_kernel_3
      //boundary.get_circular_arc<Spherical_kernel>(h)

      template <class SphericalKernel3>
      inline typename SphericalKernel3::Sphere_3 get_supporting_sphere(Face_handle f)const;

      inline bool is_connected_component_of_faces_bounding_cavity(unsigned i, int j)const;
      
      inline bool is_cell_in_cavity(typename WeightedAlphaComplex3::Cell_handle c, unsigned i)const;

      //! @}
      //! \name Traversals
      //! @{

    public:

      Hole_leader_iterator holes_begin(Face_handle face)const;

      Hole_leader_iterator holes_end(Face_handle face)const;

      Face_connected_component_vector_iterator connected_components_of_faces_begin(void)const;

      Face_connected_component_vector_iterator connected_components_of_faces_end(void)const;

      // Face_connected_component_vector_iterator connected_components_of_cavity_begin(void)const;

      // Face_connected_component_vector_iterator connected_components_of_cavity_end(void)const;
      
      //! @}

    };//end class T_Union_of_balls_boundary_3_data_structure

    //Implementation

    template<class WeightedAlphaComplex3, class Simplex>
    T_Union_of_balls_boundary_3_item_info<WeightedAlphaComplex3, Simplex>::
    T_Union_of_balls_boundary_3_item_info(void)
      : m_index(-1), m_is_exterior(false)
    {
    }

    template<class WeightedAlphaComplex3, class Simplex>
    T_Union_of_balls_boundary_3_item_info<WeightedAlphaComplex3, Simplex>::
    T_Union_of_balls_boundary_3_item_info(const Simplex& simplex, unsigned index)
      : m_simplex(simplex), m_index(index), m_is_exterior(false)
    {
    }

    template<class WeightedAlphaComplex3, class Simplex>
    const Simplex&
    T_Union_of_balls_boundary_3_item_info<WeightedAlphaComplex3, Simplex>::
    get_dual_simplex(void)const
    {
      return this->m_simplex;
    }

    template<class WeightedAlphaComplex3, class Simplex>
    unsigned
    T_Union_of_balls_boundary_3_item_info<WeightedAlphaComplex3, Simplex>::
    get_index(void)const
    {
      assert(this->m_index >= 0);
      return (unsigned)this->m_index;
    }

    template<class WeightedAlphaComplex3, class Simplex>
    bool
    T_Union_of_balls_boundary_3_item_info<WeightedAlphaComplex3, Simplex>::
    is_incident_cell(Cell_handle cell)const
    {
      return this->m_cells.find(cell) != this->m_cells.end();
    }

    template<class WeightedAlphaComplex3, class Simplex>
    bool
    T_Union_of_balls_boundary_3_item_info<WeightedAlphaComplex3, Simplex>::
    is_exterior(void)const
    {
      return this->m_is_exterior;
    }

    template<class WeightedAlphaComplex3, class Simplex>
    void
    T_Union_of_balls_boundary_3_item_info<WeightedAlphaComplex3, Simplex>::
    set_dual_simplex(const Simplex& simplex)
    {
      this->m_simplex = simplex;
    }

    template<class WeightedAlphaComplex3, class Simplex>
    void
    T_Union_of_balls_boundary_3_item_info<WeightedAlphaComplex3, Simplex>::
    set_index(unsigned i)
    {
      this->m_index = i;
    }

    template<class WeightedAlphaComplex3, class Simplex>
    void
    T_Union_of_balls_boundary_3_item_info<WeightedAlphaComplex3, Simplex>::
    add_incident_cell(Cell_handle cell, const WeightedAlphaComplex3& A)
    {
      assert(A.classify(cell) == WeightedAlphaComplex3::EXTERIOR);
      this->m_cells.insert(cell);
    }

    template<class WeightedAlphaComplex3, class Simplex>
    void
    T_Union_of_balls_boundary_3_item_info<WeightedAlphaComplex3, Simplex>::
    set_exterior(bool b)
    {
      this->m_is_exterior = b;
    }

    template<class WeightedAlphaComplex3, class Simplex>
    typename T_Union_of_balls_boundary_3_item_info<WeightedAlphaComplex3, Simplex>::Incident_cell_iterator
    T_Union_of_balls_boundary_3_item_info<WeightedAlphaComplex3, Simplex>::
    incident_cells_begin(void)const
    {
      return this->m_cells.begin();
    }

    template<class WeightedAlphaComplex3, class Simplex>
    typename T_Union_of_balls_boundary_3_item_info<WeightedAlphaComplex3, Simplex>::Incident_cell_iterator
    T_Union_of_balls_boundary_3_item_info<WeightedAlphaComplex3, Simplex>::
    incident_cells_end(void)const
    {
      return this->m_cells.end();
    }

    template<class Refs, class WeightedAlphaComplex3>
    T_Union_of_balls_boundary_3_vertex<Refs, WeightedAlphaComplex3>::
    T_Union_of_balls_boundary_3_vertex(void)
      : Base(),
	m_is_degenerated(false)
    {
    }

    template<class Refs, class WeightedAlphaComplex3>
    T_Union_of_balls_boundary_3_vertex<Refs, WeightedAlphaComplex3>::
    T_Union_of_balls_boundary_3_vertex(const Facet& facet, unsigned index, bool is_degenerated)
      : Base(), 
	Info(facet, index),
	m_is_degenerated(is_degenerated)
    {
    }

    template<class Refs, class WeightedAlphaComplex3>
    void
    T_Union_of_balls_boundary_3_vertex<Refs, WeightedAlphaComplex3>::
    set_degenerated(bool b)
    {
      this->m_is_degenerated = b;
    }

    template<class Refs, class WeightedAlphaComplex3>
    bool
    T_Union_of_balls_boundary_3_vertex<Refs, WeightedAlphaComplex3>::
    is_degenerated(void)const
    {
      return this->m_is_degenerated;
    }

    template<class Refs, class WeightedAlphaComplex3>
    T_Union_of_balls_boundary_3_half_edge<Refs, WeightedAlphaComplex3>::
    T_Union_of_balls_boundary_3_half_edge(void)
      : Base(), 
	m_is_degenerated(false), 
	m_is_full_circle(false)
    {
    }

    template<class Refs, class WeightedAlphaComplex3>
    T_Union_of_balls_boundary_3_half_edge<Refs, WeightedAlphaComplex3>::
    T_Union_of_balls_boundary_3_half_edge(const Edge& edge, unsigned index, bool is_full_circle, bool is_degenerated)
      : Base(), 
	Info(edge, index), 
	m_is_degenerated(is_degenerated), 
	m_is_full_circle(is_full_circle)
    {
    }

    template<class Refs, class WeightedAlphaComplex3>
    void
    T_Union_of_balls_boundary_3_half_edge<Refs, WeightedAlphaComplex3>::
    set_full_circle(bool b)
    {
      this->m_is_full_circle = b;
    }

    template<class Refs, class WeightedAlphaComplex3>
    void
    T_Union_of_balls_boundary_3_half_edge<Refs, WeightedAlphaComplex3>::
    set_degenerated(bool b)
    {
      this->m_is_degenerated = b;
    }

    template<class Refs, class WeightedAlphaComplex3>
    bool
    T_Union_of_balls_boundary_3_half_edge<Refs, WeightedAlphaComplex3>::
    is_full_circle(void)const
    {
      return this->m_is_full_circle;
    }

    template<class Refs, class WeightedAlphaComplex3>
    bool
    T_Union_of_balls_boundary_3_half_edge<Refs, WeightedAlphaComplex3>::
    is_degenerated(void)const
    {
      return this->m_is_degenerated;
    }

    template<class Refs, class WeightedAlphaComplex3>
    bool
    T_Union_of_balls_boundary_3_half_edge<Refs, WeightedAlphaComplex3>::
    is_incident_to_degenerated_vertex(void)const
    {
      return !this->is_full_circle() && this->vertex()->is_degenerated();
    }

    template<class Refs, class WeightedAlphaComplex3>
    bool
    T_Union_of_balls_boundary_3_half_edge<Refs, WeightedAlphaComplex3>::
    is_degenerated_full_circle(void)const
    {
      if(this->is_degenerated())
	return false;
      if(!this->is_incident_to_degenerated_vertex())
	return false;

      int i;
      bool are_neighbors = this->vertex()->get_dual_simplex().first->has_neighbor
	(this->opposite()->vertex()->get_dual_simplex().first, i);

      return are_neighbors &&
	i == this->vertex()->get_dual_simplex().second;
    }

    template<class Refs, class WeightedAlphaComplex3>
    T_Union_of_balls_boundary_3_face<Refs, WeightedAlphaComplex3>::
    T_Union_of_balls_boundary_3_face(void)
      : Base(), 
	m_is_degenerated(false),
	m_is_full_sphere(false)
    {
    }

    template<class Refs, class WeightedAlphaComplex3>
    T_Union_of_balls_boundary_3_face<Refs, WeightedAlphaComplex3>::
    T_Union_of_balls_boundary_3_face(const Vertex_handle& vertex_handle,
				     unsigned index, bool is_full_sphere, bool is_degenerated)
      : Base(), 
	Info(vertex_handle, index), 
	m_is_degenerated(is_degenerated),
	m_is_full_sphere(is_full_sphere)
    {
    }

    template<class Refs, class WeightedAlphaComplex3>
    void
    T_Union_of_balls_boundary_3_face<Refs, WeightedAlphaComplex3>::
    set_full_sphere(bool b)
    {
      this->m_is_full_sphere = b;
    }

    template<class Refs, class WeightedAlphaComplex3>
    void
    T_Union_of_balls_boundary_3_face<Refs, WeightedAlphaComplex3>::
    set_degenerated(bool b)
    {
      this->m_is_degenerated = b;
    }

    template<class Refs, class WeightedAlphaComplex3>
    bool
    T_Union_of_balls_boundary_3_face<Refs, WeightedAlphaComplex3>::
    is_full_sphere(void)const
    {
      return this->m_is_full_sphere;
    }

    template<class Refs, class WeightedAlphaComplex3>
    bool
    T_Union_of_balls_boundary_3_face<Refs, WeightedAlphaComplex3>::
    is_degenerated(void)const
    {
      return this->m_is_degenerated;
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    class
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3,
					       IS_CCW, HalfedgeDSBase>::
    Get_weighted_point_from_sphere
    {
    public:
      typedef Weighted_point result_type;

      template <class Sphere3>
      Weighted_point operator()(const Sphere3& S)const
      {
	return Weighted_point(Point_3(S.center().x(), S.center().y(), S.center().z()),
			      S.squared_radius());
      }
    };

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    T_Union_of_balls_boundary_3_data_structure(void)
      : m_T(),
	m_Ac_ptr(NULL), 
	m_is_external_ac(true),
	m_nb_cavities(0)
    {
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    T_Union_of_balls_boundary_3_data_structure(WeightedAlphaComplex3& Ac)
      : m_T(),
	m_Ac_ptr(&Ac),
	m_is_external_ac(true),
	m_nb_cavities(0)
    {
      if(this->m_Ac_ptr->dimension() < 3)
	this->add_fake_vertices();
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    template<class InputIterator>
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    T_Union_of_balls_boundary_3_data_structure(InputIterator begin, InputIterator end, const FT& alpha)
      : m_T(boost::transform_iterator
	    <Get_weighted_point_from_sphere, 
	    InputIterator>(begin, Get_weighted_point_from_sphere()),
	    boost::transform_iterator
	    <Get_weighted_point_from_sphere, 
	    InputIterator>(end, Get_weighted_point_from_sphere())),
        m_Ac_ptr(new WeightedAlphaComplex3(this->m_T, alpha)),
	m_is_external_ac(false),
	m_nb_cavities(0)
    {
      if(this->m_Ac_ptr->dimension() < 3)
	this->add_fake_vertices();
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    ~T_Union_of_balls_boundary_3_data_structure(void)
    {
      if(!this->m_is_external_ac && this->m_Ac_ptr != NULL)
	delete this->m_Ac_ptr;
      this->m_Ac_ptr = NULL;
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    const WeightedAlphaComplex3&
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    get_alpha_complex(void)const
    {
      assert(this->m_Ac_ptr != NULL);
      return *this->m_Ac_ptr;
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    unsigned
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    get_number_of_holes(Face_handle face)const
    {
      return this->m_holes_map.find(face)->second.size();
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    unsigned 
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    get_number_of_connected_components_of_faces(void)const
    {
      return this->m_cc_of_faces.size();
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    const typename T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    Face_connected_component&
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    get_connected_component_of_faces(unsigned i)const
    {
      assert(i < this->m_cc_of_faces.size());
      return this->m_cc_of_faces[i];
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    unsigned 
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    get_number_of_exterior_connected_components_of_faces(void)const
    {
      assert(!this->m_exterior_ccs.empty());
      return this->m_exterior_ccs.size();
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    const typename T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    Face_connected_component&
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    get_exterior_connected_component_of_faces(unsigned i)const
    {
      assert(i < this->m_exterior_ccs.size());
      return this->m_cc_of_faces[this->m_exterior_ccs[i] ];
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    unsigned 
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    get_number_of_interior_connected_components_of_faces(void)const
    {
      assert(!this->m_interior_ccs.empty());
      return this->m_interior_ccs.size();
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    const typename T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    Face_connected_component&
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    get_interior_connected_component_of_faces(unsigned i)const
    {
      assert(i < this->m_interior_ccs.size());
      return this->m_cc_of_faces[this->m_interior_ccs[i] ];
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    unsigned 
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    get_number_of_cavities(void)const
    {
      return this->m_nb_cavities;
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    unsigned 
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    get_number_of_connected_components_of_faces_of_cavity(unsigned i)const
    {
      unsigned n = 0;
      for(unsigned j = 0; j < this->m_nb_cavities; j++)
	if(this->m_cavities[j] == i)
	  n++;
      return n;
    }
  
    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    void
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    add_fake_vertex(void)
    {
      assert(this->m_Ac_ptr->number_of_vertices() > 0);
      CGAL::Bbox_3 bbox(0, 0, 0, 1, 1, 1);

      for(typename WeightedAlphaComplex3::Finite_vertices_iterator 
	    it = this->m_Ac_ptr->finite_vertices_begin();
	  it != this->m_Ac_ptr->finite_vertices_end(); it++)
	{ 
	  CGAL::Bbox_3 bbox_vertex(CGAL::to_double(it->point().point().x()) - 
				   CGAL::sqrt(CGAL::to_double(it->point().weight())),
				   CGAL::to_double(it->point().point().y()) - 
				   CGAL::sqrt(CGAL::to_double(it->point().weight())),
				   CGAL::to_double(it->point().point().z()) - 
				   CGAL::sqrt(CGAL::to_double(it->point().weight())),
				   CGAL::to_double(it->point().point().x()) + 
				   CGAL::sqrt(CGAL::to_double(it->point().weight())),
				   CGAL::to_double(it->point().point().y()) + 
				   CGAL::sqrt(CGAL::to_double(it->point().weight())),
				   CGAL::to_double(it->point().point().z()) + 
				   CGAL::sqrt(CGAL::to_double(it->point().weight())));
	  bbox = bbox + bbox_vertex;
	}
      int x  = (rand() % 2)*2 - 1;
      int y  = (rand() % 2)*2 - 1;
      int z  = (rand() % 2)*2 - 1;
      typename WeightedAlphaComplex3::Weighted_point 
	wp(typename WeightedAlphaComplex3::Bare_point((x > 0) ? (bbox.xmax() + x) : (bbox.xmin() + x), 
						      (y > 0) ? (bbox.ymax() + y) : (bbox.ymin() + y), 
						      (z > 0) ? (bbox.zmax() + z) : (bbox.zmin() + z)), 
	   this->m_Ac_ptr->get_alpha() - 1);
      this->m_Ac_ptr->insert(wp);
    }
  
    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    void
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    add_fake_vertices(void)
    {
      while(this->m_Ac_ptr->dimension() < 3)
	this->add_fake_vertex();
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    void
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    set_alpha_complex(WeightedAlphaComplex3& Ac)
    {
      this->clear();
      this->m_holes_map.clear();
      this->m_cc_of_faces.clear();
      if(this->m_Ac_ptr != NULL)
	if(!this->m_is_external_ac)
	  delete this->m_Ac_ptr;
      this->m_is_external_ac = true;
      this->m_Ac_ptr = &Ac;
      if(this->m_Ac_ptr->dimension() < 3)
	this->add_fake_vertices();
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    template<class InputIterator>
    void
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    set_alpha_complex(InputIterator begin, InputIterator end, const FT& alpha)
    {
      this->clear();
      this->m_holes_map.clear();
      this->m_cc_of_faces.clear();
      if(this->m_Ac_ptr != NULL)
	if(!this->m_is_external_ac)
	  delete this->m_Ac_ptr;
      this->m_is_external_ac = false;
      this->m_Ac_ptr = new WeightedAlphaComplex3(alpha);
      Get_weighted_point_from_sphere get_wp;
      for(InputIterator it = begin; it != end; it++)
	this->m_Ac_ptr->insert(get_wp(*it));
      if(this->m_Ac_ptr->dimension() < 3)
	this->add_fake_vertices();
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    typename T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::Vertex_handle
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    vertices_push_back(const typename WeightedAlphaComplex3::Facet& facet, bool is_degenerated)
    {
      assert(this->m_Ac_ptr->classify(facet.first) == WeightedAlphaComplex3::EXTERIOR);
      Vertex_handle v =  Base::vertices_push_back(typename Base::Vertex());
      v->set_dual_simplex(facet);
      v->set_index(this->size_of_vertices() - 1);
      v->set_degenerated(is_degenerated);
      return v;
    }
  
    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    typename T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::Halfedge_handle
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    edges_push_back(const typename WeightedAlphaComplex3::Edge& edge, bool is_degenerated)
    {
      Halfedge_handle h = Base::edges_push_back(typename Base::Halfedge(), typename Base::Halfedge());
      h->set_dual_simplex(edge);
      h->set_index(this->size_of_halfedges() - 2);
      h->set_full_circle(this->m_Ac_ptr->classify(edge) == WeightedAlphaComplex3::SINGULAR);
      h->set_degenerated(is_degenerated);
      h->opposite()->set_dual_simplex(typename WeightedAlphaComplex3::Edge(edge.first, edge.third, edge.second));
      h->opposite()->set_index(this->size_of_halfedges() - 1);
      h->opposite()->set_full_circle(h->is_full_circle());
      h->opposite()->set_degenerated(h->is_degenerated());
      return h;
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    typename T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::Face_handle
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    faces_push_back(typename WeightedAlphaComplex3::Vertex_handle vertex, bool is_degenerated)
    {
      Face_handle f = Base::faces_push_back(typename Base::Face());
      f->set_dual_simplex(vertex);
      f->set_index(this->size_of_faces() - 1);
      f->set_degenerated(is_degenerated);
      f->set_full_sphere(this->m_Ac_ptr->classify(vertex) == WeightedAlphaComplex3::SINGULAR);
    
      this->m_holes_map.insert(std::make_pair(f, Hole_leader_list()));
      return f;
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    void
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    insert_hole(Face_handle face, Halfedge_handle halfedge)
    {
      this->m_holes_map.find(face)->second.push_back(halfedge);
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    void
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    insert_new_connected_component(void)
    {
      this->m_cc_of_faces.push_back(Face_connected_component());
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    void
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    push_back_face_in_connected_component(Face_handle face)
    {
      this->m_cc_of_faces.back().push_back(face);
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    void
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    push_back_exterior_connected_component(unsigned i)
    {
      assert(this->m_cc_of_faces.size() > i);
      this->m_exterior_ccs.push_back(i);
      for(typename Face_connected_component::iterator it = this->m_cc_of_faces[i].begin();
	  it != this->m_cc_of_faces[i].end(); it++)
	(*it)->set_exterior(true);
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    void
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    push_back_interior_connected_component(unsigned i)
    {
      assert(this->m_cc_of_faces.size() > i);
      this->m_interior_ccs.push_back(i);
      for(typename Face_connected_component::iterator it = this->m_cc_of_faces[i].begin();
	  it != this->m_cc_of_faces[i].end(); it++)
	(*it)->set_exterior(false);
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    void
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    add_new_cavity(unsigned i)
    {
      assert(this->m_cc_of_faces.size() > i);
      while(this->m_cavities.size() <= i)
	this->m_cavities.push_back(-1);
      
      this->m_cavities[i] = this->m_nb_cavities;
      
      this->m_cavities_cells.push_back(std::set<typename WeightedAlphaComplex3::Cell_handle>());
      this->m_nb_cavities++;
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    void
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    add_cell_to_cavity_of_ith_cc_of_faces(typename WeightedAlphaComplex3::Cell_handle c, unsigned i)
    {
      this->m_cavities_cells[this->m_cavities[i]].insert(c);
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    void
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    add_interior_connected_component_to_cavity(unsigned i, unsigned j)
    {
      assert(this->m_cc_of_faces.size() > i && this->m_cc_of_faces.size() > j);
      while(this->m_cavities.size() <= i)
	this->m_cavities.push_back(-1);
      this->m_cavities[i] = this->m_cavities[j];
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    bool
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    is_internal_alpha_complex(void)const
    {
      return !this->m_is_external_ac;
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    bool
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    is_counter_clockwise_oriented(void)const
    {
      return IS_CCW;
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    bool
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    is_counter_clockwise_oriented(Halfedge_handle hds_e)const
    {
      assert(this->m_Ac_ptr != NULL);

      if(hds_e->is_full_circle())
	return this->is_counter_clockwise_oriented();

      typename WeightedAlphaComplex3::Vertex_handle v_1 = hds_e->face()->get_dual_simplex();
      typename WeightedAlphaComplex3::Vertex_handle v_2 = hds_e->opposite()->face()->get_dual_simplex();
      const typename WeightedAlphaComplex3::Facet&
	f = hds_e->opposite()->vertex()->get_dual_simplex();
      typename WeightedAlphaComplex3::Vertex_handle 
	v_3 = f.first->vertex(6 - (f.second + f.first->index(v_1) + f.first->index(v_2)));
      typename WeightedAlphaComplex3::Vertex_handle v_4 = f.first->vertex(f.second);
      return Is_counter_clockwise_oriented()(v_1, v_2, v_3, v_4, *this->m_Ac_ptr);
    } 

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    template <class SphericalKernel3>
    typename SphericalKernel3::Circular_arc_point_3
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    get_point(Vertex_handle v)const
    {
      //todo: find a trick for managing 2D triangulation cases. for
      //example: always select the reference point on a given halfspace, since it is 2D case.

      assert(this->m_Ac_ptr != NULL);
      assert(!this->m_Ac_ptr->is_infinite(v->get_dual_simplex().first) ||
	     !this->m_Ac_ptr->is_infinite(this->m_Ac_ptr->mirror_facet(v->get_dual_simplex()).first));
    
      const typename WeightedAlphaComplex3::Facet& f = v->get_dual_simplex();
      typename WeightedAlphaComplex3::Facet f_mirror = this->m_Ac_ptr->mirror_facet(f);
    
      typename SphericalKernel3::Sphere_3 S_1
	(CGAL::Cartesian_converter<Geometric_kernel, SphericalKernel3>()
	 (f.first->vertex((f.second + 1) % 4)->point().point()),
	 CGAL::NT_converter<FT, typename SphericalKernel3::FT>()
	 (f.first->vertex((f.second + 1) % 4)->point().weight() + this->m_Ac_ptr->get_alpha()));
      typename SphericalKernel3::Sphere_3 S_2
	(CGAL::Cartesian_converter<Geometric_kernel, SphericalKernel3>()
	 (f.first->vertex((f.second + 2) % 4)->point().point()),
	 CGAL::NT_converter<FT, typename SphericalKernel3::FT>()
	 (f.first->vertex((f.second + 2) % 4)->point().weight() + this->m_Ac_ptr->get_alpha()));
      typename SphericalKernel3::Sphere_3 S_3
	(CGAL::Cartesian_converter<Geometric_kernel, SphericalKernel3>()
	 (f.first->vertex((f.second + 3) % 4)->point().point()),
	 CGAL::NT_converter<FT, typename SphericalKernel3::FT>()
	 (f.first->vertex((f.second + 3) % 4)->point().weight() + this->m_Ac_ptr->get_alpha()));

      std::vector<CGAL::Object> intersections;
      typename SphericalKernel3::Intersect_3 intersection;
      intersection(S_1, S_2, S_3, std::back_inserter(intersections));

      //Previously, it was supposed that there spheres intersect at 2
      //points iff v is not degenerated. It happens that there are
      //cases where v is not degenareted but 3 spheres intersect at 1
      //point.
      assert(intersections.size() > 0 &&
	     ((v->is_degenerated() && intersections.size() == 1) ||
	      (!v->is_degenerated() && intersections.size() <= 2)));

      if(intersections.size() == 1)
	return CGAL::object_cast
	  <std::pair<typename SphericalKernel3::Circular_arc_point_3, unsigned> >
	  (intersections[0]).first;

      bool is_mirror = this->m_Ac_ptr->is_infinite(v->get_dual_simplex().first);
      typename SphericalKernel3::Point_3 p_ref
	(CGAL::Cartesian_converter<Geometric_kernel, SphericalKernel3>()
	 (!is_mirror ?  
	  f.first->vertex(f.second)->point().point() :
	  f_mirror.first->vertex(f_mirror.second)->point().point()));

      typename SphericalKernel3::Plane_3 P(S_1.center(), S_2.center(), S_3.center());
      typename SphericalKernel3::Circular_arc_point_3 q = CGAL::object_cast
	<std::pair<typename SphericalKernel3::Circular_arc_point_3, unsigned> >
	(intersections[0]).first;
      typename SphericalKernel3::Root_of_2 
	side_q = q.x()*P.a() + q.y()*P.b() + q.z()*P.c() + P.d();
      typename SphericalKernel3::FT
	side_p_ref = p_ref.x()*P.a() + p_ref.y()*P.b() + p_ref.z()*P.c() + P.d();
      if(is_mirror)
	side_p_ref *= -1;

      if(side_p_ref*side_q > 0)
	return q;
      else
	return CGAL::object_cast
	  <std::pair<typename SphericalKernel3::Circular_arc_point_3, unsigned> >
	  (intersections[1]).first;
    
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    template <class SphericalKernel3>
    typename SphericalKernel3::Circle_3
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    get_supporting_circle(Halfedge_handle h)const
    {
      assert(!h->is_degenerated());

      const typename WeightedAlphaComplex3::Edge& e = h->get_dual_simplex();
      typename SphericalKernel3::Sphere_3 S_1
	(CGAL::Cartesian_converter<Geometric_kernel, SphericalKernel3>()
	 (e.first->vertex(e.second)->point().point()),
	 CGAL::NT_converter<FT, typename SphericalKernel3::FT>()
	 (e.first->vertex(e.second)->point().weight() + this->m_Ac_ptr->get_alpha()));
      typename SphericalKernel3::Sphere_3 S_2
	(CGAL::Cartesian_converter<Geometric_kernel, SphericalKernel3>()
	 (e.first->vertex(e.third)->point().point()),
	 CGAL::NT_converter<FT, typename SphericalKernel3::FT>()
	 (e.first->vertex(e.third)->point().weight() + this->m_Ac_ptr->get_alpha()));

      assert(typename SphericalKernel3::Do_intersect_3()(S_1, S_2));
    
      typename SphericalKernel3::Intersect_3 intersection;
      CGAL::Object obj = intersection(S_1, S_2);
      assert(obj.is<typename SphericalKernel3::Circle_3>());

      return CGAL::object_cast<typename SphericalKernel3::Circle_3>(obj);
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    template <class SphericalKernel3>
    typename SphericalKernel3::Circular_arc_3
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    get_circular_arc(Halfedge_handle h)const
    {
      assert(!h->is_degenerated());
      if(h->is_full_circle())
	return typename SphericalKernel3::Circular_arc_3
	  (this->template get_supporting_circle<SphericalKernel3>(h));
      else if(h->is_degenerated_full_circle())
	return typename SphericalKernel3::Circular_arc_3
	  (this->template get_supporting_circle<SphericalKernel3>(h),
	   this->template get_point<SphericalKernel3>(h->vertex()));
      else
	{
	  typename SphericalKernel3::Circular_arc_point_3
	    source = this->template get_point<SphericalKernel3>(h->opposite()->vertex());
	  typename SphericalKernel3::Circular_arc_point_3
	    target = this->template get_point<SphericalKernel3>(h->vertex());
	  if(source != target)
	    return typename SphericalKernel3::Circular_arc_3
	      (this->template get_supporting_circle<SphericalKernel3>(h), source, target);
	  else
	    return typename SphericalKernel3::Circular_arc_3
	      (this->template get_supporting_circle<SphericalKernel3>(h), source);
	}
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    template <class SphericalKernel3>
    typename SphericalKernel3::Sphere_3
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    get_supporting_sphere(Face_handle f)const
    {
      return typename SphericalKernel3::Sphere_3
	(CGAL::Cartesian_converter<Geometric_kernel, SphericalKernel3>()
	 (f->get_dual_simplex()->point().point()),
	 CGAL::NT_converter<FT, typename SphericalKernel3::FT>()
	 (f->get_dual_simplex()->point().weight() + this->m_Ac_ptr->get_alpha()));
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    bool
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    is_connected_component_of_faces_bounding_cavity(unsigned i, int j)const
    {
      if(i >= this->m_cavities.size())
	return false;
      return this->m_cavities[i] == j;
    }


    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    bool
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    is_cell_in_cavity(typename WeightedAlphaComplex3::Cell_handle c, unsigned i)const
    {
      return this->m_cavities_cells[i].find(c) != this->m_cavities_cells[i].end();
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    typename T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::Hole_leader_iterator 
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    holes_begin(Face_handle face)const
    {
      return this->m_holes_map.find(face)->second.begin();
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    typename T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::Hole_leader_iterator 
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    holes_end(Face_handle face)const
    {
      return this->m_holes_map.find(face)->second.end();
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    typename T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    Face_connected_component_vector_iterator
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    connected_components_of_faces_begin(void)const
    {
      return this->m_cc_of_faces.begin();
    }

    template<class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    typename T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    Face_connected_component_vector_iterator
    T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::
    connected_components_of_faces_end(void)const
    {
      return this->m_cc_of_faces.end();
    }

  }//end namespace GT

}//end namespace SBL

#endif

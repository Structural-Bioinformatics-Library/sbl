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
#ifndef _SBL_GT_UNION_OF_BALLS_BOUNDARY_3_BUILDER_HPP_
#define _SBL_GT_UNION_OF_BALLS_BOUNDARY_3_BUILDER_HPP_

/** \file Union_of_balls_boundary_3_builder.hpp
   \brief Builder for the boundary of the union of 3D balls with a half-edge data structure for CGAL.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> :

   \li SBL/GT/Triangulation_extension_3.hpp

   \li SBL/CADS/Union_find.hpp
 
   <b>External Dependency list</b> : None\n
*/

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _CGAL_GMPQ_H_
#define _CGAL_GMPQ_H_
#include <CGAL/Gmpq.h>
#endif

#ifndef CGAL_VERSION_GEQ_4_10
#ifndef _CGAL_REGULAR_TRIANGULATION_EUCLIDEAN_TRAITS_3_H_
#define _CGAL_REGULAR_TRIANGULATION_EUCLIDEAN_TRAITS_3_H_
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#endif
#endif

#ifndef _SBL_CADS_UNION_FIND_HPP_
#include <SBL/CADS/Union_find.hpp>
#endif

#ifndef _SBL_GT_TRIANGULATION_EXTENSION_3_HPP_
#include <SBL/GT/Triangulation_extension_3.hpp>
#endif

namespace SBL
{

  namespace GT
  {
    
    //List of classes
    template <class UnionOfBallsBoundaryDS, class ExactNT> 
    class T_Union_of_balls_boundary_3_builder;      

    /**
       \brief Functor filling a HDS of the Boundary of an union of balls.

       \details The input is an alpha-complex of a set of balls. The
       algorithm works in 6 steps:

       \li 1) Building the vertices: it consists to iterate over the
       facets of the alpha-complex and to insert one vertex for each
       SINGULAR facet, and two vertices for each REGULAR facet. Note
       that a vertex knows its corresponding facet. Furthermore, the
       associated facet of a vertex is set such that its associated cell
       is the EXTERIOR one that contains the vertex.

       \li 2) Building the halfedges: it consists to iterate over the
       edges of the alpha-complex and inserting pairs of halfedges (one
       halfedge and its opposite) corresponding to SINGULAR and REGULAR
       edges. For a SINGULAR edge, the pair of halfedges represents a
       full circle. For a REGULAR edge, we iterate over the incident
       cells to this edge: for each interval of EXTERIOR cell in between
       two facets that are SINGULAR or REGULAR, we insert a pair of
       halfedges and we link the halfedges to their incident vertex
       (corresponding to the SINGULAR or REGULAR facets). Note that
       halfedges know their corresponding edge, and that two opposite
       halfedges have edges such that the order of their vertices are
       opposite. Note also that at this step, for each vertex incident
       to an halfedge, we map the vertex to the opposite halfedge.

       \li 3) Linking the halfedges: it consists to run an Union-Find
       algorithm over all halfedges, and then to link all the halfedges
       in each connected component. To do so, we first link in the
       Union-Find data structure all halfedges that have a vertex in
       common (using the map in step 2). Then, for each leader of a
       connected component, we associate a ball to this leader (note
       that if the ORIENTATION_TAG of the HDS is set to true, the
       asscoiated ball is the one on the left of the leader): we
       recursively link the leader to the halfedge mapped with the
       incident vertex of the leader that bounds its associated ball,
       and we repeat this process for the opposite halfedge (with the
       other ball) of the leader, for the linked halfedge (with the same
       ball), and for the opposite linked halfedge (with the other ball).

       \li 4) Building the faces: it consists to iterate over the
       vertices of the alpha-complex and to insert faces corresponding
       to the spherical caps of the REGULAR and SINGULAR vertices. For a
       SINGULAR vertex, a face coresponding to the full ball is
       inserted. For a REGULAR vertex, an Union-Find algorithms allows
       to group all consecutive EXTERIOR cells incident to the vertex,
       defining one face per connected component. Note also that a
       second Union-Find algorithm is used for grouping the halfedges
       around the face in CCB: for each CCB, we arbitrarily attach the
       first one to the face as the reference CCB, and all other ones as
       holes.

       \li 5) Linking the faces: it consists to run an Union-Find
       algorithm for linking all the adjacent faces. The resulting
       connected components are the connected components of the boundary
       and are store in the HDS. 

       \li 6) Finding the exterior connected components of faces: it
       consists to run an Union-Find algorithm over all EXTERIOR cells
       joined by EXTERIOR facets: then, for each c.c. of faces, we just
       take one of the incident EXTERIOR of one of the face and check
       that it is on the same c.c. than an infinite cell.

       Note that the algorithm is designed such that it is possible to
       fill the HDS only with vertices, or with the vertices and the
       halfedges, or with all the items.
    */
    template<class UnionOfBallsBoundaryDS, class ExactNT = CGAL::Gmpq> 
    class T_Union_of_balls_boundary_3_builder
    {
      
    public:
      
      typedef T_Union_of_balls_boundary_3_builder
      <UnionOfBallsBoundaryDS, ExactNT>                                 Self;

      // HDS Types

    private:

      typedef typename UnionOfBallsBoundaryDS::Face_handle     HDS_face_handle;

      typedef typename UnionOfBallsBoundaryDS::Halfedge_handle HDS_halfedge_handle;

      typedef typename UnionOfBallsBoundaryDS::Vertex_handle   HDS_vertex_handle;

      // Alpha-complex Types

    public:

      typedef typename UnionOfBallsBoundaryDS::Weighted_alpha_complex_3  Weighted_alpha_complex_3;

      typedef typename Weighted_alpha_complex_3::FT                      FT;

    private:

      typedef typename Weighted_alpha_complex_3::Triangulation::Geom_traits Geom_traits;

      typedef CGAL::Simple_cartesian<ExactNT>                               Exact_kernel;

#ifdef CGAL_VERSION_GEQ_4_10
      typedef Exact_kernel          Exact_geom_traits;
#else
      typedef typename 
      CGAL::Regular_triangulation_euclidean_traits_3<Exact_kernel>          Exact_geom_traits;
#endif
      
      typedef typename Weighted_alpha_complex_3::Vertex_handle            AC_vertex_handle;

      typedef typename Weighted_alpha_complex_3::Cell_handle              AC_cell_handle;

      typedef typename Weighted_alpha_complex_3::Edge                     AC_edge;

      typedef typename Weighted_alpha_complex_3::Facet                    AC_facet;

      typedef typename Weighted_alpha_complex_3::Cell_circulator          Cell_circulator;

      typedef T_Triangulation_extension_3
      <Weighted_alpha_complex_3>                                          Alpha_complex_extension;

      typedef typename Alpha_complex_extension::Get_common_facet          Get_common_facet;

      typedef typename Alpha_complex_extension::
      Is_counter_clockwise_oriented                                       Is_counter_clockwise_oriented;

      // Union-Find Types

    private:

      typedef CADS::T_Union_find_contains_with_map<AC_cell_handle>        Union_find_engine_for_cells;

      typedef typename Union_find_engine_for_cells::Vertex*               UFC_vertex_handle;

      typedef typename Union_find_engine_for_cells::Leaders_iterator      UFC_leader_iterator;

      typedef typename Union_find_engine_for_cells::
      Independent_set_iterator                                            UFC_cc_iterator;

      typedef CADS::T_Union_find_contains_with_map<HDS_halfedge_handle>   Union_find_engine_for_halfedges;

      typedef typename Union_find_engine_for_halfedges::Vertex*           UFH_vertex_handle;

      typedef typename Union_find_engine_for_halfedges::Leaders_iterator  UFH_leader_iterator;

      typedef CADS::T_Union_find_contains_with_map<HDS_face_handle>       Union_find_engine_for_faces;

      typedef typename Union_find_engine_for_faces::Vertex*               UFF_vertex_handle;

      typedef typename Union_find_engine_for_faces::Leaders_iterator      UFF_leader_iterator;

      // Incident Halfedges Map Types

    private:


      typedef std::pair<HDS_halfedge_handle, AC_vertex_handle>Halfedge_vertex_pair;

      typedef std::stack<Halfedge_vertex_pair>                Halfedge_vertex_pair_stack;

      typedef std::multimap<AC_vertex_handle,
			    HDS_halfedge_handle>              Vertex_to_incident_halfedges_map;

      typedef typename Vertex_to_incident_halfedges_map::
      iterator                                                Vertex_to_incident_halfedges_iterator;


      typedef std::map<AC_vertex_handle,
		       Vertex_to_incident_halfedges_map>      Vertices_to_incident_halfedges_map;
      
      typedef typename Vertices_to_incident_halfedges_map::
      iterator                                                Vertices_to_incident_halfedges_iterator;

      // Facet to Vertices Map Types

    private:

      typedef std::set<HDS_vertex_handle>                     HDS_vertex_set; 

      typedef typename HDS_vertex_set::iterator               HDS_vertex_set_iterator; 

      typedef std::vector<HDS_vertex_set>                     HDS_vertex_set_vector; 

      typedef std::map<AC_cell_handle, HDS_vertex_set_vector> Facet_to_vertices_map;

      typedef typename Facet_to_vertices_map::iterator        Facet_to_vertices_iterator;

      // Not incident halfedges Map Types

    private:

      typedef std::multimap<HDS_vertex_handle, 
			    HDS_halfedge_handle>              Not_incident_halfedge_map;

      typedef typename Not_incident_halfedge_map::
      const_iterator                                          Not_incident_halfedge_iterator;

      //! \name Attributes
      //! @{

    private:

      Vertices_to_incident_halfedges_map m_vertices_to_halfedges_map;

      Facet_to_vertices_map              m_facet_to_vertices_map;
      
      Not_incident_halfedge_map          m_not_incident_halfedges_map;

      //! @}
      //! \name Functors
      //! @{

    public:

      inline void operator()(UnionOfBallsBoundaryDS& ubb, 
			     unsigned dim = 2);

      inline void operator()(UnionOfBallsBoundaryDS& ubb, Weighted_alpha_complex_3& Ac, 
			     unsigned dim = 2);

      template<class InputIterator>
      inline void operator()(UnionOfBallsBoundaryDS& ubb, InputIterator begin, InputIterator end, 
			     const FT& alpha = 0., unsigned dim = 2);
      
      //! @}
      //! \name Union-Find algorithms
      //! @{

    private:

      //! \details Prepare the engine by storing all exterior cells incident to vertex.
      inline void prepare_union_find_for_cells(UnionOfBallsBoundaryDS& ubb, 
					       AC_vertex_handle vertex,
					       Union_find_engine_for_cells& ufc);

      template <class InputIterator>
      inline void prepare_union_find_for_cells(UnionOfBallsBoundaryDS& ubb, 
					       InputIterator begin,
					       InputIterator end,
					       UFC_vertex_handle& infinite_cell,
					       Union_find_engine_for_cells& ufc);

      //! \details Join all cells that are connected by an EXTERIOR facet.
      inline void run_union_find_for_cells(UnionOfBallsBoundaryDS& ubb, 
					   AC_vertex_handle vertex, 
					   Union_find_engine_for_cells& ufc);

      template <class InputIterator>
      inline void run_union_find_for_cells(UnionOfBallsBoundaryDS& ubb, 
					   InputIterator begin, InputIterator end,
					   Union_find_engine_for_cells& ufc);

      //! \details  Prepare the engine by storing all halfedge in between [begin, end).
      template <class InputIterator>
      inline void prepare_union_find_for_halfedges(InputIterator begin, InputIterator end,
						   Union_find_engine_for_halfedges& ufh);

      //! \details  Prepare the engine by storing all halfedge in between [begin, end).
      template <class InputIterator>
      inline void prepare_union_find_for_halfedges(UnionOfBallsBoundaryDS& ubb,
						   InputIterator begin, InputIterator end,
						   Union_find_engine_for_halfedges& ufh);
    
      template <class OutputIterator>
      inline OutputIterator push_back_singular_halfedge(UnionOfBallsBoundaryDS& ubb, 
							const AC_edge& edge,
							OutputIterator out);

      template <class InputIterator, class OutputIterator>
      inline OutputIterator push_back_regular_halfedges(UnionOfBallsBoundaryDS& ubb, 
							AC_vertex_handle vertex,
							InputIterator begin, InputIterator end,
							OutputIterator out)const;

      template <class OutputIterator>
      inline OutputIterator push_back_regular_halfedges(UnionOfBallsBoundaryDS& ubb, 
							AC_vertex_handle vertex,
							const AC_edge& edge, OutputIterator out);

      inline void prepare_union_find_for_halfedges(UnionOfBallsBoundaryDS& ubb, 
						   AC_vertex_handle vertex,
						   Union_find_engine_for_halfedges& ufh);

      inline void run_union_find_for_halfedges(UnionOfBallsBoundaryDS& ubb, 
					       Union_find_engine_for_halfedges& ufh)const;

      template <class InputIterator>
      inline void prepare_union_find_for_faces(InputIterator begin, InputIterator end,
					       Union_find_engine_for_faces& uff)const;

      template <class InputIterator>
      inline void run_union_find_for_faces(InputIterator begin, InputIterator end,
					   Union_find_engine_for_faces& uff)const;
      
      //! @}
      //! \name Building Vertices
      //! @{

    private:

      inline bool is_singular_facet_with_one_dual_vertex_filtered(const UnionOfBallsBoundaryDS& ubb, 
								  const AC_facet& facet)const;

      template <class GeomTraits>
      inline bool is_singular_facet_with_one_dual_vertex(const UnionOfBallsBoundaryDS& ubb, 
							 const AC_facet& facet)const;

      inline void build_vertex_from_singular_facet(UnionOfBallsBoundaryDS& ubb, 
						   const AC_facet& facet,
						   bool is_degenerated);

      inline void build_vertex_from_regular_facet(UnionOfBallsBoundaryDS& ubb, 
						  const AC_facet& facet);

      inline void build_vertices_from_facet(UnionOfBallsBoundaryDS& ubb, 
					    const AC_facet& facet);

      template <class InputIterator>
      inline void build_vertices(UnionOfBallsBoundaryDS& ubb,
				 InputIterator begin, InputIterator end);

      //! @}
      //! \name Building Halfedges
      //! @{

    private:

      inline bool is_edge_reduced_to_one_dual_vertex_filtered(const UnionOfBallsBoundaryDS& ubb, 
							      const AC_edge& edge)const;

      template <class GeomTraits>
      inline bool is_edge_reduced_to_one_dual_vertex(const UnionOfBallsBoundaryDS& ubb, 
						     const AC_edge& edge)const;

      //! \details Iterate over cells incident to an edge until an
      //! exterior cell or a singular facet is reached, and store the
      //! vertex starting the halfedge in the hds.
      inline Cell_circulator get_next_beginning_of_halfedge(UnionOfBallsBoundaryDS& ubb, 
							    Cell_circulator cell, 
							    HDS_vertex_handle& vertex);

      //! \details Iterate over cells incident to an edge until an
      //! interior cell or a singular facet is reached, and store the
      //! vertex ending the halfedge in the hds.
      template <class OutputIterator>
      inline Cell_circulator get_next_end_of_halfedge(UnionOfBallsBoundaryDS& ubb, 
						      Cell_circulator cell, 
						      HDS_vertex_handle& vertex,
						      OutputIterator out);

      inline void add_halfedges_to_vertices(const AC_edge& edge, HDS_halfedge_handle halfedge);

      inline void build_halfedges_from_singular_edge(UnionOfBallsBoundaryDS& ubb, 
						     const AC_edge& edge);
      
      template <class InputIterator>
      inline void build_halfedges_in_between_vertices(UnionOfBallsBoundaryDS& ubb, 
						      const AC_edge& edge,
						      HDS_vertex_handle begin, 
						      HDS_vertex_handle end,
						      InputIterator cell_begin,
						      InputIterator cell_end);
      
      //! \details Iterate over the incident cells of edge, and for
      //! each interval of consecutive exterior cells, build a pair of
      //! halfedges.
      inline void build_halfedges_from_regular_edge(UnionOfBallsBoundaryDS& ubb,
						    const AC_edge& edge);

      inline void build_halfedges_from_edge(UnionOfBallsBoundaryDS& ubb, 
					    const AC_edge& edge);

      template <class InputIterator>
      inline void build_halfedges(UnionOfBallsBoundaryDS& ubb,
				  InputIterator begin, InputIterator end);

      //! @}
      //! \name Linking Halfedges
      //! @{

    private:

      inline AC_vertex_handle get_vertex_of_face_of_halfedge(UnionOfBallsBoundaryDS& ubb,
							     HDS_halfedge_handle halfedge)const;

      inline HDS_halfedge_handle
      get_next_halfedge_around_face_of_vertex(UnionOfBallsBoundaryDS& ubb,
					      HDS_halfedge_handle halfedge,
					      AC_vertex_handle vertex)const;
      
      inline void link_singular_halfedge(HDS_halfedge_handle halfedge)const;
      
      inline void link_regular_halfedges(UnionOfBallsBoundaryDS& ubb,
					 HDS_halfedge_handle halfedge)const;
      
      inline void link_halfedges_in_connected_component(UnionOfBallsBoundaryDS& ubb,
							HDS_halfedge_handle halfedge)const;

      template <class InputIterator>
      inline void link_halfedges(UnionOfBallsBoundaryDS& ubb, 
				 InputIterator begin, InputIterator end);

      //! @}
      //! \name Building Faces
      //! @{

    private:

      inline bool is_vertex_reduced_to_one_dual_vertex_filtered(const UnionOfBallsBoundaryDS& ubb, 
								AC_vertex_handle vertex)const;

      template <class GeomTraits>
      inline bool is_vertex_reduced_to_one_dual_vertex(const UnionOfBallsBoundaryDS& ubb, 
						       AC_vertex_handle vertex)const;
      
      inline bool is_singular_halfedge_belonging_to_face(UnionOfBallsBoundaryDS& ubb, 
							 HDS_halfedge_handle halfedge, 
							 Union_find_engine_for_cells& ufc,
							 UFC_vertex_handle uf_cell);
      
      //! \details check that the halfedge of the edge bounding facet belongs to the face pointed by if_cell
      inline bool 
      is_regular_halfedge_of_edge_bounding_facet_belonging_to_face(UnionOfBallsBoundaryDS& ubb, 
								   const AC_facet& facet,
								   Union_find_engine_for_cells& ufc,
								   UFC_vertex_handle uf_cell);

      inline bool is_regular_halfedge_belonging_to_face(UnionOfBallsBoundaryDS& ubb, 
							HDS_halfedge_handle halfedge, 
							Union_find_engine_for_cells& ufc,
							UFC_vertex_handle uf_cell);
      
      inline bool is_belonging_to_face(UnionOfBallsBoundaryDS& ubb, 
				       HDS_halfedge_handle halfedge, 
				       Union_find_engine_for_cells& ufc,
				       UFC_vertex_handle uf_cell);

      inline void add_hds_vertex_to_facet(const AC_facet& facet, HDS_vertex_handle vertex);
      
      template <class LeaderList>
      inline void build_face_from_regular_vertex(UnionOfBallsBoundaryDS& ubb, 
						 AC_vertex_handle vertex, 
						 Union_find_engine_for_cells& ufc,
						 UFC_vertex_handle uf_cell,
						 LeaderList& leaders,
						 Union_find_engine_for_halfedges& ufh);
      
      inline void build_face_from_singular_vertex(UnionOfBallsBoundaryDS& ubb, 
						  AC_vertex_handle vertex);

      inline void build_faces_from_regular_vertex(UnionOfBallsBoundaryDS& ubb,
						  AC_vertex_handle vertex);

      inline void build_faces_from_vertex(UnionOfBallsBoundaryDS& ubb, AC_vertex_handle vertex);

      template <class InputIterator>
      inline void build_faces(UnionOfBallsBoundaryDS& ubb,
			      InputIterator begin, InputIterator end);

      //! @}
      //! \name Linking Faces
      //! @{

    private:
    
      template<class InputIterator>
      inline void fill_connected_component_of_faces(UnionOfBallsBoundaryDS& ubb,
						    InputIterator begin, InputIterator end)const;

      template <class InputIterator>
      inline void link_faces(UnionOfBallsBoundaryDS& ubb,
			     InputIterator begin, InputIterator end)const;

      //! @}
      //! \name Finding the exterior c.c. of faces.
      //! @{

    private:

      template <class InputIterator>
      void store_exterior_connected_components_of_faces(UnionOfBallsBoundaryDS& ubb,
							InputIterator begin, InputIterator end);

      //! @}
      //! \name General Building
      //! @{

    private:

      inline void build(UnionOfBallsBoundaryDS& ubb, unsigned dim);

      //! @}

    };//end class T_Union_of_balls_boundary_3_builder

    //Implementation

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    operator()(UnionOfBallsBoundaryDS& ubb, unsigned dim)
    {
      ubb.clear();
      this->m_vertices_to_halfedges_map.clear();
      this->m_facet_to_vertices_map.clear();
      this->m_not_incident_halfedges_map.clear();
      this->build(ubb, dim);
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    operator()(UnionOfBallsBoundaryDS& ubb, Weighted_alpha_complex_3& Ac,
	       unsigned dim)
    {
      assert(!ubb.is_internal_alpha_complex());
      ubb.set_alpha_complex(Ac);
      this->m_vertices_to_halfedges_map.clear();
      this->m_facet_to_vertices_map.clear();
      this->m_not_incident_halfedges_map.clear();
      this->build(ubb, dim);
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    template<class InputIterator>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    operator()(UnionOfBallsBoundaryDS& ubb, InputIterator begin, InputIterator end,
	       const FT& alpha, unsigned dim)
    {
      assert(!ubb.is_internal_alpha_complex());
      ubb.set_alpha_complex(begin, end, alpha);
      this->m_vertices_to_halfedges_map.clear();
      this->m_facet_to_vertices_map.clear();
      this->m_not_incident_halfedges_map.clear();
      this->build(ubb, dim);
    }


    template<class UnionOfBallsBoundaryDS, class ExactNT>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    prepare_union_find_for_cells(UnionOfBallsBoundaryDS& ubb, 
				 AC_vertex_handle vertex,
				 Union_find_engine_for_cells& ufc)
    {
      std::vector<AC_cell_handle> cells;
      ubb.get_alpha_complex().incident_cells(vertex, std::back_inserter(cells));
      unsigned j = 0;
      for(unsigned i = 0; i < cells.size(); i++)
	if(ubb.get_alpha_complex().classify(cells[i]) == Weighted_alpha_complex_3::EXTERIOR)
	  {
	    ufc.make_set(cells[i]);
	    j++;
	  }
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    template <class InputIterator>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    prepare_union_find_for_cells(UnionOfBallsBoundaryDS& ubb, 
				 InputIterator begin, InputIterator end,
				 UFC_vertex_handle& infinite_cell,
				 Union_find_engine_for_cells& ufc)
    {
      ufc.clear();
      bool is_infinite_ok = false;
      for(InputIterator it = begin; it != end; it++)
	if(ubb.get_alpha_complex().classify(it) == Weighted_alpha_complex_3::EXTERIOR)
	  {
	    UFC_vertex_handle ufc_v = ufc.make_set(it);
	    if(ubb.get_alpha_complex().is_infinite(it))
	      if(!is_infinite_ok)
		{
		  infinite_cell = ufc_v;
		  is_infinite_ok = true;
		}
	  }
      
      if(is_infinite_ok)
	for(unsigned i = 0; i < ufc.get_number_of_vertices(); i++)
	  if(ubb.get_alpha_complex().is_infinite(ufc[i]->data()))
	    ufc.union_sets(infinite_cell, ufc[i]);
      
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    run_union_find_for_cells(UnionOfBallsBoundaryDS& ubb, 
			     AC_vertex_handle vertex,
			     Union_find_engine_for_cells& ufc)
    {
      std::vector<AC_facet> facets;
      ubb.get_alpha_complex().incident_facets(vertex, std::back_inserter(facets));
      for(unsigned i = 0; i < facets.size(); i++)
	if(ubb.get_alpha_complex().classify(facets[i]) == Weighted_alpha_complex_3::EXTERIOR)
	  {
	    AC_cell_handle c1 = facets[i].first;
	    AC_cell_handle c2 = c1->neighbor(facets[i].second);
	    ufc.union_sets(c1, c2);
	  }
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    template <class InputIterator>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    run_union_find_for_cells(UnionOfBallsBoundaryDS& ubb, 
			     InputIterator begin, InputIterator end,
			     Union_find_engine_for_cells& ufc)
    {
      for(InputIterator it = begin; it != end; it++)
	if(ubb.get_alpha_complex().classify(*it) == Weighted_alpha_complex_3::EXTERIOR)
	  {
	    AC_cell_handle c1 = (*it).first;
	    AC_cell_handle c2 = c1->neighbor((*it).second);

	    ufc.union_sets(c1, c2);
	  }
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    template<class InputIterator>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    prepare_union_find_for_halfedges(InputIterator begin, InputIterator end,
				     Union_find_engine_for_halfedges& ufh)
    {
      for(InputIterator it = begin; it != end; it++)
	ufh.make_set(it);
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    template<class InputIterator>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    prepare_union_find_for_halfedges(UnionOfBallsBoundaryDS& ubb,
				     InputIterator begin, InputIterator end,
				     Union_find_engine_for_halfedges& ufh)
    {
      for(InputIterator it = begin; it != end; it++)
	ufh.make_set(*it);
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    template <class OutputIterator>
    OutputIterator
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    push_back_singular_halfedge(UnionOfBallsBoundaryDS& ubb,
				const AC_edge& edge, OutputIterator out)
    {
      assert(ubb.get_alpha_complex().classify(edge) == Weighted_alpha_complex_3::SINGULAR);

      AC_vertex_handle u = edge.first->vertex(edge.second);
      AC_vertex_handle v =  edge.first->vertex(edge.third);
      if(v < u)
	std::swap(u, v);
      assert(this->m_vertices_to_halfedges_map.find(u)->second.count(v) == 2);

      Vertices_to_incident_halfedges_iterator 
	found_u = this->m_vertices_to_halfedges_map.find(u);
      Vertex_to_incident_halfedges_iterator 
	found_v = found_u->second.find(v);
      HDS_halfedge_handle hds_e = found_v->second;

      if(hds_e->face() != HDS_face_handle())
	{
	  found_v++;
	  hds_e = found_v->second;
	}

      assert(hds_e->face() == HDS_face_handle());
      *out = hds_e;
      out++;
      return out;
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    push_back_regular_halfedges(UnionOfBallsBoundaryDS& ubb, 
				AC_vertex_handle vertex,
				InputIterator begin, InputIterator end,
				OutputIterator out)const
    {
      for(InputIterator it = begin; it != end; it++)
	{
	  HDS_halfedge_handle hds_e = it->second;
	  
	  //We keep only edges on the right sense, i.e such that
	  //the next of the halfedge remains a halfedge bounding
	  //a face of vertex.
	  const AC_edge& e = hds_e->next()->get_dual_simplex();
	  if(e.first->vertex(e.second) != vertex &&
	     e.first->vertex(e.third) != vertex)
	    continue;
	  
	  *out = hds_e;
	  out++;
	}

      return out;
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    template <class OutputIterator>
    OutputIterator
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    push_back_regular_halfedges(UnionOfBallsBoundaryDS& ubb, 
				AC_vertex_handle vertex,
				const AC_edge& edge, OutputIterator out)
    {
      assert(ubb.get_alpha_complex().classify(edge) == Weighted_alpha_complex_3::REGULAR);

      AC_vertex_handle u =  edge.first->vertex(edge.second);
      AC_vertex_handle v =  edge.first->vertex(edge.third);
      if(v < u)
	std::swap(u, v);
      Vertices_to_incident_halfedges_iterator 
	found_u = this->m_vertices_to_halfedges_map.find(u);
      std::pair<Vertex_to_incident_halfedges_iterator,
		Vertex_to_incident_halfedges_iterator>
	equal_v = found_u->second.equal_range(v);
      return push_back_regular_halfedges(ubb, vertex,
					 equal_v.first,
					 equal_v.second,
					 out);
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    prepare_union_find_for_halfedges(UnionOfBallsBoundaryDS& ubb, 
				     AC_vertex_handle vertex,
				     Union_find_engine_for_halfedges& ufh)
    {
      std::vector<AC_edge> edges;
      std::vector<HDS_halfedge_handle> halfedges;
      ubb.get_alpha_complex().incident_edges(vertex, std::back_inserter(edges));
      for(unsigned i = 0; i < edges.size(); i++)
	switch(ubb.get_alpha_complex().classify(edges[i]))
	  {
	  case Weighted_alpha_complex_3::SINGULAR :
	    {
	      this->push_back_singular_halfedge(ubb, edges[i], std::back_inserter(halfedges));
	      break;
	    }
	  case Weighted_alpha_complex_3::REGULAR  :
	    {
	      this->push_back_regular_halfedges(ubb, vertex, edges[i],
						std::back_inserter(halfedges));
	      break;
	    }
	  default:
	    {
	      break;
	    }
	  }
      
      this->prepare_union_find_for_halfedges(ubb,
					     halfedges.begin(), halfedges.end(),
					     ufh);	      
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    run_union_find_for_halfedges(UnionOfBallsBoundaryDS& ubb, 
				 Union_find_engine_for_halfedges& ufh)const
    {
      for(unsigned i = 0; i < ufh.get_number_of_vertices(); i++)
	{
	  HDS_halfedge_handle halfedge_1 = ufh[i]->data();
	  if(ubb.get_alpha_complex().classify(halfedge_1->get_dual_simplex()) == 
	     Weighted_alpha_complex_3::REGULAR)
	    {
	      //case when the link is already done
	      if(halfedge_1->next() != HDS_halfedge_handle())
		ufh.union_sets(ufh[i], ufh.find_vertex(halfedge_1->next()));
	      else
		{
		  assert(this->m_not_incident_halfedges_map.count(halfedge_1->vertex()) == 3);
		  HDS_vertex_handle vertex = halfedge_1->vertex();
		  std::pair<Not_incident_halfedge_iterator,
			    Not_incident_halfedge_iterator> 
		    equal_range = this->m_not_incident_halfedges_map.equal_range(vertex);
		  for(Not_incident_halfedge_iterator it = equal_range.first; it != equal_range.second; it++)
		    ufh.union_sets(ufh[i], ufh.find_vertex((*it).second));
		}
	    }
	}
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    template <class InputIterator>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    prepare_union_find_for_faces(InputIterator begin, InputIterator end,
				 Union_find_engine_for_faces& uff)const
    {
      for(InputIterator it = begin; it != end; it++)
	uff.make_set(it);
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    template <class InputIterator>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    run_union_find_for_faces(InputIterator begin, InputIterator end,
			     Union_find_engine_for_faces& uff)const
    {
      for(InputIterator it = begin; it != end; it++)
	{
	  assert(it->face() != HDS_face_handle() &&
		 it->opposite()->face() != HDS_face_handle());
	  uff.union_sets(it->face(), it->opposite()->face());
	}
    }
  
    template<class UnionOfBallsBoundaryDS, class ExactNT>
    void 
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    add_hds_vertex_to_facet(const AC_facet& facet, HDS_vertex_handle vertex)
    {
      AC_cell_handle cell_1 = facet.first;
      AC_cell_handle cell_2 = cell_1->neighbor(facet.second);
      unsigned i = facet.second;
      if(cell_2 < cell_1)
	{
	  i = cell_2->index(cell_1);
	  std::swap(cell_1, cell_2);
	}

      Facet_to_vertices_iterator found_cell_1 = this->m_facet_to_vertices_map.find(cell_1);
      if(found_cell_1 == this->m_facet_to_vertices_map.end())
	{
	  found_cell_1 = this->m_facet_to_vertices_map.
	    insert(std::make_pair(cell_1, HDS_vertex_set_vector())).first;
	  found_cell_1->second.reserve(4);
	  found_cell_1->second.resize(4);
	}

      found_cell_1->second[i].insert(vertex);
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    bool
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    is_singular_facet_with_one_dual_vertex_filtered(const UnionOfBallsBoundaryDS& ubb, 
						    const AC_facet& facet)const
    {
      try
	{
	  return this->template is_singular_facet_with_one_dual_vertex<Geom_traits>(ubb, facet);
	}
      catch(CGAL::Uncertain_conversion_exception e)
	{
	  return this->template is_singular_facet_with_one_dual_vertex<Exact_geom_traits>(ubb, facet);
	}
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    template<class GeomTraits>
    bool
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    is_singular_facet_with_one_dual_vertex(const UnionOfBallsBoundaryDS& ubb, 
					   const AC_facet& facet)const
    {
      assert(ubb.get_alpha_complex().classify(facet) == Weighted_alpha_complex_3::SINGULAR);

      typename GeomTraits::Compare_weighted_squared_radius_3 compare;
      CGAL::Sign sign = compare(CGAL::Cartesian_converter<Geom_traits, GeomTraits>()
				(facet.first->vertex((facet.second + 1) % 4)->point()),
				CGAL::Cartesian_converter<Geom_traits, GeomTraits>()
				(facet.first->vertex((facet.second + 2) % 4)->point()),
				CGAL::Cartesian_converter<Geom_traits, GeomTraits>()
				(facet.first->vertex((facet.second + 3) % 4)->point()),
				CGAL::NT_converter<typename Geom_traits::FT, typename GeomTraits::FT>()
				(ubb.get_alpha_complex().get_alpha()));
      return sign == CGAL::ZERO;
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    build_vertex_from_singular_facet(UnionOfBallsBoundaryDS& ubb, const AC_facet& facet, 
				     bool is_degenerated)
    {
      assert(ubb.get_alpha_complex().classify(facet) == Weighted_alpha_complex_3::SINGULAR);
      HDS_vertex_handle vertex = ubb.vertices_push_back(facet, is_degenerated);
      this->add_hds_vertex_to_facet(facet, vertex);
      vertex->add_incident_cell(facet.first, ubb.get_alpha_complex());
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    build_vertex_from_regular_facet(UnionOfBallsBoundaryDS& ubb, const AC_facet& facet)
    {
      assert(ubb.get_alpha_complex().classify(facet) == Weighted_alpha_complex_3::REGULAR);

      HDS_vertex_handle vertex;
      if(ubb.get_alpha_complex().classify(facet.first) == Weighted_alpha_complex_3::EXTERIOR)
	{
	  vertex = ubb.vertices_push_back(facet, false);
	  vertex->add_incident_cell(facet.first, ubb.get_alpha_complex());
	}
      else
	{
	  vertex = ubb.vertices_push_back(ubb.get_alpha_complex().mirror_facet(facet), false);
	  vertex->add_incident_cell(vertex->get_dual_simplex().first, 
				    ubb.get_alpha_complex());
	}
      this->add_hds_vertex_to_facet(facet, vertex);
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    build_vertices_from_facet(UnionOfBallsBoundaryDS& ubb, const AC_facet& facet)
    {
      switch(ubb.get_alpha_complex().classify(facet))
	{
	case Weighted_alpha_complex_3::SINGULAR : 
	  {
	    bool is_degenerated = this->is_singular_facet_with_one_dual_vertex_filtered(ubb, facet);
	    this->build_vertex_from_singular_facet(ubb, facet, is_degenerated);
	    this->build_vertex_from_singular_facet(ubb, ubb.get_alpha_complex().mirror_facet(facet), 
						   is_degenerated);
	    break;
	  }
	case Weighted_alpha_complex_3::REGULAR  : 
	  {
	    this->build_vertex_from_regular_facet(ubb, facet);
	    break;
	  }
	default : 
	  {
	    break;
	  }
	}
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    template<class InputIterator>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    build_vertices(UnionOfBallsBoundaryDS& ubb, InputIterator begin, InputIterator end)
    {
      for(InputIterator it = begin; it != end; it++)
	this->build_vertices_from_facet(ubb, *it);
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    bool
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    is_edge_reduced_to_one_dual_vertex_filtered(const UnionOfBallsBoundaryDS& ubb, 
						const AC_edge& edge)const
    {
      try
	{
	  return this->template is_edge_reduced_to_one_dual_vertex<Geom_traits>(ubb, edge);
	}
      catch(CGAL::Uncertain_conversion_exception e)
	{
	  return this->template is_edge_reduced_to_one_dual_vertex<Exact_geom_traits>(ubb, edge);
	}
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    template <class GeomTraits>
    bool
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    is_edge_reduced_to_one_dual_vertex(const UnionOfBallsBoundaryDS& ubb, 
				       const AC_edge& edge)const
    {
      typename GeomTraits::Compare_weighted_squared_radius_3 compare;
      CGAL::Uncertain<CGAL::Sign> sign = compare(CGAL::Cartesian_converter<Geom_traits, GeomTraits>()
				(edge.first->vertex(edge.second)->point()),
				CGAL::Cartesian_converter<Geom_traits, GeomTraits>()
				(edge.first->vertex(edge.third)->point()),
				CGAL::NT_converter<typename Geom_traits::FT, typename GeomTraits::FT>()
				(ubb.get_alpha_complex().get_alpha()));
      //std::cout << sign.is_certain() << " " << sign.make_certain() << std::endl;
      return sign == CGAL::ZERO;
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    typename T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    Cell_circulator
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    get_next_beginning_of_halfedge(UnionOfBallsBoundaryDS& ubb, 
				   Cell_circulator cell, HDS_vertex_handle& vertex)
    {
      Cell_circulator next = cell;
      Cell_circulator last = cell;
      last--;

      AC_facet facet = Get_common_facet()(last, next);
      while(!((ubb.get_alpha_complex().classify(last) == Weighted_alpha_complex_3::INTERIOR &&
	       ubb.get_alpha_complex().classify(next) == Weighted_alpha_complex_3::EXTERIOR) ||
	      ubb.get_alpha_complex().classify(facet) == Weighted_alpha_complex_3::SINGULAR))
	{
	  next++;
	  last++;
	  facet = Get_common_facet()(last, next);
	}
    
      AC_cell_handle cell_in_map = ((AC_cell_handle)next < (AC_cell_handle)last) ? next : last;
      AC_cell_handle cell_not_in_map = (cell_in_map == (AC_cell_handle)next) ? last : next;
      Facet_to_vertices_iterator found = this->m_facet_to_vertices_map.find(cell_in_map);
      vertex = *found->second[cell_in_map->index(cell_not_in_map)].begin();
      if(found->second[cell_in_map->index(cell_not_in_map)].size() > 1 &&
	 next !=  vertex->get_dual_simplex().first)
	vertex = *found->second[cell_in_map->index(cell_not_in_map)].rbegin();

      return next;
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    template <class OutputIterator>
    typename T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    Cell_circulator
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    get_next_end_of_halfedge(UnionOfBallsBoundaryDS& ubb, 
			     Cell_circulator cell, HDS_vertex_handle& vertex,
			     OutputIterator out)
    {
      Cell_circulator next = cell;
      Cell_circulator last = cell;
      last--;
      *out = last;
      out++;

      AC_facet facet = Get_common_facet()(last, next);
            
      while(!((ubb.get_alpha_complex().classify(last) == Weighted_alpha_complex_3::EXTERIOR &&
	       ubb.get_alpha_complex().classify(next) == Weighted_alpha_complex_3::INTERIOR) ||
	      ubb.get_alpha_complex().classify(facet) == Weighted_alpha_complex_3::SINGULAR))
	{
	  next++;
	  last++;
	  *out = last;
	  out++;
	  facet = Get_common_facet()(last, next);
	}

      AC_cell_handle cell_in_map = ((AC_cell_handle)next < (AC_cell_handle)last) ? next : last;
      AC_cell_handle cell_not_in_map = (cell_in_map == (AC_cell_handle)next) ? last : next;
      Facet_to_vertices_iterator found = this->m_facet_to_vertices_map.find(cell_in_map);
      vertex = *found->second[cell_in_map->index(cell_not_in_map)].begin();
      if(found->second[cell_in_map->index(cell_not_in_map)].size() > 1 &&
	 last !=  vertex->get_dual_simplex().first)
	vertex = *found->second[cell_in_map->index(cell_not_in_map)].rbegin();

      return next;      
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    add_halfedges_to_vertices(const AC_edge& edge, HDS_halfedge_handle halfedge)
    {
      AC_vertex_handle u =  edge.first->vertex(edge.second);
      AC_vertex_handle v =  edge.first->vertex(edge.third);
      if(v < u)
	std::swap(u, v);
      Vertices_to_incident_halfedges_iterator found_u = this->m_vertices_to_halfedges_map.find(u);
      if(found_u == this->m_vertices_to_halfedges_map.end())
	found_u = this->m_vertices_to_halfedges_map.insert
	  (std::make_pair(u, Vertex_to_incident_halfedges_map())).first;
    
      found_u->second.insert(std::make_pair(v, halfedge));
      found_u->second.insert(std::make_pair(v, halfedge->opposite()));
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    build_halfedges_from_singular_edge(UnionOfBallsBoundaryDS& ubb, const AC_edge& edge)
    {
      assert(ubb.get_alpha_complex().classify(edge) == Weighted_alpha_complex_3::SINGULAR);

      HDS_halfedge_handle halfedge = 
	ubb.edges_push_back(edge, this->is_edge_reduced_to_one_dual_vertex_filtered(ubb, edge));

      this->add_halfedges_to_vertices(edge, halfedge);
      Cell_circulator cell = ubb.get_alpha_complex().incident_cells(edge);
      Cell_circulator end = cell;
      do
	{
	  if(ubb.get_alpha_complex().classify(cell) == Weighted_alpha_complex_3::EXTERIOR)
	    {
	      halfedge->add_incident_cell(cell, ubb.get_alpha_complex());
	      halfedge->opposite()->add_incident_cell(cell, ubb.get_alpha_complex());
	    }
	  cell++;
	}
      while(cell != end);
    }
    
    template<class UnionOfBallsBoundaryDS, class ExactNT>
    template <class InputIterator>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    build_halfedges_in_between_vertices(UnionOfBallsBoundaryDS& ubb, 
					const AC_edge& edge, 
					HDS_vertex_handle begin, HDS_vertex_handle end,
					InputIterator cell_begin, InputIterator cell_end)
    {
      assert(ubb.get_alpha_complex().classify(edge) == Weighted_alpha_complex_3::REGULAR);

      HDS_halfedge_handle halfedge = ubb.edges_push_back(edge, this->is_edge_reduced_to_one_dual_vertex_filtered(ubb, edge));
      AC_vertex_handle v_1 = edge.first->vertex(edge.second);
      AC_vertex_handle v_2 = edge.first->vertex(edge.third);
      const AC_facet&  f = begin->get_dual_simplex();
      AC_vertex_handle v_3 = f.first->vertex(6 - (f.second + f.first->index(v_1) + f.first->index(v_2)));
      AC_vertex_handle v_4 = f.first->vertex(f.second);
      bool is_ccw = Is_counter_clockwise_oriented()(v_1, v_2, v_3, v_4, ubb.get_alpha_complex());
      if(ubb.is_counter_clockwise_oriented() == is_ccw)
	{
	  halfedge->set_vertex(end);
	  halfedge->opposite()->set_vertex(begin);
	}
      else
	{
	  halfedge->set_vertex(begin);
	  halfedge->opposite()->set_vertex(end);
	}



      halfedge->set_vertex(end);
      halfedge->opposite()->set_vertex(begin);
      this->m_not_incident_halfedges_map.insert(std::make_pair(begin, halfedge));
      this->m_not_incident_halfedges_map.insert(std::make_pair(end, halfedge->opposite()));
      this->add_halfedges_to_vertices(edge, halfedge);

      for(InputIterator it = cell_begin; it != cell_end; it++)
	{
	  halfedge->add_incident_cell(*it, ubb.get_alpha_complex());
	  halfedge->opposite()->add_incident_cell(*it, ubb.get_alpha_complex());
	}
    }
    
    template<class UnionOfBallsBoundaryDS, class ExactNT>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    build_halfedges_from_regular_edge(UnionOfBallsBoundaryDS& ubb, const AC_edge& edge)
    {
      assert(ubb.get_alpha_complex().classify(edge) == Weighted_alpha_complex_3::REGULAR);

      Cell_circulator cell = ubb.get_alpha_complex().incident_cells(edge);
      HDS_vertex_handle vertex_begin;
      HDS_vertex_handle vertex_end;
      std::list<AC_cell_handle> cells;
      Cell_circulator end = this->get_next_beginning_of_halfedge(ubb, cell, vertex_begin);
      cell = end;
      do
	{
	  cell++;
	  cell = this->get_next_end_of_halfedge(ubb, cell, vertex_end, std::back_inserter(cells));
	  this->build_halfedges_in_between_vertices(ubb, edge, vertex_begin, vertex_end,
						    cells.begin(), cells.end());
	  cell = this->get_next_beginning_of_halfedge(ubb, cell, vertex_begin);
	  cells.clear();
	}
      while(cell != end);
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    build_halfedges_from_edge(UnionOfBallsBoundaryDS& ubb,
			      const AC_edge& edge)
    {
      switch(ubb.get_alpha_complex().classify(edge))
	{
	case Weighted_alpha_complex_3::SINGULAR : 
	  {
	    this->build_halfedges_from_singular_edge(ubb, edge);
	    break;
	  }
	case Weighted_alpha_complex_3::REGULAR  : 
	  {
	    this->build_halfedges_from_regular_edge(ubb, edge);
	    break;
	  }
	default:
	  break;
	}
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    template<class InputIterator>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    build_halfedges(UnionOfBallsBoundaryDS& ubb, 
		    InputIterator begin, InputIterator end)
    {
      for(InputIterator it = begin; it != end; it++)
	this->build_halfedges_from_edge(ubb, *it);
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    typename T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::AC_vertex_handle 
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    get_vertex_of_face_of_halfedge(UnionOfBallsBoundaryDS& ubb,
				   HDS_halfedge_handle halfedge)const
    {
      return halfedge->get_dual_simplex().first->vertex(halfedge->get_dual_simplex().second);
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    typename T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::HDS_halfedge_handle 
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    get_next_halfedge_around_face_of_vertex(UnionOfBallsBoundaryDS& ubb,
					    HDS_halfedge_handle halfedge,
					    AC_vertex_handle vertex)const
    {
      assert(halfedge->next() == HDS_halfedge_handle());

      AC_edge edge = halfedge->get_dual_simplex();

      HDS_vertex_handle hds_v = halfedge->vertex();
      //there are necessarily 3 not incident edges to hds_v
      assert(this->m_not_incident_halfedges_map.count(hds_v) == 3);

      HDS_halfedge_handle next_halfedge;
      bool next_found = false;
      std::pair<Not_incident_halfedge_iterator,
		Not_incident_halfedge_iterator> 
	equal_range = this->m_not_incident_halfedges_map.equal_range(hds_v);
      for(Not_incident_halfedge_iterator it = equal_range.first; it != equal_range.second && !next_found; it++)
	{
	  next_halfedge = it->second;
	  //if the next halfedge is the opposite of this halfedge, it is not the candidate
	  if(next_halfedge->opposite() == halfedge)
	    continue;

	  const AC_edge& next_edge = next_halfedge->get_dual_simplex();

	  if(vertex == next_edge.first->vertex(next_edge.second) ||
	     vertex == next_edge.first->vertex(next_edge.third))
	    {
	      assert(next_halfedge->prev() == HDS_halfedge_handle());
	      next_found = true;
	    }
	}

      //there is necessarily a next one
      assert(next_found);
      return next_halfedge;
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    link_singular_halfedge(HDS_halfedge_handle halfedge)const
    {
      halfedge->set_next(halfedge);
      halfedge->set_prev(halfedge);
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    link_regular_halfedges(UnionOfBallsBoundaryDS& ubb,
			   HDS_halfedge_handle halfedge)const
    {
      assert(ubb.get_alpha_complex().classify(halfedge->get_dual_simplex()) ==
	     Weighted_alpha_complex_3::REGULAR);

      Halfedge_vertex_pair_stack halfedges;
      halfedges.push(std::make_pair(halfedge, 
				    this->get_vertex_of_face_of_halfedge(ubb, halfedge)));

      while(!halfedges.empty())
	{
	  HDS_halfedge_handle hds_e_1 = halfedges.top().first;
	  AC_vertex_handle v = halfedges.top().second;
	  halfedges.pop();

	  if(hds_e_1->next() != HDS_halfedge_handle())
	    continue;
	
	  HDS_halfedge_handle 
	    hds_e_2 = this->get_next_halfedge_around_face_of_vertex(ubb, hds_e_1, v);
	
	  hds_e_1->set_next(hds_e_2);
	  hds_e_2->set_prev(hds_e_1);

	  //push the next halfedge, if it has no next
	  if(hds_e_2->next() == HDS_halfedge_handle())
	    halfedges.push(std::make_pair(hds_e_2, v));

	  AC_edge edge_1 = hds_e_1->get_dual_simplex();
	  AC_vertex_handle vertex_1 = (edge_1.first->vertex(edge_1.second) != v) ?
	    edge_1.first->vertex(edge_1.second):
	    edge_1.first->vertex(edge_1.third);
	  AC_edge edge_2 = hds_e_2->get_dual_simplex();
	  AC_vertex_handle vertex_2 = (edge_2.first->vertex(edge_2.second) != v) ?
	    edge_2.first->vertex(edge_2.second):
	    edge_2.first->vertex(edge_2.third);

	  //push the opposite of the current halfedge, if it has no next
	  if(hds_e_1->opposite()->next() == HDS_halfedge_handle())
	    halfedges.push(std::make_pair(hds_e_1->opposite(), vertex_1));

	  //push the opposite of the next halfedge, if it has no next
	  if(hds_e_2->opposite()->next() == HDS_halfedge_handle())
	    halfedges.push(std::make_pair(hds_e_2->opposite(), vertex_2));
	}//end stack

    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    link_halfedges_in_connected_component(UnionOfBallsBoundaryDS& ubb,
					  HDS_halfedge_handle halfedge)const
    {
      switch(ubb.get_alpha_complex().classify(halfedge->get_dual_simplex()))
	{
	case Weighted_alpha_complex_3::SINGULAR :
	  {
	    this->link_singular_halfedge(halfedge);
	    break;
	  }
	case Weighted_alpha_complex_3::REGULAR  :
	  {
	    this->link_regular_halfedges(ubb, halfedge);
	    break;
	  }
	default:
	  break;
	}

    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    template<class InputIterator>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    link_halfedges(UnionOfBallsBoundaryDS& ubb, 
		   InputIterator begin, InputIterator end)
    {
      Union_find_engine_for_halfedges ufh;
      this->prepare_union_find_for_halfedges(begin, end, ufh);
      this->run_union_find_for_halfedges(ubb, ufh);

      for(UFH_leader_iterator it = ufh.leaders_begin(); it != ufh.leaders_end(); it++)
	this->link_halfedges_in_connected_component(ubb, (*it)->data());
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    bool
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    is_vertex_reduced_to_one_dual_vertex_filtered(const UnionOfBallsBoundaryDS& ubb, 
						  AC_vertex_handle vertex)const
    {
      try
	{
	  return this->template is_vertex_reduced_to_one_dual_vertex<Geom_traits>(ubb, vertex);
	}
      catch(CGAL::Uncertain_conversion_exception e)
	{
	  return this->template is_vertex_reduced_to_one_dual_vertex<Exact_geom_traits>(ubb, vertex);
	}
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    template<class GeomTraits>
    bool
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    is_vertex_reduced_to_one_dual_vertex(const UnionOfBallsBoundaryDS& ubb, 
					 AC_vertex_handle vertex)const
    {
      typename GeomTraits::Compare_weighted_squared_radius_3 compare;
      CGAL::Sign sign = compare(CGAL::Cartesian_converter<Geom_traits, GeomTraits>()
				(vertex->point()),
				CGAL::NT_converter<typename Geom_traits::FT, typename GeomTraits::FT>()
				(ubb.get_alpha_complex().get_alpha()));
      return  sign == CGAL::ZERO;
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    bool
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    is_singular_halfedge_belonging_to_face(UnionOfBallsBoundaryDS& ubb, 
					   HDS_halfedge_handle halfedge,
					   Union_find_engine_for_cells& ufc,
					   UFC_vertex_handle uf_cell)
    {
      assert(ubb.get_alpha_complex().classify(halfedge->get_dual_simplex()) ==  
	     Weighted_alpha_complex_3::SINGULAR);

      //it belongs to the face if there is one incident EXTERIOR
      //cell that is in the same c.c. than uf_cell.
      Cell_circulator cell = ubb.get_alpha_complex().incident_cells(halfedge->get_dual_simplex());
      Cell_circulator end = cell;
      do
	{
	  if(ubb.get_alpha_complex().classify(cell) == Weighted_alpha_complex_3::EXTERIOR)
	    if(ufc.find_set(cell) == ufc.find_set(uf_cell))
	      return true;
	  cell++;
	}
      while(cell != end);

      return false;
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    bool
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    is_regular_halfedge_of_edge_bounding_facet_belonging_to_face(UnionOfBallsBoundaryDS& ubb, 
								 const AC_facet& facet,
								 Union_find_engine_for_cells& ufc,
								 UFC_vertex_handle uf_cell)
    {
      assert(ubb.get_alpha_complex().classify(facet) == Weighted_alpha_complex_3::REGULAR);

      AC_cell_handle cell = facet.first;
      if(ubb.get_alpha_complex().classify(cell) != Weighted_alpha_complex_3::EXTERIOR)
	cell = cell->neighbor(facet.second);

      return ufc.find_set(cell) == ufc.find_set(uf_cell);

    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    bool
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    is_regular_halfedge_belonging_to_face(UnionOfBallsBoundaryDS& ubb, 
					  HDS_halfedge_handle halfedge,
					  Union_find_engine_for_cells& ufc,
					  UFC_vertex_handle uf_cell)
    {
      assert(ubb.get_alpha_complex().classify(halfedge->get_dual_simplex()) ==  
	     Weighted_alpha_complex_3::REGULAR);

      AC_facet facet_1 = halfedge->vertex()->get_dual_simplex();
      AC_facet facet_2 = halfedge->opposite()->vertex()->get_dual_simplex();
      if(ubb.get_alpha_complex().classify(facet_1) == Weighted_alpha_complex_3::REGULAR)
	return this->is_regular_halfedge_of_edge_bounding_facet_belonging_to_face(ubb, facet_1,
										  ufc, uf_cell);
      else if(ubb.get_alpha_complex().classify(facet_2) == Weighted_alpha_complex_3::REGULAR)
	return this->is_regular_halfedge_of_edge_bounding_facet_belonging_to_face(ubb, facet_2,
										  ufc, uf_cell);
      else
	return ufc.find_set(facet_1.first) == ufc.find_set(uf_cell);
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    bool
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    is_belonging_to_face(UnionOfBallsBoundaryDS& ubb, 
			 HDS_halfedge_handle halfedge,
			 Union_find_engine_for_cells& ufc,
			 UFC_vertex_handle uf_cell)
    {
      bool b = false;
      switch(ubb.get_alpha_complex().classify(halfedge->get_dual_simplex()))
	{
	case Weighted_alpha_complex_3::SINGULAR :
	  b = this->is_singular_halfedge_belonging_to_face(ubb, halfedge, ufc, uf_cell);break;
	case Weighted_alpha_complex_3::REGULAR  :
	  b = this->is_regular_halfedge_belonging_to_face(ubb, halfedge, ufc, uf_cell);break;
	default: assert(false);
	}
      return b;
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    template <class LeaderList>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    build_face_from_regular_vertex(UnionOfBallsBoundaryDS& ubb, 
				   AC_vertex_handle vertex, 
				   Union_find_engine_for_cells& ufc,
				   UFC_vertex_handle uf_cell,
				   LeaderList& leaders,
				   Union_find_engine_for_halfedges& ufh)
    {
      assert(!leaders.empty());

      HDS_face_handle face = ubb.faces_push_back(vertex, 
						 this->is_vertex_reduced_to_one_dual_vertex_filtered(ubb, vertex));
    
      //store the incident cells;
      for(UFC_cc_iterator it = ufc.independent_set_begin(uf_cell);
	  it != ufc.independent_set_end(uf_cell); it++)
	face->add_incident_cell((*it)->data(), ubb.get_alpha_complex());

      //For each leader in halfedge leaders, we have to know if the
      //corresponding CCB is around this face.
      bool at_least_one_CCB = false;
      typename LeaderList::iterator it = leaders.begin();
      typename LeaderList::iterator end = leaders.end();
      while(it != end)
	//check that leader belongs to this face.
	if(this->is_belonging_to_face(ubb, (*it)->data(), ufc, uf_cell))
	  {
	    HDS_halfedge_handle halfedge = (*it)->data();
	    HDS_halfedge_handle halfedge_end = halfedge;
	    do
	      {
		halfedge->set_face(face);
		halfedge = halfedge->next();
	      }
	    while(halfedge != halfedge_end);
	  
	    if(face->halfedge() == HDS_halfedge_handle())
	      face->set_halfedge(halfedge);
	    else
	      ubb.insert_hole(face, halfedge);

	    at_least_one_CCB = true;
	    it = leaders.erase(it);
	  }
	else
	  it++;
    
      assert(at_least_one_CCB);
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    build_face_from_singular_vertex(UnionOfBallsBoundaryDS& ubb, AC_vertex_handle vertex)
    {
      assert(ubb.get_alpha_complex().classify(vertex) == Weighted_alpha_complex_3::SINGULAR);

      HDS_face_handle 
	face = ubb.faces_push_back(vertex, 
				   this->is_vertex_reduced_to_one_dual_vertex_filtered(ubb, vertex));

      //store the incident cells
      std::vector<AC_cell_handle> cells;
      ubb.get_alpha_complex().incident_cells(vertex, std::back_inserter(cells));
      for(unsigned i = 0; i < cells.size(); i++)
	face->add_incident_cell(cells[i], ubb.get_alpha_complex());
    }
    
    template<class UnionOfBallsBoundaryDS, class ExactNT>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    build_faces_from_regular_vertex(UnionOfBallsBoundaryDS& ubb, AC_vertex_handle vertex)
    {
      assert(ubb.get_alpha_complex().classify(vertex) == Weighted_alpha_complex_3::REGULAR);

      //create one face per c.c of exterior cells.
      Union_find_engine_for_cells ufc;
      this->prepare_union_find_for_cells(ubb, vertex, ufc);
      this->run_union_find_for_cells(ubb, vertex, ufc);
 
      //create one c.c of halfedges per CCB.
      Union_find_engine_for_halfedges ufh;
      this->prepare_union_find_for_halfedges(ubb, vertex, ufh);
      this->run_union_find_for_halfedges(ubb, ufh);
      std::list<UFH_vertex_handle> leaders(ufh.leaders_begin(), ufh.leaders_end());
      for(UFC_leader_iterator it = ufc.leaders_begin(); it != ufc.leaders_end(); it++)
	this->build_face_from_regular_vertex(ubb, vertex, ufc, *it, leaders, ufh);

      //there are at least 1 c.c. of halfedges per c.c. of cells:
      assert(ufh.get_number_of_independent_sets() >= ufc.get_number_of_independent_sets());
      //all CCB were attributed
      assert(leaders.empty());
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    build_faces_from_vertex(UnionOfBallsBoundaryDS& ubb, AC_vertex_handle vertex)
    {
      switch(ubb.get_alpha_complex().classify(vertex))
	{
	case Weighted_alpha_complex_3::SINGULAR : 
	  {
	    this->build_face_from_singular_vertex(ubb, vertex);
	    break;
	  }
	case Weighted_alpha_complex_3::REGULAR  : 
	  {
	    this->build_faces_from_regular_vertex(ubb, vertex);
	    break;
	  }
	default:
	  break;
	}
    }
    
    template<class UnionOfBallsBoundaryDS, class ExactNT>
    template<class InputIterator>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    build_faces(UnionOfBallsBoundaryDS& ubb,InputIterator begin, InputIterator end)
    {
      for(InputIterator it = begin; it != end; it++)
	build_faces_from_vertex(ubb, it);
    }
    
    template<class UnionOfBallsBoundaryDS, class ExactNT>
    template<class InputIterator>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    fill_connected_component_of_faces(UnionOfBallsBoundaryDS& ubb,
				      InputIterator begin, InputIterator end)const
    {
      ubb.insert_new_connected_component();
      for(InputIterator it = begin; it != end; it++)
	ubb.push_back_face_in_connected_component((*it)->data());
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    template<class InputIterator>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    link_faces(UnionOfBallsBoundaryDS& ubb,
	       InputIterator begin, InputIterator end)const
    {
      Union_find_engine_for_faces uff;
      this->prepare_union_find_for_faces(begin, end, uff);
      this->run_union_find_for_faces(ubb.halfedges_begin(), ubb.halfedges_end(), uff);
      for(UFF_leader_iterator it = uff.leaders_begin(); it != uff.leaders_end(); it++)
	this->fill_connected_component_of_faces(ubb,
						uff.independent_set_begin(*it),
						uff.independent_set_end(*it));
    }

    template<class UnionOfBallsBoundaryDS, class ExactNT>
    template <class InputIterator>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    store_exterior_connected_components_of_faces(UnionOfBallsBoundaryDS& ubb,
						 InputIterator begin, InputIterator end)
    {
      UFC_vertex_handle infinite_cell;
      Union_find_engine_for_cells ufc;
      this->prepare_union_find_for_cells(ubb,
					 ubb.get_alpha_complex().all_cells_begin(), 
					 ubb.get_alpha_complex().all_cells_end(), 
					 infinite_cell, ufc);
      this->run_union_find_for_cells(ubb,
				     ubb.get_alpha_complex().finite_facets_begin(), 
				     ubb.get_alpha_complex().finite_facets_end(),
				     ufc);
      unsigned i = 0;
      for(InputIterator it = begin; it != end; it++, i++)
	{
	  assert(ubb.get_alpha_complex().classify(*(*(*it).begin())->incident_cells_begin()) == Weighted_alpha_complex_3::EXTERIOR);
	  if(ufc.find_set(infinite_cell) == ufc.find_set(*(*(*it).begin())->incident_cells_begin()))
	    {
	      ubb.push_back_exterior_connected_component(i);
	    }
	  else
	    {
	      ubb.push_back_interior_connected_component(i);
	      //Find if the interior connected component is in the
	      //same cc as an already added interior connected
	      //component. Yes means same cavity, No means a new
	      //cavity.
	      bool found_cavity = false;
	      unsigned j = 0;
	      for(InputIterator jt = begin; jt != it && !found_cavity; jt++, j++)
		{
		  if(ufc.find_set(*(*(*it).begin())->incident_cells_begin()) == ufc.find_set(*(*(*jt).begin())->incident_cells_begin()))
		    {
		      found_cavity = true;
		      ubb.add_interior_connected_component_to_cavity(i, j);
		      for(typename Union_find_engine_for_cells::Independent_set_iterator
			    kt = ufc.independent_set_begin(ufc.find_set(*(*(*it).begin())->incident_cells_begin()));
			  kt != ufc.independent_set_end(ufc.find_set(*(*(*it).begin())->incident_cells_begin()));
			  kt++)
			ubb.add_cell_to_cavity_of_ith_cc_of_faces((*kt)->data(), i);
		    }
		}
	      if(!found_cavity)
		{
		  ubb.add_new_cavity(i);
		  for(typename Union_find_engine_for_cells::Independent_set_iterator
			kt = ufc.independent_set_begin(ufc.find_set(*(*(*it).begin())->incident_cells_begin()));
		      kt != ufc.independent_set_end(ufc.find_set(*(*(*it).begin())->incident_cells_begin()));
		      kt++)
		    ubb.add_cell_to_cavity_of_ith_cc_of_faces((*kt)->data(), i);
		}
	      
	    }

	  
	 
	}
    }
  
    template<class UnionOfBallsBoundaryDS, class ExactNT>
    void
    T_Union_of_balls_boundary_3_builder<UnionOfBallsBoundaryDS, ExactNT>::
    build(UnionOfBallsBoundaryDS& ubb, unsigned dim)
    {
      assert(ubb.get_alpha_complex().dimension() == 3);


      //there is at most :
      // vertices: 2 per regular facet + 1 per singular facet
      // halfedges: at most six per vertex + 2 per singular edges
      // faces: at most one per halfedge + number of singular vertices
      ubb.reserve(2*ubb.get_alpha_complex().number_of_finite_facets(),
		  (dim < 1)?0:12*ubb.get_alpha_complex().number_of_finite_facets(),
		  (dim < 2)?0:12*ubb.get_alpha_complex().number_of_finite_facets());
      
      //build the vertices
      this->build_vertices(ubb,
			   ubb.get_alpha_complex().finite_facets_begin(),
			   ubb.get_alpha_complex().finite_facets_end());

      if(dim >= 1)
	{
	  //build the halfedges
	  this->build_halfedges(ubb,
				ubb.get_alpha_complex().finite_edges_begin(),
				ubb.get_alpha_complex().finite_edges_end());

	  //link the halfedges
	  this->link_halfedges(ubb,
			       ubb.halfedges_begin(),
			       ubb.halfedges_end());
	}

      //build the faces and link to the halfedges
      if(dim >= 2)
	{
	  this->build_faces(ubb,
			    ubb.get_alpha_complex().finite_vertices_begin(),
			    ubb.get_alpha_complex().finite_vertices_end());  

	  //link the faces connected by halfedges
	  this->link_faces(ubb,
			   ubb.faces_begin(),

			   ubb.faces_end());

	  //find and store the cc of faces that are exterior, and link
	  //the interior ccs bounding the same cavity
	  this->store_exterior_connected_components_of_faces(ubb,
							     ubb.connected_components_of_faces_begin(),
							     ubb.connected_components_of_faces_end());
	 
	}

    }

  }//end namespace GT

}//end namespace SBL

#endif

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
// Contact       : sbl-contact@inria.fr
//                
#ifndef _UNION_OF_BALLS_BOUNDARY_PATCH_SHELLING_3_HPP_
#define _UNION_OF_BALLS_BOUNDARY_PATCH_SHELLING_3_HPP_

/** \file Union_of_balls_boundary_patch_shelling_3.hpp
   \brief Shelling diagram of a patch on the boundary of the union of 3D balls.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 3\n
 
   <b>Dependency list</b> :
 
   <b>External Dependency list</b> :
*/

#ifndef _SBL_CADS_CELL_COMPLEX_SHELLING_DIAGRAM_HPP_
#include <SBL/CADS/Cell_complex_shelling_diagram.hpp>
#endif


namespace SBL
{

  namespace GT
  {

    //List of classes
    template <class UnionOfBallsBoundary3, class IsInPatch>
    class T_Union_of_balls_boundary_patch_shelling_3;


    
    /**
       \sbl_add_package_main_class{Union_of_balls_boundary_patch_shelling_3, T_Union_of_balls_boundary_patch_shelling_3,
       Shelling diagram of a patch on the boundary of the union of 3D balls,

       \details  Shelling diagram of a patch on the boundary of the union of 3D balls.

       \tparam UnionOfBallsBoundary3 Representation of the boundary of a union of 3D balls.

       \tparam IsInPatch Simple predicate checking that a face or a halfedge of the boundary is in a patch.
     }
    */
    template <class UnionOfBallsBoundary3, class IsInPatch> 
    class T_Union_of_balls_boundary_patch_shelling_3
    {

      //Types

    public:

      typedef T_Union_of_balls_boundary_patch_shelling_3
      <UnionOfBallsBoundary3, IsInPatch>                                 Self;

      typedef typename UnionOfBallsBoundary3::Face_handle                Face_handle;

      class Face_complex_traits;

      //! Shelling forest of the faces (i.e. spherical caps) of the spheres involved in a patch (see \sbl_ref_package{Cell_complex_shelling_diagram}).
      typedef SBL::CADS::T_Cell_complex_shelling_diagram
      <typename Face_complex_traits::Cell_handle>                        Face_shelling_forest;

      typedef typename GT::template T_Triangulation_extension_3<typename UnionOfBallsBoundary3::Weighted_alpha_complex_3>::Vertex_handle_with_order Ball_representation;

      //! Shelling forest of the vertices of the alpha-complex involved in a patch (see \sbl_ref_package{Cell_complex_shelling_diagram}).
      typedef SBL::CADS::T_Cell_complex_shelling_diagram
      <Ball_representation>                                              Ball_shelling_forest;

    private:

      typedef typename UnionOfBallsBoundary3::Halfedge_handle            Halfedge_handle;

      typedef SBL::CADS::T_Union_find_contains_with_map<Face_handle>     Union_find_faces;

      typedef SBL::CADS::T_Union_find_contains_with_map<Halfedge_handle> Union_find_halfedges;

      class Is_less_vertex;

      typedef std::map<typename Union_find_faces::Vertex*, 
		       typename Union_find_halfedges::Vertex*, 
		       Is_less_vertex>                                   Face_to_halfedge_map;

      typedef std::multimap<Ball_representation, 
			    typename Ball_shelling_forest::Shell>        Balls_to_shell_map;

      //! @}
      //! \name Functors      
      //! @{

    public:

      inline void operator()(UnionOfBallsBoundary3& boundary, Face_shelling_forest& shelling, 
			     bool no_boundary_shell = false,
			     const IsInPatch& is_in_patch = IsInPatch())const;

      inline void operator()(Face_shelling_forest& face_shelling, 
			     Ball_shelling_forest& ball_shelling,
			     bool is_tree = false, 
			     unsigned treshold_remove_shells = 0)const;

      inline void operator()(UnionOfBallsBoundary3& boundary, Ball_shelling_forest& ball_shelling, 
			     bool no_boundary_shell = false,
			     bool is_tree = false, 
			     unsigned treshold_remove_shells = 0,
			     const IsInPatch& is_in_patch = IsInPatch())const;

      //! \name Internal methods
      //! @{

    private:

      inline void compute_CCB_of_patches(UnionOfBallsBoundary3& boundary, 
					 Union_find_halfedges& uf_halfedges, 
					 const IsInPatch& is_in_patch)const;

      inline void compute_CC_of_patches(UnionOfBallsBoundary3& boundary, 
					Union_find_faces& uf_faces, 
					const IsInPatch& is_in_patch)const;

      template <class OutputIterator>
      inline OutputIterator mark_largest_CCB_per_CC(Union_find_halfedges& uf_halfedges, Union_find_faces& uf_faces,
						    const IsInPatch& is_in_patch,
						    OutputIterator out)const;

      inline typename Face_shelling_forest::Shell get_root_of_largest_CC_of_shelling_forest(Face_shelling_forest& shelling)const;

      //! @}
    
    };//end class T_Union_of_balls_boundary_patch_shelling_3

    //Implementation

    template <class UnionOfBallsBoundary3, class IsInPatch>
    class T_Union_of_balls_boundary_patch_shelling_3<UnionOfBallsBoundary3, IsInPatch>::
      Face_complex_traits
    {
 
      //Types
    
    public:

      //! The cell complex as the same structure as the boundary.
      typedef UnionOfBallsBoundary3                                Cell_complex;

      //! Wrapper for the faces of the boundary in the cell complex shelling diagram.
      class Cell_handle
      {

      private:

	typename UnionOfBallsBoundary3::Face_handle m_face;

      public:

	inline Cell_handle(typename UnionOfBallsBoundary3::Face_handle face)
	  : m_face(face)
	{
	}

	inline typename UnionOfBallsBoundary3::Face_handle operator*(void)
	{
	  return this->m_face;
	}

	inline const typename UnionOfBallsBoundary3::Face_handle operator*(void)const
	{
	  return this->m_face;
	}

	friend inline bool operator<(const Cell_handle& c1, const Cell_handle& c2)
	{
	  return c1.m_face < c2.m_face;
	}

	friend class access;

	template <class Archive>
	inline void serialize(Archive& ar, const BOOST_PFTO unsigned int version)
	{
	  ar & boost::serialization::make_nvp("face_representation", *this->m_face->get_dual_simplex());
	}

      };//end class Cell_handle

      //! Boundary of a cell, that is a pair of adjacent faces.
      typedef typename std::pair<Cell_handle, Cell_handle>         Cell_boundary;

      //! Predicate checking that a cell or the boundary of a cell is at an interface, i.e in a binding patch.
      class Is_in_cell_complex
      {

      private:

	const IsInPatch* m_is_in_patch;

      public:

	inline Is_in_cell_complex(const IsInPatch* is_in_patch = NULL)
	  : m_is_in_patch(is_in_patch)
	{
	}

      public:

	inline bool operator()(const Cell_handle cell)const 
	{
	  return (*this->m_is_in_patch)(*cell);
	} 
	inline bool operator()(const Cell_boundary& cell)const 
	{
	  return (*this->m_is_in_patch)(*cell.first) && (*this->m_is_in_patch)(*cell.second);
	} 
      };//end class Is_in_cell_complex

      //! Functor casting a face of the boundary to a cell of the cell complex.
      class Get_cell_from_face
      {

      public:

	typedef Cell_handle result_type;
	inline result_type operator()(typename Cell_complex::Face& f)const {return Cell_complex::face_handle(&f);} 
      };

      //! Functor casting a halfedge of the boundary to a cell's boundary of the cell complex.
      class Get_cell_boundary_from_halfedge
      {

      public:

	typedef Cell_boundary result_type;
	inline result_type operator()(typename Cell_complex::Halfedge& h)const {return std::make_pair(h.face(), h.opposite()->face());} 
      };

      //! Base iterator over all the faces of the boundary cast into cells of the cell complex.
      typedef boost::transform_iterator<Get_cell_from_face,
					typename Cell_complex::Face_iterator>     Cells_iterator_base;

      //! Iterator over all the cells of the cell complex.
      typedef boost::filter_iterator<Is_in_cell_complex, 
				     Cells_iterator_base>                     Cells_iterator;

      //! Base iterator over all the halfedges of the boundary cast into cells' boundaries of the cell complex.
      typedef boost::transform_iterator<Get_cell_boundary_from_halfedge,
					typename Cell_complex::Halfedge_iterator> Cell_boundaries_iterator_base;

      //! Iterator over all the cells' boundaries of the cell complex.
      typedef boost::filter_iterator<Is_in_cell_complex, Cell_boundaries_iterator_base>  Cell_boundaries_iterator;
    
      //! Attributes
      //! @{
    
    private:

      const IsInPatch*       m_is_in_patch;

      std::set<Cell_handle>* m_boundary_faces;

      //! @}
      //! \name Constructors
      //! @{
    
    public:

      inline Face_complex_traits(void)
	: m_is_in_patch(NULL), 
	  m_boundary_faces(NULL)
      {
	assert(false);
      }

      inline Face_complex_traits(const IsInPatch& is_in_patch)
	: m_is_in_patch(&is_in_patch), 
	  m_boundary_faces(NULL)
      {
      }
      
      
      inline Face_complex_traits(const IsInPatch& is_in_patch, std::set<Cell_handle>& boundary_faces)
	: m_is_in_patch(&is_in_patch), 
	  m_boundary_faces(&boundary_faces)
      {
      }

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      //! Check that a cell is at the boundary of the cell complex, i.e of the binding patch..
      inline bool is_at_boundary(Cell_complex& complex, Cell_handle cell)const
      {
	if(this->m_boundary_faces != NULL)
	  {
	    return this->m_boundary_faces->find(cell) != this->m_boundary_faces->end();
	  }

	typename Cell_complex::Halfedge_handle begin = (*cell)->halfedge();
	typename Cell_complex::Halfedge_handle h = begin;
	if(!(*this->m_is_in_patch)(*cell))
	  {
	    return false;
	  }
	
	if((*cell)->is_full_sphere())
	  {
	    return true;
	  }
	
	do
	  {
	    if(!(*this->m_is_in_patch)(h->opposite()->face()))
	      {
		return true;
	      }
	    h = h->next();
	  }
	while(h != begin);
	
	return false;
      }
      
      //! Starts the set of cells of the cell complex.
      inline Cells_iterator cells_begin(Cell_complex& complex)const
      {
	return Cells_iterator(Is_in_cell_complex(this->m_is_in_patch),
			      Cells_iterator_base(complex.faces_begin(), Get_cell_from_face()),
			      Cells_iterator_base(complex.faces_end(), Get_cell_from_face()));
      }

      //! Ends the set of cells of the cell complex.
      inline Cells_iterator cells_end(Cell_complex& complex)const
      {
	return Cells_iterator(Is_in_cell_complex(this->m_is_in_patch),
			      Cells_iterator_base(complex.faces_end(), Get_cell_from_face()),
			      Cells_iterator_base(complex.faces_end(), Get_cell_from_face()));
      }

      //! Starts the set of cells' boundaries of the cell complex.
      inline Cell_boundaries_iterator cell_boundaries_begin(Cell_complex& complex)const
      {
	return Cell_boundaries_iterator(Is_in_cell_complex(this->m_is_in_patch),
					Cell_boundaries_iterator_base(complex.halfedges_begin(), Get_cell_boundary_from_halfedge()),
					Cell_boundaries_iterator_base(complex.halfedges_end(), Get_cell_boundary_from_halfedge()));
      }

      //! Ends the set of cells' boundaries of the cell complex.
      inline Cell_boundaries_iterator cell_boundaries_end(Cell_complex& complex)const
      {
	return Cell_boundaries_iterator(Is_in_cell_complex(this->m_is_in_patch),
					Cell_boundaries_iterator_base(complex.halfedges_end(), Get_cell_boundary_from_halfedge()),
					Cell_boundaries_iterator_base(complex.halfedges_end(), Get_cell_boundary_from_halfedge()));
      }

      //! @}

    };//end class Face_complex_traits

    template <class UnionOfBallsBoundary3, class IsInPatch>
    class
    T_Union_of_balls_boundary_patch_shelling_3<UnionOfBallsBoundary3, IsInPatch>::
    Is_less_vertex
    {
    
    public:
    
      template <class Vertex>
      inline bool operator()(Vertex u, Vertex v)const
      {
	return *u < *v;
      }
    };//end class Is_less_vertex


    template <class UnionOfBallsBoundary3, class IsInPatch>
    void
    T_Union_of_balls_boundary_patch_shelling_3<UnionOfBallsBoundary3, IsInPatch>::
    operator()(UnionOfBallsBoundary3& boundary, Face_shelling_forest& shelling,
	       bool no_boundary_shell,
	       const IsInPatch& is_in_patch)const
    {
      Union_find_halfedges uf_halfedges;
      this->compute_CCB_of_patches(boundary, uf_halfedges, is_in_patch);

      Union_find_faces uf_faces;
      this->compute_CC_of_patches(boundary, uf_faces, is_in_patch);

      std::set<typename Face_complex_traits::Cell_handle> boundary_faces;
      this->mark_largest_CCB_per_CC(uf_halfedges, uf_faces, is_in_patch, 
				    std::inserter(boundary_faces, boundary_faces.begin()));

      Face_complex_traits traits(is_in_patch, boundary_faces);
      shelling.build(boundary, no_boundary_shell, traits);
    }

    template <class UnionOfBallsBoundary3, class IsInPatch>
    void
    T_Union_of_balls_boundary_patch_shelling_3<UnionOfBallsBoundary3, IsInPatch>::
    operator()(Face_shelling_forest& face_shelling, Ball_shelling_forest& ball_shelling,
	       bool is_tree, unsigned treshold_remove_shells)const
    {
      if(face_shelling.get_maximal_shelling_order() < 1)
	return;

      //copy the forest structure from s (largest c.c. of face shelling)
      //into the ball shelling forest.
      typename Face_shelling_forest::Shell s = this->get_root_of_largest_CC_of_shelling_forest(face_shelling);
      if(!is_tree)
	ball_shelling.copy(face_shelling);
      else
	ball_shelling.copy(face_shelling, s);
	
      //create a map between the shells
      std::map<typename Face_shelling_forest::Shell, typename Ball_shelling_forest::Shell> face_to_ball_shell_map;
      typename Face_shelling_forest::Shells_iterator face_it = face_shelling.shells_begin();
      typename Ball_shelling_forest::Shells_iterator ball_it = ball_shelling.shells_begin();
      for(; face_it != face_shelling.shells_end() && ball_it != ball_shelling.shells_end(); face_it++)
	if(!is_tree || face_shelling.is_over_shell_of(s, *face_it))
	  {
	    face_to_ball_shell_map.insert(std::make_pair(*face_it, *ball_it));
	    ball_it++;
	  }
    
      //associate the shells that may contains a ball in the ball shelling
      Balls_to_shell_map  balls_to_shell;
      for(typename Face_shelling_forest::Shells_of_same_order_iterator 
	    it = face_shelling.shells_of_same_order_begin(1); it != face_shelling.shells_of_same_order_end(1); it++)
	{
	  //avoid shells that are two small
	  if(treshold_remove_shells > face_shelling.get_number_of_cells_under_shell(*it))
	    continue;
	
	  std::set<typename Face_shelling_forest::Shell> shells;
	  shells.insert(*it);
	  std::stack<typename Face_shelling_forest::Shell> remaining_shells;
	  remaining_shells.push(*it);
	  while(!remaining_shells.empty())
	    {
	      typename Face_shelling_forest::Shell t = remaining_shells.top();
	      remaining_shells.pop();

	      if(is_tree && !face_shelling.is_over_shell_of(s, t))
		continue;

	      assert(face_to_ball_shell_map.find(t) != face_to_ball_shell_map.end());
	      typename Ball_shelling_forest::Shell ball_shell = face_to_ball_shell_map[t];
	      for(typename Face_shelling_forest::Cells_of_shell_iterator
		    jt = face_shelling.cells_begin(t); jt != face_shelling.cells_end(t); jt++)
		balls_to_shell.insert(std::make_pair((**jt)->get_dual_simplex(), ball_shell));

	      for(typename Face_shelling_forest::Next_shells_iterator
		    jt = face_shelling.next_shells_begin(t); jt != face_shelling.next_shells_end(t); jt++)
		remaining_shells.push(*jt);
	    }
	}
      
      //compute the set of mandatory shells, i.e the shells having at
      //least one particle that cannot be found in any other shell
      std::set<typename Ball_shelling_forest::Shell> mandatory_shells;
      unsigned nb_balls = 0;
      for(typename Balls_to_shell_map::const_iterator it = balls_to_shell.begin(); it != balls_to_shell.end(); 
	  it = balls_to_shell.upper_bound(it->first))
	{
	  nb_balls++;
	  typename Balls_to_shell_map::const_iterator next = it;
	  next++;
	  if(next == balls_to_shell.end() || !(*next->first == *it->first))
	    mandatory_shells.insert(it->second);
	}

      //remove from the map the shells that are not mandatory               
      Balls_to_shell_map  removed_balls_to_shell;

      //In clang C++ standard and c++11, erase works with const iterators, but not in gcc without c++11
#ifdef __clang__
#if __clang__ == 1
      typename Balls_to_shell_map::const_iterator it = balls_to_shell.begin();
#else
      typename Balls_to_shell_map::iterator it = balls_to_shell.begin();
#endif
#else
      typename Balls_to_shell_map::iterator it = balls_to_shell.begin();
#endif
      while(it != balls_to_shell.end())
	{
#ifdef __clang__
#if __clang__ == 1
	  typename Balls_to_shell_map::const_iterator next = it;
#else
	  typename Balls_to_shell_map::iterator next = it;
#endif
#else
	  typename Balls_to_shell_map::iterator next = it;
#endif
	  next++;
	  if(mandatory_shells.find(it->second) == mandatory_shells.end())
	    {
	      removed_balls_to_shell.insert(std::make_pair(it->first, it->second));
	      balls_to_shell.erase(it);
	    }
	  it = next;
	}

      //add balls to the associated shell having the lowest shelling order
      unsigned nb_epured_balls = 0;
      for(typename Balls_to_shell_map::const_iterator it = balls_to_shell.begin(); it != balls_to_shell.end(); 
	  it = balls_to_shell.upper_bound(it->first))
	{
	  nb_epured_balls++;
	  typename Ball_shelling_forest::Shell shell = it->second;
	  typename Balls_to_shell_map::const_iterator end = balls_to_shell.upper_bound(it->first);
	  for(typename Balls_to_shell_map::const_iterator jt = it; jt != end; jt++)
	    if(jt->second != it->second)
	      if(ball_shelling.get_shelling_order_of_shell(it->second) > ball_shelling.get_shelling_order_of_shell(jt->second))
		shell = jt->second;
      
	  ball_shelling.add_cell_to_shell(it->first, shell);
	}

      //if balls were unfortunately remove from not mandatory shells, we reinsert them
      if(nb_balls != nb_epured_balls)
	for(typename Balls_to_shell_map::const_iterator it = removed_balls_to_shell.begin(); it != removed_balls_to_shell.end(); 
	    it = removed_balls_to_shell.upper_bound(it->first))
	  if(!ball_shelling.get_shell_of_cell(it->first).second)
	    {
	      typename Ball_shelling_forest::Shell shell = it->second;
	      typename Balls_to_shell_map::const_iterator end = removed_balls_to_shell.upper_bound(it->first);
	      bool found = (mandatory_shells.find(shell) != mandatory_shells.end());
	      for(typename Balls_to_shell_map::const_iterator jt = it; !found && jt != end; jt++)
		if(mandatory_shells.find(jt->second) != mandatory_shells.end())
		  {
		    shell = jt->second;
		    found = true;
		  }
		else if(ball_shelling.get_shelling_order_of_shell(it->second) > ball_shelling.get_shelling_order_of_shell(jt->second))
		  shell = jt->second;
      
	      ball_shelling.add_cell_to_shell(it->first, shell);
	      if(found)
		mandatory_shells.insert(shell);
	    }

      //Remove the empty remaining shells.
      ball_shelling.remove_empty_shells();

      //Reorder the shells.
      for(typename Ball_shelling_forest::Shells_iterator
	    it = ball_shelling.shells_begin();  it != ball_shelling.shells_end(); it++)
	ball_shelling.reorder_next_shells(*it);
    }

    template <class UnionOfBallsBoundary3, class IsInPatch>
    void
    T_Union_of_balls_boundary_patch_shelling_3<UnionOfBallsBoundary3, IsInPatch>::
    operator()(UnionOfBallsBoundary3& boundary, Ball_shelling_forest& ball_shelling, 
	       bool no_boundary_shell, bool is_tree, unsigned treshold_remove_shells,
	       const IsInPatch& is_in_patch)const
    {
      Face_shelling_forest face_shelling;
      (*this)(boundary, face_shelling, no_boundary_shell, is_in_patch);
      (*this)(face_shelling, ball_shelling, is_tree, treshold_remove_shells);
    }

    template <class UnionOfBallsBoundary3, class IsInPatch>
    void
    T_Union_of_balls_boundary_patch_shelling_3<UnionOfBallsBoundary3, IsInPatch>::
    compute_CCB_of_patches(UnionOfBallsBoundary3& boundary, Union_find_halfedges& uf_halfedges, const IsInPatch& is_in_patch)const
    {
      //find all halfedges bounding the patches
      for(typename UnionOfBallsBoundary3::Face_iterator it = boundary.faces_begin(); 
	  it != boundary.faces_end(); it++)
	if(is_in_patch(it) && !it->is_full_sphere())
	  {
	    Halfedge_handle h = it->halfedge();
	    do
	      {
		if(!is_in_patch(h->opposite()->face()))
		  uf_halfedges.make_set(h);
		h = h->next();
	      }
	    while(h != it->halfedge());
	
	    for(typename UnionOfBallsBoundary3::Hole_leader_iterator
		  jt = boundary.holes_begin(it); jt != boundary.holes_end(it); jt++)
	      {
		Halfedge_handle g = *jt;
		do
		  {
		    if(!is_in_patch(g->opposite()->face()))
		      uf_halfedges.make_set(g);
		    g = g->next();
		  }
		while(g != *jt);
	      }
	  }
      
      //connect them.
      for(unsigned i = 0; i < uf_halfedges.get_number_of_vertices(); i++)
	{
	  Halfedge_handle h = uf_halfedges[i]->data()->next();
	  typename Union_find_halfedges::Vertex* vh = uf_halfedges.find_vertex(h);
	  if(!is_in_patch(h->opposite()->face()))
	    uf_halfedges.union_sets(uf_halfedges[i], vh);
	  else
	    {
	      assert(is_in_patch(h->opposite()->next()->face()));
	      assert(!is_in_patch(h->opposite()->next()->opposite()->face()));
	      uf_halfedges.union_sets(uf_halfedges[i], uf_halfedges.find_vertex(h->opposite()->next()));
	    }
	
	  h = uf_halfedges[i]->data()->prev();
	  vh = uf_halfedges.find_vertex(h);
	  if(!is_in_patch(h->opposite()->face()))
	    uf_halfedges.union_sets(uf_halfedges[i],  vh);
	  else
	    {
	      assert(is_in_patch(h->opposite()->prev()->face()));
	      assert(!is_in_patch(h->opposite()->prev()->opposite()->face()));
	      uf_halfedges.union_sets(uf_halfedges[i],   uf_halfedges.find_vertex(h->opposite()->prev()));
	    }

	}
    }

    template <class UnionOfBallsBoundary3, class IsInPatch>
    void
    T_Union_of_balls_boundary_patch_shelling_3<UnionOfBallsBoundary3, IsInPatch>::
    compute_CC_of_patches(UnionOfBallsBoundary3& boundary, Union_find_faces& uf_faces, const IsInPatch& is_in_patch)const
    {
      //find all the faces of the patches
      for(typename UnionOfBallsBoundary3::Face_iterator it = boundary.faces_begin(); 
	  it != boundary.faces_end(); it++)
	if(is_in_patch(it))
	  uf_faces.make_set(it);

      //connect them by halfedges
      for(typename UnionOfBallsBoundary3::Halfedge_iterator it = boundary.halfedges_begin();
	  it != boundary.halfedges_end(); it++)
	if(is_in_patch(it->face()) && is_in_patch(it->opposite()->face()))
	  uf_faces.union_sets(it->face(), it->opposite()->face());

      //connect them by balls (two faces of the same ball will be in the same CC ??)
      for(typename UnionOfBallsBoundary3::Face_iterator it = boundary.faces_begin(); it != boundary.faces_end(); it++)
	for(typename UnionOfBallsBoundary3::Face_iterator jt = it; jt != boundary.faces_end(); jt++)
	  if(it != jt && *it->get_dual_simplex() == *jt->get_dual_simplex())
	    uf_faces.union_sets(it, jt);

    }
    template <class UnionOfBallsBoundary3, class IsInPatch>
    template <class OutputIterator>
    OutputIterator
    T_Union_of_balls_boundary_patch_shelling_3<UnionOfBallsBoundary3, IsInPatch>::
    mark_largest_CCB_per_CC(Union_find_halfedges& uf_halfedges, Union_find_faces& uf_faces,
			    const IsInPatch& is_in_patch, OutputIterator out)const
    {
      Face_to_halfedge_map CC_to_largest_CCB;

      for(typename Union_find_halfedges::Leaders_iterator
	    it = uf_halfedges.leaders_begin(); it != uf_halfedges.leaders_end(); it++)
	{
	  Face_handle f = (*it)->data()->face();
	  assert(is_in_patch(f));
	  typename Union_find_faces::Vertex* vf = uf_faces.find_set(f);

	  typename Face_to_halfedge_map::iterator find = CC_to_largest_CCB.find(vf);
	  if(find == CC_to_largest_CCB.end())
	    CC_to_largest_CCB.insert(std::make_pair(vf, (*it)));
	  else
	    if(uf_halfedges.get_size_of_independent_set(find->second) < uf_halfedges.get_size_of_independent_set(*it))
	      find->second = *it;
	}

      //add boundary of holes to boundary of patches sharing a common sphere
      for(unsigned i = 0; i < uf_halfedges.get_number_of_vertices(); i++)
	for(unsigned j = i+1; j < uf_halfedges.get_number_of_vertices(); j++)
	  if(*uf_halfedges[i]->data()->face()->get_dual_simplex() == *uf_halfedges[j]->data()->face()->get_dual_simplex())
	    uf_halfedges.union_sets(uf_halfedges[i], uf_halfedges[j]);

      //mark on boundary the corresponding faces
      for(typename Face_to_halfedge_map::iterator
	    it = CC_to_largest_CCB.begin(); it != CC_to_largest_CCB.end(); it++)
	for(typename Union_find_halfedges::Independent_set_iterator
	      jt = uf_halfedges.independent_set_begin(uf_halfedges.find_set(it->second)); 
	    jt != uf_halfedges.independent_set_end(uf_halfedges.find_set(it->second)); jt++)
	  {
	    *out = (*jt)->data()->face();
	    out++;
	  }

      //case of isolated balls, i.e faces without any bounding halfedge
      for(typename Union_find_faces::Leaders_iterator
	    it = uf_faces.leaders_begin(); it != uf_faces.leaders_end(); it++)
	if((*it)->data()->is_full_sphere())
	  {
	    assert(uf_faces.get_size_of_independent_set(*it) == 1);
	    *out = (*it)->data();
	    out++;
	  }

      return out;

    }


    template <class UnionOfBallsBoundary3, class IsInPatch>
    typename T_Union_of_balls_boundary_patch_shelling_3<UnionOfBallsBoundary3, IsInPatch>::Face_shelling_forest::Shell 
    T_Union_of_balls_boundary_patch_shelling_3<UnionOfBallsBoundary3, IsInPatch>::
    get_root_of_largest_CC_of_shelling_forest(Face_shelling_forest& shelling)const
    {
      typename Face_shelling_forest::Shell max_s;
      int max_n = -1;
      
      for(typename Face_shelling_forest::Shells_of_same_order_iterator 
	    it = shelling.shells_of_same_order_begin(1); it != shelling.shells_of_same_order_end(1); it++)
	{
	  int n = 0;
	  std::stack<typename Face_shelling_forest::Shell> shells;
	  shells.push(*it);
	  while(!shells.empty())
	    {
	      typename Face_shelling_forest::Shell v = shells.top();
	      shells.pop();
	      n += shelling.get_number_of_cells_in_shell(v);
	      for(typename Face_shelling_forest::Next_shells_iterator 
		    jt = shelling.next_shells_begin(v); jt != shelling.next_shells_end(v); jt++)
		shells.push(*jt);
	    }
	  if(n > max_n)
	    {
	      max_n = n;
	      max_s = *it;
	    }
	}
      assert(max_n > 0);
      return max_s;
    }


  }//end namespace GT

}//end namespace SBL

#endif

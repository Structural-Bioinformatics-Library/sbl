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
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                
//                
#ifndef _SBL_GT_BETTI_NUMBERS_2_HPP_
#define _SBL_GT_BETTI_NUMBERS_2_HPP_

/** \file Betti_numbers_2.hpp
   \brief Compute the Betti numbers of a 3D Cell Complex from its alpha-complex.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> :

   \li SBL/CADS/Union_find.hpp
 
   <b>External Dependency list</b> : None

*/

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _STL_UTILITY_
#define _STL_UTILITY_
#include <utility>
#endif

#ifndef _BOOST_TUPLE_TUPLE_HPP_
#define _BOOST_TUPLE_TUPLE_HPP_
#include <boost/tuple/tuple.hpp>
#endif

#ifndef _SBL_CADS_UNION_FIND_HPP_
#include <SBL/CADS/Union_find.hpp>
#endif

namespace SBL
{
  
  namespace GT
  {

    //List of classes
    template <class AlphaComplex3, template <class T> class UnionFind>  class T_Betti_numbers_2;
    
    /**
       \addPackageComponent{Betti_numbers,
     
       \class T_Betti_numbers_2
     
       \brief Compute the Betti numbers of a 3D Cell Complex from its alpha-complex.

       \tparam AlphaComplex3 A Model of the 3D Weighted \f$\alpha\f$-complex of the CGAL Library.
       }
     
    */
    template<class AlphaComplex3,
	     template <class T> class UnionFind =SBL::CADS::T_Union_find_contains_with_map>
    class T_Betti_numbers_2
    {
      
    public:

      typedef T_Betti_numbers_2 <AlphaComplex3, UnionFind>  Self;

      typedef typename AlphaComplex3::FT                    FT;

      typedef boost::tuple<unsigned, unsigned, unsigned>    result_type;

    private:

      typedef typename AlphaComplex3::Triangulation         Triangulation;

      typedef typename AlphaComplex3::Vertex_handle         Vertex_handle;

      typedef typename AlphaComplex3::Cell_handle           Cell_handle;

      typedef UnionFind<Vertex_handle>                      Union_find_for_vertices;

      typedef UnionFind<Cell_handle>                        Union_find_for_cells;

      //! \name Functors
      //! @{

    public:

      //! \brief Return the Betti numbers of A.
      inline result_type operator()(const AlphaComplex3& A)const;

      //! \brief Compute the Betti numbers of a set of objects from wich the alpha-complex is constructed.
      template <class InputIterator>
      inline result_type operator()(InputIterator begin, InputIterator end, const FT& alpha = 0)const;

      //! @}
      //! \name Methods
      //! @{

    private:

      //Compute the number of c.c. of vertices and number of 1-cycles in
      //the 1-skeleton of the alpha-complex.
      inline std::pair<unsigned, unsigned>
      get_Betti_numbers_of_1_skeleton(const AlphaComplex3& A)const;

      //It is the number of 1-cycles in the 1-skeleton minus the number
      //of facets killing the 1-cycles in the alpha-complex.
      inline unsigned get_number_of_tunnels(const AlphaComplex3& A,
					    unsigned number_of_1_cycles_in_1_skeleton)const;

      //It is sufficient to compute the number of c.c. of exterior cells
      //in the alpha-complex.
      inline unsigned get_number_of_voids(const AlphaComplex3& A)const;

      //! @}
    
    };//end class T_Betti_numbers_2
    
    //Implementation

    template <class AlphaComplex3, template <class T> class UnionFind>  
    typename T_Betti_numbers_2<AlphaComplex3, UnionFind>::result_type
    T_Betti_numbers_2<AlphaComplex3, UnionFind>::operator()(const AlphaComplex3& A)const
    {
      assert(A.dimension() == 3);
      std::pair<unsigned, unsigned> betti_numbers = this->get_Betti_numbers_of_1_skeleton(A);
      return 
	boost::make_tuple(betti_numbers.first,
			  this->get_number_of_tunnels(A, betti_numbers.second),
			  this->get_number_of_voids(A));
    }

    template <class AlphaComplex3, template <class T> class UnionFind>  
    template <class InputIterator>  
    typename T_Betti_numbers_2<AlphaComplex3, UnionFind>::result_type
    T_Betti_numbers_2<AlphaComplex3, UnionFind>::operator()(InputIterator begin, InputIterator end, const FT& alpha)const
    {
      Triangulation T(begin, end);
      AlphaComplex3 A(T, alpha);
      return (*this)(A);
    }

    template <class AlphaComplex3, template <class T> class UnionFind>  
    std::pair<unsigned, unsigned>
    T_Betti_numbers_2<AlphaComplex3, UnionFind>::
    get_Betti_numbers_of_1_skeleton(const AlphaComplex3& A)const
    {
      unsigned n = 0;
      Union_find_for_vertices uf;
      for(typename AlphaComplex3::Finite_vertices_iterator 
	    it = A.finite_vertices_begin(); it != A.finite_vertices_end() ; it++)
	if(A.classify(it) != AlphaComplex3::EXTERIOR)
	  uf.make_set(it);

      for(typename AlphaComplex3::Finite_edges_iterator 
	    it = A.finite_edges_begin(); it != A.finite_edges_end() ; it++)
	if(A.classify(*it) != AlphaComplex3::EXTERIOR)
	  {
	    if(uf.find_set((*it).first->vertex((*it).second)) == 
	       uf.find_set((*it).first->vertex((*it).third)))
	      n++;
	    else
	      uf.union_sets((*it).first->vertex((*it).second),
			    (*it).first->vertex((*it).third));
	  }
	  
      return std::make_pair(uf.get_number_of_independent_sets(), n);
    }

    template <class AlphaComplex3, template <class T> class UnionFind>  
    unsigned
    T_Betti_numbers_2<AlphaComplex3, UnionFind>::
    get_number_of_tunnels(const AlphaComplex3& A,
			  unsigned number_of_1_cycles_in_1_skeleton)const
    {
      unsigned n = 0;

      Union_find_for_cells uf;
      for(typename AlphaComplex3::All_cells_iterator 
	    it = A.all_cells_begin(); it != A.all_cells_end() ; it++)
	uf.make_set(it);

      //first link all exterior cells
      for(typename AlphaComplex3::All_facets_iterator 
	    it = A.all_facets_begin(); it != A.all_facets_end() ; it++)
	if(A.classify(*it) == AlphaComplex3::EXTERIOR)
	  uf.union_sets((*it).first, (*it).first->neighbor((*it).second));

      //second count the number of killers of 1-cycle
      for(typename AlphaComplex3::Finite_facets_iterator 
	    it = A.finite_facets_begin(); it != A.finite_facets_end() ; it++)
	if(A.classify(*it) != AlphaComplex3::EXTERIOR)
	  {
	    if(uf.find_set((*it).first) != uf.find_set((*it).first->neighbor((*it).second)))
	      uf.union_sets((*it).first, (*it).first->neighbor((*it).second));
	    else
	      n++;
	  }

      assert(number_of_1_cycles_in_1_skeleton >= n);
      return number_of_1_cycles_in_1_skeleton - n;
    }

    template <class AlphaComplex3, template <class T> class UnionFind>  
    unsigned
    T_Betti_numbers_2<AlphaComplex3, UnionFind>::
    get_number_of_voids(const AlphaComplex3& A)const
    {
      Union_find_for_cells uf;
      for(typename AlphaComplex3::All_cells_iterator 
	    it = A.all_cells_begin(); it != A.all_cells_end() ; it++)
	if(A.classify(it) == AlphaComplex3::EXTERIOR)
	  uf.make_set(it);

      for(typename AlphaComplex3::All_facets_iterator 
	    it = A.all_facets_begin(); it != A.all_facets_end() ; it++)
	if(A.classify(*it) == AlphaComplex3::EXTERIOR)
	  uf.union_sets((*it).first, (*it).first->neighbor((*it).second));
	  
      return uf.is_empty() ? 0 : uf.get_number_of_independent_sets() - 1; 
    }

  }//end namespace GT

}//end namespace SBL

#endif

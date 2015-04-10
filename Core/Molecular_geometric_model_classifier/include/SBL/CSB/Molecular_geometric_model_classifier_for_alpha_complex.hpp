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
#ifndef _SBL_CSB_MOLECULAR_GEOMETRIC_MODEL_CLASSIFIER_FOR_ALPHA_COMPLEX_HPP_
#define _SBL_CSB_MOLECULAR_GEOMETRIC_MODEL_CLASSIFIER_FOR_ALPHA_COMPLEX_HPP_

/**
   \file Molecular_geometric_model_classifier_for_alpha_complex.hpp
   \brief Geoemtric Classifier for molecular models using the alpha-complex.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : 

   \li CGAL

   \li boost/tuple
*/

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _BOOST_TUPLE_TUPLE_HPP_
#define _BOOST_TUPLE_TUPLE_HPP_
#include <boost/tuple/tuple.hpp>
#endif

#ifndef _SBL_GT_TRIANGULATION_EXTENSION_3_HPP_
#include <SBL/GT/Triangulation_extension_3.hpp>
#endif


namespace SBL
{

  namespace CSB
  {

    //List of classes
    template <class AlphaComplexOfMolecularModel>
    class T_Molecular_geometric_model_classifier_for_alpha_complex;
    
    /**
       \sbl_add_package_main_class{Molecular_geometric_model_classifier, T_Molecular_geometric_model_classifier_for_alpha_complex,
       Functor returning true or false if a tupel of particles is represented in the alpha-complex of an input molecular model.,

       \tparam AlphaComplexOfMolecularModel Model of an alpha-complex of a molecular model.
       }
    */
    template <class AlphaComplexOfMolecularModel>  
    class T_Molecular_geometric_model_classifier_for_alpha_complex
    {

    public:

      typedef T_Molecular_geometric_model_classifier_for_alpha_complex
      <AlphaComplexOfMolecularModel>                           Self;

      typedef AlphaComplexOfMolecularModel                     Molecular_model;

      typedef AlphaComplexOfMolecularModel                     Alpha_complex;

      typedef typename AlphaComplexOfMolecularModel::
      Particle_vertex                                          Particle_vertex;

      typedef typename AlphaComplexOfMolecularModel::
      Particle_vertex_handle                                   Particle_vertex_handle;

      typedef typename AlphaComplexOfMolecularModel::
      FT                                                       FT;

      typedef GT::T_Triangulation_extension_3<Alpha_complex>   Triangulation_extension;

      typedef typename Triangulation_extension::
      Vertex_handle_with_order                                 Vertex_handle_with_order;

      //here, define an enum for the classification. The enum results on: 
      // a boolean: is a contact or not

    private:

      typedef typename Alpha_complex::Edge                     Edge;

      typedef typename Alpha_complex::Facet                    Facet;

      typedef typename Alpha_complex::Cell_handle              Cell_handle;

      typedef typename Alpha_complex::Facet_circulator         Facet_circulator;

      //! @}
      //! \name Attributes
      //! @{

    private:

      Alpha_complex& m_Ac;

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:

      inline T_Molecular_geometric_model_classifier_for_alpha_complex(Alpha_complex& Ac);
    

      //! @}
      //! \name Accessors
      //! @{

    public:

      Alpha_complex& get_geometric_model(void);

      const Alpha_complex& get_geometric_model(void)const;

      template <class OutputIterator>
      inline OutputIterator get_particles(OutputIterator out)const;

      template <class OutputIterator>
      inline OutputIterator get_contacts_order_2(OutputIterator out)const;

      template <class OutputIterator>
      inline OutputIterator get_contacts_order_3(OutputIterator out)const;

      template <class OutputIterator>
      inline OutputIterator get_contacts_order_4(OutputIterator out)const;

      //! \details nearest means all the particles linked in the
      //! triangulation. Note that this does not mean that the particles
      //! are in contact.
      template <class OutputIterator>
      inline OutputIterator get_neighborhood(Particle_vertex_handle p, OutputIterator out)const;

      template <class OutputIterator>
      inline OutputIterator get_neighborhood(Particle_vertex_handle p, Particle_vertex_handle q, OutputIterator out)const;

      template <class OutputIterator>
      inline OutputIterator get_neighborhood(Particle_vertex_handle p, Particle_vertex_handle q, Particle_vertex_handle r, 
					     OutputIterator out)const;

      //! @}
      //! \name Functors
      //! @{

    public:

      inline bool operator()(Particle_vertex_handle p)const;
    
      inline bool operator()(Particle_vertex_handle p, Particle_vertex_handle q)const;
    
      inline bool operator()(Particle_vertex_handle p, Particle_vertex_handle q, Particle_vertex_handle r)const;
    
      inline bool operator()(Particle_vertex_handle p, Particle_vertex_handle q, Particle_vertex_handle r, Particle_vertex_handle s)const;

      //! @}

    };//end class T_Molecular_geometric_model_classifier_for_alpha_complex

    //Implementation

    template <class AlphaComplexOfMolecularModel>  
    T_Molecular_geometric_model_classifier_for_alpha_complex<AlphaComplexOfMolecularModel>::
    T_Molecular_geometric_model_classifier_for_alpha_complex(Alpha_complex& Ac)
      : m_Ac(Ac)
    {
    }

    template <class AlphaComplexOfMolecularModel>  
    AlphaComplexOfMolecularModel&
    T_Molecular_geometric_model_classifier_for_alpha_complex<AlphaComplexOfMolecularModel>::
    get_geometric_model(void)
    {
      return this->m_Ac;
    }

    template <class AlphaComplexOfMolecularModel>  
    const AlphaComplexOfMolecularModel&
    T_Molecular_geometric_model_classifier_for_alpha_complex<AlphaComplexOfMolecularModel>::
    get_geometric_model(void)const
    {
      return this->m_Ac;
    }

    template <class AlphaComplexOfMolecularModel>  
    template <class OutputIterator>
    OutputIterator T_Molecular_geometric_model_classifier_for_alpha_complex<AlphaComplexOfMolecularModel>::
    get_particles(OutputIterator out)const
    {
      out = this->m_Ac.get_alpha_shape_vertices(out, Alpha_complex::SINGULAR);
      out = this->m_Ac.get_alpha_shape_vertices(out, Alpha_complex::REGULAR);
      return this->m_Ac.get_alpha_shape_vertices(out, Alpha_complex::INTERIOR);
    }

    template <class AlphaComplexOfMolecularModel>  
    template <class OutputIterator>
    OutputIterator T_Molecular_geometric_model_classifier_for_alpha_complex<AlphaComplexOfMolecularModel>::
    get_contacts_order_2(OutputIterator out)const
    {
      std::vector<Edge> edges;
      this->m_Ac.get_alpha_shape_edges(std::back_inserter(edges), Alpha_complex::SINGULAR);
      this->m_Ac.get_alpha_shape_edges(std::back_inserter(edges), Alpha_complex::REGULAR);
      this->m_Ac.get_alpha_shape_edges(std::back_inserter(edges), Alpha_complex::INTERIOR);
      for(unsigned i = 0; i < edges.size(); i++)
	{
	  Vertex_handle_with_order p_min = edges[i].first->vertex(edges[i].second);
	  Vertex_handle_with_order p_max = edges[i].first->vertex(edges[i].third);
	  if(p_max < p_min)
	    std::swap(p_min, p_max);
	  *out = boost::make_tuple(*p_min, *p_max);
	}

      return out;
    }


    template <class AlphaComplexOfMolecularModel>  
    template <class OutputIterator>
    OutputIterator T_Molecular_geometric_model_classifier_for_alpha_complex<AlphaComplexOfMolecularModel>::
    get_contacts_order_3(OutputIterator out)const
    {
      std::vector<Facet> facets;
      this->m_Ac.get_alpha_shape_facets(std::back_inserter(facets), Alpha_complex::SINGULAR);
      this->m_Ac.get_alpha_shape_facets(std::back_inserter(facets), Alpha_complex::REGULAR);
      this->m_Ac.get_alpha_shape_facets(std::back_inserter(facets), Alpha_complex::INTERIOR);

      for(unsigned i = 0; i < facets.size(); i++)
	{
	  Vertex_handle_with_order p_1 = facets[i].first->vertex((facets[i].second + 1)% 4);
	  Vertex_handle_with_order p_2 = facets[i].first->vertex((facets[i].second + 2)% 4);
	  Vertex_handle_with_order p_3 = facets[i].first->vertex((facets[i].second + 3)% 4);
	  if(p_3 < p_2)
	    std::swap(p_2, p_3);
	  if(p_2 < p_1)
	    std::swap(p_1, p_2);
	  if(p_3 < p_2)
	    std::swap(p_2, p_3);
	
	  *out = boost::make_tuple(*p_1, *p_2, *p_3);
	  out++;
	}

      return out;
    }

    template <class AlphaComplexOfMolecularModel>  
    template <class OutputIterator>
    OutputIterator T_Molecular_geometric_model_classifier_for_alpha_complex<AlphaComplexOfMolecularModel>::
    get_contacts_order_4(OutputIterator out)const
    {
      std::vector<Cell_handle> cells;
      this->m_Ac.get_alpha_shape_cells(std::back_inserter(cells), Alpha_complex::INTERIOR);

      for(unsigned i = 0; i < cells.size(); i++)
	{
	  Vertex_handle_with_order p_1 = cells[i].first->vertex(0);
	  Vertex_handle_with_order p_2 = cells[i].first->vertex(1);
	  Vertex_handle_with_order p_3 = cells[i].first->vertex(2);
	  Vertex_handle_with_order p_4 = cells[i].first->vertex(3);
	  if(p_4 < p_3)
	    std::swap(p_4, p_3);
	  if(p_3 < p_2)
	    std::swap(p_3, p_2);
	  if(p_2 < p_1)
	    std::swap(p_2, p_1);
	  if(p_4 < p_3)
	    std::swap(p_4, p_3);
	  if(p_3 < p_2)
	    std::swap(p_3, p_2);
	  if(p_4 < p_3)
	    std::swap(p_4, p_3);
	
	  *out = boost::make_tuple(*p_1, *p_2, *p_3, *p_4);
	  out++;
	}

      return out;
    }

    template <class AlphaComplexOfMolecularModel>  
    template <class OutputIterator>
    OutputIterator T_Molecular_geometric_model_classifier_for_alpha_complex<AlphaComplexOfMolecularModel>::
    get_neighborhood(Particle_vertex_handle p, OutputIterator out)const
    {
      assert((*this)(p));
      std::vector<Edge> edges;

      this->m_Ac.finite_incident_edges(p, std::back_inserter(edges));

      for(unsigned i = 0; i < edges.size(); i++)
	{
	  Vertex_handle_with_order pp(p);
	  Vertex_handle_with_order q = edges[i].first->vertex(edges[i].second);
	  if(pp == q)
	    q = edges[i].first->vertex(edges[i].third);
	  *out = *q;
	  out++;
	}

      return out;
    }

    template <class AlphaComplexOfMolecularModel>  
    template <class OutputIterator>
    OutputIterator T_Molecular_geometric_model_classifier_for_alpha_complex<AlphaComplexOfMolecularModel>::
    get_neighborhood(Particle_vertex_handle p, Particle_vertex_handle q, OutputIterator out)const
    {
      assert((*this)(p, q));

      Vertex_handle_with_order pp(p);
      Vertex_handle_with_order qq(q);

      Cell_handle c;
      int i, j;
      this->m_Ac.is_edge(p, q, c, i, j);

      Facet_circulator f_begin = this->m_Ac.incident_facets(c, i, j);
      Facet_circulator f_end = f_begin;
      do
	{
	  if(!this->m_Ac.is_infinite(*f_begin))
	    {
	      Vertex_handle_with_order r = f_begin->first->vertex((f_begin->second + 1) % 4);
	      if(r == pp || r == qq)
		r = f_begin->first->vertex((f_begin->second + 2) % 4);
	      if(r == pp || r == qq)
		r = f_begin->first->vertex((f_begin->second + 3) % 4);
	
	      assert(!(r == pp) && !(r == qq));
	      *out = *r;
	      out++;
	    }
	
	  f_begin++;
	}
      while(f_begin != f_end);
      return out;
    }

    template <class AlphaComplexOfMolecularModel>  
    template <class OutputIterator>
    OutputIterator T_Molecular_geometric_model_classifier_for_alpha_complex<AlphaComplexOfMolecularModel>::
    get_neighborhood(Particle_vertex_handle p, Particle_vertex_handle q, Particle_vertex_handle r, OutputIterator out)const
    {
      assert((*this)(p, q, r));

      Cell_handle c;
      int i, j, k;
      this->m_Ac.is_facet(p, q, c, i, j, k);

      Facet f(c, 6 - i + j + k);
      Particle_vertex_handle s = f.first->vertex(f.second);
      if(!this->m_Ac.is_infinite(s) && (*this)(p, q, s) && (*this)(p, r, s) && (*this)(q, r, s))
	{
	  *out = *s;
	  out++;
	}

      Facet f_mir = this->m_Ac.mirror_facet(f);
      s = f_mir.first->vertex(f_mir.second);
      if(!this->m_Ac.is_infinite(s) && (*this)(p, q, s) && (*this)(p, r, s) && (*this)(q, r, s))
	{
	  *out = *s;
	  out++;
	}

      return out;
    }

    template <class AlphaComplexOfMolecularModel>  
    bool T_Molecular_geometric_model_classifier_for_alpha_complex<AlphaComplexOfMolecularModel>::
    operator()(Particle_vertex_handle p)const
    {
      if(this->m_Ac.is_vertex(p))
	return this->m_Ac.classify(p) != Alpha_complex::EXTERIOR;
      else
	return false;
    }
    
    template <class AlphaComplexOfMolecularModel>  
    bool T_Molecular_geometric_model_classifier_for_alpha_complex<AlphaComplexOfMolecularModel>::
    operator()(Particle_vertex_handle p, Particle_vertex_handle q)const
    {
      Cell_handle c;
      int i, j;
      if(this->m_Ac.is_edge(p, q, c, i, j))
	return this->m_Ac.classify(Edge(c, i, j)) != Alpha_complex::EXTERIOR;
      else
	return false;
    }
    
    template <class AlphaComplexOfMolecularModel>  
    bool T_Molecular_geometric_model_classifier_for_alpha_complex<AlphaComplexOfMolecularModel>::
    operator()(Particle_vertex_handle p, Particle_vertex_handle q, Particle_vertex_handle r)const
    {
      Cell_handle c;
      int i, j, k;
      if(this->m_Ac.is_facet(p, q, r, c, i, j, k))
	return this->m_Ac.classify(c, 6 - (i + j + k)) != Alpha_complex::EXTERIOR;
      else
	return false;
    }
    
    template <class AlphaComplexOfMolecularModel>  
    bool T_Molecular_geometric_model_classifier_for_alpha_complex<AlphaComplexOfMolecularModel>::
    operator()(Particle_vertex_handle p, Particle_vertex_handle q, Particle_vertex_handle r, Particle_vertex_handle s)const
    {
      Cell_handle c;
      int i, j, k, l;
      if(this->m_Ac.is_cell(p, q, r, s, c, i, j, k, l))
	return this->m_Ac.classify(c) != Alpha_complex::EXTERIOR;
      else
	return false;
    }

  }//end namespace CSB

}//end namespace SBL

#endif

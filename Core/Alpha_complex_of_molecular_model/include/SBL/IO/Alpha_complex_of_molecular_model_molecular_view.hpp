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
#ifndef _SBL_IO_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_MOLECULAR_VIEW_HPP_
#define _SBL_IO_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_MOLECULAR_VIEW_HPP_

/** \file Alpha_complex_of_molecular_model_molecular_view.hpp
   \brief Enriched 3D Weighted alpha-complex with molecular view.
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: IO\n

   <b>Dependency level</b>: 5\n

   \li SBL/CSB/Alpha_complex_of_molecular_model.hpp

   \li SBL/IO/Alpha_complex_3_molecular_view.hpp

   <b>Dependency list</b>:
 
   <b>External Dependency list</b> : 

   \li CGAL
*/

#ifndef _SBL_CSB_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_HPP_
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#endif

#ifndef _SBL_IO_ALPHA_COMPLEX_3_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Alpha_complex_3_molecular_view.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    template <class Viewer, class ParticleTraits, class GT, class Vb>  
    class Molecular_view<Viewer, SBL::CSB::T_Particle_vertex_base<ParticleTraits, GT, Vb> >
    {
    public:
      inline Molecular_view(Viewer& viewer, const SBL::CSB::T_Particle_vertex_base<ParticleTraits, GT, Vb>& v)
      {
	Molecular_view<Viewer, typename ParticleTraits::Particle_type>(viewer, v.get_particle());
      }

      template <class InputIterator>
      inline Molecular_view(Viewer& viewer, const std::pair<InputIterator , InputIterator>& range)
      {
	std::list<typename ParticleTraits::Particle_type*> particles;
	for(InputIterator it = range.first; it != range.second; it++)
	  if((*it)->has_particle())
	    particles.push_back(&(*it)->get_particle());
	Molecular_view<Viewer, typename ParticleTraits::Particle_type*>(viewer, std::make_pair(particles.begin(), particles.end()));
      }

    };

    template <class Viewer, class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag>  
    class Molecular_view<Viewer, SBL::CSB::T_Alpha_complex_vertex_base_3<Traits, Vb, ExactAlphaComparisonTag, WeightedTag> >
    {
    public:
      inline Molecular_view(Viewer& viewer, const SBL::CSB::T_Alpha_complex_vertex_base_3<Traits, Vb, ExactAlphaComparisonTag, WeightedTag>& v)
      {
	Molecular_view<Viewer, Vb>(viewer, v);
      }

      template <class InputIterator>
      inline Molecular_view(Viewer& viewer, const std::pair<InputIterator , InputIterator>& range)
      {
	Molecular_view<Viewer, Vb>(viewer, range);
      }

    };

    template <class Viewer, class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag, class Allocator, bool Const>  
    class Molecular_view<Viewer, CGAL::Triple<CGAL::internal::CC_iterator<CGAL::Compact_container<SBL::CSB::T_Alpha_complex_cell_base_3<Traits, Cb, ExactAlphaComparisonTag, WeightedTag>, Allocator>, Const>, int, int> >
    {
    public:
      inline Molecular_view(Viewer& viewer, 
		      const CGAL::Triple<CGAL::internal::CC_iterator<CGAL::Compact_container<SBL::CSB::T_Alpha_complex_cell_base_3<Traits, Cb, ExactAlphaComparisonTag, WeightedTag>, Allocator>, Const>, int, int>& e)
      {
	Molecular_view<Viewer, CGAL::Triple<CGAL::internal::CC_iterator<CGAL::Compact_container<Cb, Allocator>, Const>, int, int> >
	  (viewer, CGAL::make_triple(e.first, e.second, e.third));
      }
    };

    template <class Viewer, class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag, class Allocator, bool Const>  
    class Molecular_view<Viewer, std::pair<CGAL::internal::CC_iterator<CGAL::Compact_container<SBL::CSB::T_Alpha_complex_cell_base_3<Traits, Cb, ExactAlphaComparisonTag, WeightedTag>, Allocator>, Const>, int> >
    {
    public:
      inline Molecular_view(Viewer& viewer, 
		      const std::pair<CGAL::internal::CC_iterator<CGAL::Compact_container<SBL::CSB::T_Alpha_complex_cell_base_3<Traits, Cb, ExactAlphaComparisonTag, WeightedTag>, Allocator>, Const>, int>& f)
      {
	Molecular_view<Viewer, std::pair<CGAL::internal::CC_iterator<CGAL::Compact_container<Cb, Allocator>, Const>, int> >
	  (viewer, std::make_pair(f.first, f.second));
      }
    };

    template <class Viewer, class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase>  
    class Molecular_view<Viewer, SBL::CSB::T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>*>
    {
    public:
      inline Molecular_view(Viewer& viewer, 
		      const SBL::CSB::T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>* T)
      {
	Molecular_view<Viewer, typename SBL::CSB::T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::Base*>(viewer, T);
      }
    };

    template <class Viewer, class Dt, class AlphaExactComparisonTag>  
    class Molecular_view<Viewer, SBL::CSB::T_Alpha_complex_base_3<Dt, AlphaExactComparisonTag>*>
    {
    public:
      inline Molecular_view(Viewer& viewer, 
		      const SBL::CSB::T_Alpha_complex_base_3<Dt, AlphaExactComparisonTag>* A)
      {
	Molecular_view<Viewer, typename SBL::CSB::T_Alpha_complex_base_3<Dt, AlphaExactComparisonTag>::Base*>(viewer, A);
      }
    };

    template <class Viewer, class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase,
	      template <class Dt, class AlphaExactComparisonTag> class TAlphaComplexBase>  
    class Molecular_view<Viewer, SBL::CSB::T_Alpha_complex_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase>*>
    {
    public:
      inline Molecular_view(Viewer& viewer, 
		      const SBL::CSB::T_Alpha_complex_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase>* A)
      {
	Molecular_view<Viewer, typename SBL::CSB::T_Alpha_complex_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase>::Base*>(viewer, A);
      }
    };

    //viewing the dual of edges

    template <class Viewer, class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase>  
    class Molecular_view<Viewer, std::pair<const SBL::CSB::T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>*, typename SBL::CSB::T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::Edge> >
    {
    public:
      inline Molecular_view(Viewer& viewer, 
    		      const std::pair<const SBL::CSB::T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>*, typename SBL::CSB::T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::Edge>& edge_dual)
      {	
	typename SBL::CSB::T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::Base::Cell_handle c = edge_dual.second.first;
	Molecular_view<Viewer, std::pair<const typename SBL::CSB::T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::Base*, typename SBL::CSB::T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::Base::Edge> >(viewer, std::make_pair(edge_dual.first, CGAL::make_triple(c, edge_dual.second.second, edge_dual.second.third)));
      }
      
      template <class InputIterator>
      inline Molecular_view(Viewer& viewer,  const std::pair<InputIterator, InputIterator>& range)
      {	
    	for(InputIterator it = range.first; it != range.second; it++)
    	  viewer << *it;
      }
    };

    template <class Viewer, class Dt, class AlphaExactComparisonTag>  
    class Molecular_view<Viewer, std::pair<const SBL::CSB::T_Alpha_complex_base_3<Dt, AlphaExactComparisonTag>*, typename SBL::CSB::T_Alpha_complex_base_3<Dt, AlphaExactComparisonTag>::Edge> >
    {
    public:
      inline Molecular_view(Viewer& viewer, 
    		      const std::pair<const SBL::CSB::T_Alpha_complex_base_3<Dt, AlphaExactComparisonTag>*, typename SBL::CSB::T_Alpha_complex_base_3<Dt, AlphaExactComparisonTag>::Edge>& edge_dual)
      {	
	typename Dt::Cell_handle c = edge_dual.second.first;
	Molecular_view<Viewer, std::pair<const Dt*, typename Dt::Edge> >(viewer, std::make_pair(edge_dual.first, CGAL::make_triple(c, edge_dual.second.second, edge_dual.second.third)));
      }
      
      template <class InputIterator>
      inline Molecular_view(Viewer& viewer,  const std::pair<InputIterator, InputIterator>& range)
      {	
    	for(InputIterator it = range.first; it != range.second; it++)
    	  viewer << *it;
      }
    };

    template <class Viewer, class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase,
	      template <class Dt, class AlphaExactComparisonTag> class TAlphaComplexBase>  
    class Molecular_view<Viewer, std::pair<const SBL::CSB::T_Alpha_complex_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase>*, typename SBL::CSB::T_Alpha_complex_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase>::Edge> >
    {
    public:
      inline Molecular_view(Viewer& viewer, 
    		      const std::pair<const SBL::CSB::T_Alpha_complex_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase>*, typename SBL::CSB::T_Alpha_complex_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase>::Edge>& edge_dual)
      {	
	typename SBL::CSB::T_Alpha_complex_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase>::Base::Cell_handle c = edge_dual.second.first;
	Molecular_view<Viewer, std::pair<const typename SBL::CSB::T_Alpha_complex_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase>::Base*, typename SBL::CSB::T_Alpha_complex_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase>::Base::Edge> >(viewer, std::make_pair(edge_dual.first, CGAL::make_triple(c, edge_dual.second.second, edge_dual.second.third)));
      }
      
      template <class InputIterator>
      inline Molecular_view(Viewer& viewer,  const std::pair<InputIterator, InputIterator>& range)
      {	
    	for(InputIterator it = range.first; it != range.second; it++)
    	  viewer << *it;
      }
    };

    //viewing the dual of facets

    template <class Viewer, class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase>  
    class Molecular_view<Viewer, std::pair<const SBL::CSB::T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>*, typename SBL::CSB::T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::Facet> >
    {
    public:
      inline Molecular_view(Viewer& viewer, 
    		      const std::pair<const SBL::CSB::T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>*, typename SBL::CSB::T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::Facet>& facet_dual)
      {	
	typename SBL::CSB::T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::Base::Cell_handle c = facet_dual.second.first;
	Molecular_view<Viewer, std::pair<const typename SBL::CSB::T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::Base*, typename SBL::CSB::T_Triangulation_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase>::Base::Facet> >(viewer, std::make_pair(facet_dual.first, std::make_pair(c, facet_dual.second.second)));
      }
      
      template <class InputIterator>
      inline Molecular_view(Viewer& viewer,  const std::pair<InputIterator, InputIterator>& range)
      {	
    	for(InputIterator it = range.first; it != range.second; it++)
    	  viewer << *it;
      }
    };

    template <class Viewer, class Dt, class AlphaExactComparisonTag>  
    class Molecular_view<Viewer, std::pair<const SBL::CSB::T_Alpha_complex_base_3<Dt, AlphaExactComparisonTag>*, typename SBL::CSB::T_Alpha_complex_base_3<Dt, AlphaExactComparisonTag>::Facet> >
    {
    public:
      inline Molecular_view(Viewer& viewer, 
    		      const std::pair<const SBL::CSB::T_Alpha_complex_base_3<Dt, AlphaExactComparisonTag>*, typename SBL::CSB::T_Alpha_complex_base_3<Dt, AlphaExactComparisonTag>::Facet>& facet_dual)
      {	
	typename Dt::Cell_handle c = facet_dual.second.first;
	Molecular_view<Viewer, std::pair<const Dt*, typename Dt::Facet> >(viewer, std::make_pair(facet_dual.first, std::make_pair(c, facet_dual.second.second)));
      }
      
      template <class InputIterator>
      inline Molecular_view(Viewer& viewer,  const std::pair<InputIterator, InputIterator>& range)
      {	
    	for(InputIterator it = range.first; it != range.second; it++)
    	  viewer << *it;
      }
    };

    template <class Viewer, class ParticleTraits, 
	      template <class Traits, class Vb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexVertexBase, 
	      template <class Traits, class Cb, class ExactAlphaComparisonTag, class WeightedTag> class TAlphaComplexCellBase,
	      template <class Dt, class AlphaExactComparisonTag> class TAlphaComplexBase>  
    class Molecular_view<Viewer, std::pair<const SBL::CSB::T_Alpha_complex_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase>*, typename SBL::CSB::T_Alpha_complex_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase>::Facet> >
    {
    public:
      inline Molecular_view(Viewer& viewer, 
    		      const std::pair<const SBL::CSB::T_Alpha_complex_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase>*, typename SBL::CSB::T_Alpha_complex_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase>::Facet>& facet_dual)
      {	
	typename SBL::CSB::T_Alpha_complex_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase>::Base::Cell_handle c = facet_dual.second.first;
	Molecular_view<Viewer, std::pair<const typename SBL::CSB::T_Alpha_complex_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase>::Base*, typename SBL::CSB::T_Alpha_complex_of_molecular_model<ParticleTraits, TAlphaComplexVertexBase, TAlphaComplexCellBase, TAlphaComplexBase>::Base::Facet> >(viewer, std::make_pair(facet_dual.first, std::make_pair(c, facet_dual.second.second)));
      }
      
      template <class InputIterator>
      inline Molecular_view(Viewer& viewer,  const std::pair<InputIterator, InputIterator>& range)
      {	
    	for(InputIterator it = range.first; it != range.second; it++)
    	  viewer << *it;
      }
    };


  }//end namespace IO

}//end namespace SBL

#endif

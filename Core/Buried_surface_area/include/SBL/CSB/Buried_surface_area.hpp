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
#ifndef _SBL_CSB_BURIED_SURFACE_AREA_HPP_
#define _SBL_CSB_BURIED_SURFACE_AREA_HPP_

/** \file Buried_surface_area.hpp
   \brief todo
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  None\n
*/


#ifndef _SBL_CSB_MOLECULAR_STRUCTURE_TRAITS_HPP_
#include <SBL/CSB/Molecular_structure_traits.hpp>
#endif

#ifndef _SBL_GT_UNION_OF_BALLS_SURFACE_VOLUME_3_HPP_
#include <SBL/GT/Union_of_balls_surface_volume_3.hpp>
#endif

#ifndef _STL_MAP_
#define _STL_MAP_H_
#include <map>
#endif

#ifndef _CGAL_INTERVAL_NT_H_
#define _CGAL_INTERVAL_NT_H_
#include <CGAL/Interval_NT.h>
#endif

#ifndef _CGAL_ALGEBRAIC_KERNEL_FOR_SPHERES_2_3_H_
#define _CGAL_ALGEBRAIC_KERNEL_FOR_SPHERES_2_3_H_
#include <CGAL/Algebraic_kernel_for_spheres_2_3.h>
#endif

#ifndef _CGAL_SPHERICAL_KERNEL_3_H_
#define _CGAL_SPHERICAL_KERNEL_3_H_
#include <CGAL/Spherical_kernel_3.h>
#endif

#include <list>
#include <string>       // std::string
#include <iostream>     // std::cout
#include <sstream>      // std::ostringstream


#include <boost/serialization/list.hpp>
#include <boost/serialization/nvp.hpp>
#include <boost/serialization/string.hpp>

namespace SBL
{

  namespace CSB
  {

    //List of classes 
    template <class ParticleWithSystemLabelTraits, class FT>   class T_Buried_surface_area_with_labels;
    template <class ParticleTraits, class FT>                  class T_Buried_surface_area_without_label;

    /**
       \sbl_add_package_main_class{Buried_surface_area, T_Buried_surface_area_with_labels, 
       Compute the buried surface area of two given partners,

       \details Compute the buried surface area of two given partners

       \tparam ParticleWithSystemLabelTraits Model of the concept \sbl_ref_package{ParticleTraits} where each particle has a system's label.

       \tparam FT Number type used for representing the buried surface area (default is intervals of double).

       }
    */

  // Small record embarking a subset of the particule used, typically Atom_with_flat_info_traits.hpp
  // Stored in a alist, and serialized in Buried_surface_area_with_labels_module.hpp
  template <class ParticleWithSystemLabelTraits>
  class T_BSA_record_per_particle{
    protected:
    //! \copydoc SBL::CSB::T_Molecular_structure_traits
    typedef T_Molecular_structure_traits<ParticleWithSystemLabelTraits>          Molecular_structure_traits;
    typedef typename Molecular_structure_traits::Partner_labels_traits           Partner_labels_traits;
    typedef typename Partner_labels_traits::Label                                Partner_label;
    
    typedef T_BSA_record_per_particle<ParticleWithSystemLabelTraits> Record_by_particle;    
    
  public:
    
    Partner_label m_intervor_partner_label;
    unsigned m_atom_serial_number;
    unsigned m_resid;
    char m_chain_identifier;
    double m_area;
    
    T_BSA_record_per_particle(Partner_label l, unsigned pid, unsigned rid, char chainid, double a){
      m_intervor_partner_label = l; 
      m_atom_serial_number = pid; m_resid  = rid;  m_chain_identifier = chainid;
      m_area = a;
      }

    template <class Archive>
    void  serialize(Archive& ar, const unsigned BOOST_PFTO int version)
    {
      std::string intervor_label_AorB = Partner_labels_traits::to_string(m_intervor_partner_label);
      ar & boost::serialization::make_nvp("intervor_AB", intervor_label_AorB);
      ar & boost::serialization::make_nvp("atom_serial_number", this->m_atom_serial_number);
      ar & boost::serialization::make_nvp("residue_sequence_number", this->m_resid);
      
      //xfc todo
      std::ostringstream oss; oss << this->m_chain_identifier;
      std::string chain_id_str = oss.str();
      ar & boost::serialization::make_nvp("chain_identifier", chain_id_str);

      ar & boost::serialization::make_nvp("bsa", this->m_area);
    }
  };


    template <class ParticleWithSystemLabelTraits, class FT = CGAL::Interval_nt<false> >
    class T_Buried_surface_area_with_labels
    {

      //Types

    public:
    
      typedef T_Buried_surface_area_with_labels<ParticleWithSystemLabelTraits, FT> Self;

      //! \copydoc SBL::CSB::T_Molecular_structure_traits
      typedef T_Molecular_structure_traits<ParticleWithSystemLabelTraits>          Molecular_structure_traits;

      //! \copybrief SBL::CSB::T_Molecular_structure_traits::Partner_labels_traits
      typedef typename Molecular_structure_traits::Partner_labels_traits           Partner_labels_traits;
   
      typedef typename Partner_labels_traits::Label                                Partner_label;

      //! \copydoc SBL::CSB::T_Molecular_structure_traits::Molecular_structure
      typedef typename Molecular_structure_traits::Molecular_structure             Alpha_complex;

      // xfc
      typedef T_BSA_record_per_particle<ParticleWithSystemLabelTraits> BSA_record_per_particle;

    private:

      typedef typename Molecular_structure_traits::Partner_labels_forest           Partner_labels_forest;

      typedef typename Molecular_structure_traits::Particle_vertex_handle                 Particle_vertex_handle;

      typedef typename Molecular_structure_traits::Particle_vertex_handle_with_order      Particle_vertex_handle_with_order;

      typedef typename Alpha_complex::Triangulation_of_molecular_model             Triangulation;

#ifndef NDEBUG
      typedef CGAL::Exact_spherical_kernel_3                                       Spherical_kernel_3;
#else
      typedef CGAL::Algebraic_kernel_for_spheres_2_3<FT>                           Algebraic_kernel_for_spheres_2_3;

      typedef CGAL::Spherical_kernel_3<CGAL::Simple_cartesian<FT>,
				       Algebraic_kernel_for_spheres_2_3>           Spherical_kernel_3;
#endif

      typedef GT::T_Union_of_balls_surface_volume_3<Alpha_complex, Spherical_kernel_3>     Union_of_balls_surface_volume_3;

      typedef std::map<Partner_label, FT>                                          Partner_surfaces_map;

      typedef std::map<Particle_vertex_handle_with_order, Particle_vertex_handle>                Particles_map;

      //! \name Attributes
      //! @{

    private:

      Partner_labels_forest      m_partner_forest;
    
      Alpha_complex*             m_alpha_complex;

      Union_of_balls_surface_volume_3*   m_volume;

      Partner_surfaces_map       m_partner_surfaces;

      // xfc
      std::list<BSA_record_per_particle> m_bsa_per_particle;

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:

      inline T_Buried_surface_area_with_labels(Alpha_complex& alpha_complex);

      inline ~T_Buried_surface_area_with_labels(void);

      //! @}
      //! \name Functors
      //! @{

    public: 

      //! Returns the buried surface area of the partner with the input label.
      inline FT operator()(Partner_label partner)const;
      
      //! Returns the list containg BSA by particle, for serialization
      std::list<BSA_record_per_particle>& get_by_particle_list() {return m_bsa_per_particle;}
      
      //! @}
      //! \name Internal Methods
      //! @{

    private:

      inline FT compute_buried_surface_area(Partner_label partner,
					    Union_of_balls_surface_volume_3& volume_partner, 
					    const Particles_map& particles_map_partner); // xfc const;

      inline void build_for_partner(Partner_label partner);

      inline void build(void);

      //! @}
  
    };//end class T_Buried_surface_area_with_labels

    /**
       \sbl_add_package_main_class{Buried_surface_area, T_Buried_surface_area_without_label,
       Compute the buried surface area of two given partners,

       \details Compute the buried surface area of two given partners

       \tparam ParticleTraits Model of the concept \sbl_ref_package{ParticleTraits}.

       \tparam FT Number type used for representing the buried surface area (default is intervals of double).

       }
    */
    template <class ParticleTraits, class FT = CGAL::Interval_nt<false> >
    class T_Buried_surface_area_without_label
    {

    public:

      typedef T_Buried_surface_area_without_label<ParticleTraits, FT>          Self;

      //! \copydoc SBL::CSB::T_Alpha_complex_of_molecular_model
      typedef T_Alpha_complex_of_molecular_model<ParticleTraits>               Alpha_complex;

    private:

      typedef typename Alpha_complex::Particle_vertex_handle                    Particle_vertex_handle;

      typedef typename Alpha_complex::Triangulation_of_molecular_model          Triangulation;
      
      typedef typename GT::template T_Triangulation_extension_3
      <Alpha_complex>::Vertex_handle_with_order                                 Particle_vertex_handle_with_order;

#ifndef NDEBUG
      typedef CGAL::Exact_spherical_kernel_3                                    Spherical_kernel_3;
#else
      typedef CGAL::Algebraic_kernel_for_spheres_2_3<FT>                        Algebraic_kernel_for_spheres_2_3;

      typedef CGAL::Spherical_kernel_3<CGAL::Simple_cartesian<FT>,
				       Algebraic_kernel_for_spheres_2_3>        Spherical_kernel_3;
#endif

      typedef GT::T_Union_of_balls_surface_volume_3<Alpha_complex, Spherical_kernel_3>  Union_of_balls_surface_volume_3;

      typedef std::map<Particle_vertex_handle_with_order, Particle_vertex_handle>             Particles_map;

    private:
    
      Alpha_complex*             m_alpha_complex;

      Union_of_balls_surface_volume_3*   m_volume;

      bool                       m_is_internal_alpha_complex;

    public:

      inline T_Buried_surface_area_without_label(Alpha_complex& alpha_complex);

      template<class InputIterator>
      inline T_Buried_surface_area_without_label(InputIterator begin, InputIterator end, const typename Alpha_complex::FT& alpha = 0);

      inline ~T_Buried_surface_area_without_label(void);

    public: 

      template <class IsInPartner>
      inline FT operator()(const IsInPartner& is_in_partner = IsInPartner())const;

    private:

      template <class IsInPartner>
      inline FT compute_buried_surface_area(const IsInPartner& is_in_partner = IsInPartner())const;
  
    };//end class T_Buried_surface_area_without_label

    //Implementation

    template <class ParticleWithSystemLabelTraits, class FT>
    T_Buried_surface_area_with_labels<ParticleWithSystemLabelTraits, FT>::
    T_Buried_surface_area_with_labels(Alpha_complex& alpha_complex)
      : m_alpha_complex(&alpha_complex),
	m_volume(new Union_of_balls_surface_volume_3(alpha_complex))
    {
      this->build();
    }

    template <class ParticleWithSystemLabelTraits, class FT>
    T_Buried_surface_area_with_labels<ParticleWithSystemLabelTraits, FT>::
    ~T_Buried_surface_area_with_labels(void)
    {
      delete this->m_volume;
      this->m_volume = NULL;
    }  
  
    template <class ParticleWithSystemLabelTraits, class FT>
    FT
    T_Buried_surface_area_with_labels<ParticleWithSystemLabelTraits, FT>::
    operator()(Partner_label partner)const
    {
      if(this->m_partner_forest.is_primitive_label(partner))
	return this->m_partner_surfaces.find(partner)->second;
      else
	{
	  FT area = 0;
	  for(typename Partner_labels_forest::Descendant_primitive_labels_iterator 
		it = this->m_partner_forest.primitive_labels_begin(partner);
	      it != this->m_partner_forest.primitive_labels_end(partner); it++)
	    area += (*this)(*it);
	  return area;
	}
    }
  
    template <class ParticleWithSystemLabelTraits, class FT>
    FT
    T_Buried_surface_area_with_labels<ParticleWithSystemLabelTraits, FT>::
    compute_buried_surface_area(Partner_label partner, 
				Union_of_balls_surface_volume_3& volume_partner, 
				const Particles_map& particles_map_partner) // xfc const
    {
      FT area = 0;
      for(typename Alpha_complex::Finite_vertices_iterator 
	    it = volume_partner.get_alpha_complex().finite_vertices_begin(); 
	  it != volume_partner.get_alpha_complex().finite_vertices_end(); it++)
	if((*it).get_particle().is_partner() && (*it).get_particle().get_partner_label() == partner)
	  {
	    Particle_vertex_handle v = it;
	    assert(particles_map_partner.find(v) != particles_map_partner.end());
	    Particle_vertex_handle v_all = particles_map_partner.find(v)->second;
	    area += volume_partner.area(v) - this->m_volume->area(v_all);

	    // xfc
	    // Alpha_complex_of_molecullar_model
	    // Models/ParticleTraits/include/SBL/Models/Atom_with_flat_info_traits.hpp
	    // nb: Atom_with_flat_info is also serialized, see eg "ack residue_name --type=cpp |ack make_nvp
	    typename Alpha_complex::Alpha_complex_of_molecular_model_traits::Particle_type pt = v->get_particle();
	    unsigned atom_serial_number = atom_serial_number = pt.atom_serial_number();
	    unsigned resid              = pt.residue_sequence_number();
	    char chainid = pt.chain_identifier();
	    
	    double area = CGAL::to_double( volume_partner.area(v) - this->m_volume->area(v_all) );
	    if (area>0.)//xfc todo use correct predicate
	      m_bsa_per_particle.push_back( BSA_record_per_particle(partner, atom_serial_number, resid, chainid, area) );
	  }
      
      CGAL::Uncertain<bool> b(area >= 0);
      if(!b.is_certain() || !b)
	area = 0;
      return area;
    }
  
    template <class ParticleWithSystemLabelTraits, class FT>
    void
    T_Buried_surface_area_with_labels<ParticleWithSystemLabelTraits, FT>::
    build_for_partner(Partner_label partner)
    {

      //Compute the alpha complex of all particles labeled partner.
      Triangulation T_partner;
      Particles_map particles_map_partner;
      for(typename Alpha_complex::Finite_vertices_iterator it = this->m_alpha_complex->finite_vertices_begin();
	  it != this->m_alpha_complex->finite_vertices_end(); it++)
	if((*it).get_particle().is_partner() &&  ((*it).get_particle().get_partner_label() == partner ||
				   this->m_partner_forest.is_ancestor(partner, (*it).get_particle().get_partner_label())))
	  {
	    Particle_vertex_handle v = T_partner.insert((*it).get_particle());
	    v->get_particle().set_partner_label((*it).get_particle().get_partner_label());
	    particles_map_partner.insert(std::make_pair(v, it));
	  }
      //case of a mediator that is not interfacial: we add these
      //mediators to the partner since it does not count for the bsa
	else if((*it).get_particle().is_mediator())
	  {
	    Particle_vertex_handle u = it;
	    std::vector<typename Alpha_complex::Edge> edges;
	    this->m_alpha_complex->incident_edges(u, std::back_inserter(edges));
	    bool is_adjacent_partner = false;
	    bool is_adjacent_other_partner = false;
	    for(unsigned i = 0; i < edges.size() && (!is_adjacent_partner || !is_adjacent_other_partner); i++)
	      if(this->m_alpha_complex->classify(edges[i]) != Alpha_complex::EXTERIOR)
		{
		  Particle_vertex_handle v = edges[i].first->vertex(edges[i].second);
		  if(v == u)
		    v = edges[i].first->vertex(edges[i].third);
		
		  if(v->get_particle().is_partner() && (v->get_particle().get_partner_label() == partner ||
					 this->m_partner_forest.is_ancestor(partner, v->get_particle().get_partner_label())))
		    is_adjacent_partner = true;
		  if(v->get_particle().is_partner() && (v->get_particle().get_partner_label() != partner &&
					 !this->m_partner_forest.is_ancestor(partner, v->get_particle().get_partner_label())))
		    is_adjacent_other_partner = true;
		}
	    if(is_adjacent_partner && !is_adjacent_other_partner)
	      {
		Particle_vertex_handle v = T_partner.insert((*it).get_particle());
		v->get_particle().set_mediator_label((*it).get_particle().get_mediator_label());
	      }
	  }
      //case of extra particle: we add these particles to the partner
      //since it does not count for the bsa
	else if((*it).get_particle().is_extra())
	  {
	    Particle_vertex_handle v = T_partner.insert((*it).get_particle());
	    v->get_particle().set_extra_label((*it).get_particle().get_extra_label());
	  }

      Alpha_complex alpha_complex_partner(T_partner, this->m_alpha_complex->get_alpha());
      Union_of_balls_surface_volume_3 volume_partner(alpha_complex_partner);

      //For each primitive label having partner as ancestor, compute its bsa.
      for(typename Partner_labels_forest::Descendant_primitive_labels_iterator 
	    it = this->m_partner_forest.primitive_labels_begin(partner);
	  it != this->m_partner_forest.primitive_labels_end(partner); it++)
	this->m_partner_surfaces.insert(std::make_pair(*it, this->compute_buried_surface_area(*it, volume_partner, particles_map_partner)));
    }

    template <class ParticleWithSystemLabelTraits, class FT>
    void
    T_Buried_surface_area_with_labels<ParticleWithSystemLabelTraits, FT>::
    build(void)
    {
      //For any partner's label that is root of its tree, compute the bsa of all its descendant primitive labels.
      for(typename Partner_labels_forest::Labels_iterator 
	    it = this->m_partner_forest.labels_begin(); it != this->m_partner_forest.labels_end(); it++)
	if(*it == Partner_labels_traits::get_parent_of(*it))
	  this->build_for_partner(*it);
    }

    template <class ParticleWithSystemLabelTraits, class FT>
    T_Buried_surface_area_without_label<ParticleWithSystemLabelTraits, FT>::
    T_Buried_surface_area_without_label(Alpha_complex& alpha_complex)
      : m_alpha_complex(&alpha_complex),
	m_volume(new Union_of_balls_surface_volume_3(alpha_complex)),
	m_is_internal_alpha_complex(false)
    {
    }

    template <class ParticleTraits, class FT>
    template<class InputIterator>
    T_Buried_surface_area_without_label<ParticleTraits, FT>::
    T_Buried_surface_area_without_label(InputIterator begin, InputIterator end, 
					const typename Alpha_complex::FT& alpha)
      : m_alpha_complex(NULL),
	m_volume(NULL),
	m_is_internal_alpha_complex(true)
    {
      Triangulation T;
      for(InputIterator it = begin; it != end; it++)
	T.insert(*it);
      this->m_alpha_complex = new Alpha_complex(T, alpha);
      this->m_volume = new Union_of_balls_surface_volume_3(*this->m_alpha_complex);
    }

    template <class ParticleTraits, class FT>
    T_Buried_surface_area_without_label<ParticleTraits, FT>::
    ~T_Buried_surface_area_without_label(void)
    {
      if(this->m_is_internal_alpha_complex)
	  delete this->m_alpha_complex;
      if(this->m_volume != NULL)
	delete this->m_volume;
      this->m_alpha_complex = NULL;
      this->m_volume = NULL;
    }  
  
    template <class ParticleTraits, class FT>
    template <class IsInPartner>
    FT
    T_Buried_surface_area_without_label<ParticleTraits, FT>::
    operator()(const IsInPartner& is_in_partner)const
    {
      return this->compute_buried_surface_area(is_in_partner);
    }
  
    template <class ParticleTraits, class FT>
    template <class IsInPartner>
    FT
    T_Buried_surface_area_without_label<ParticleTraits, FT>::
    compute_buried_surface_area(const IsInPartner& is_in_partner)const
    {
      Triangulation T_partner;
      Particles_map particles_map_partner;

      for(typename Alpha_complex::Finite_vertices_iterator it = this->m_alpha_complex->finite_vertices_begin();
	  it != this->m_alpha_complex->finite_vertices_end(); it++)
	if((*it).has_particle())
	  if(is_in_partner((*it).get_particle()))
	    {
	      Particle_vertex_handle v = T_partner.insert((*it).get_particle());
	      particles_map_partner.insert(std::make_pair(v, it));
	    }

      Alpha_complex alpha_complex_partner(T_partner, this->m_alpha_complex->get_alpha());
      if(alpha_complex_partner.number_of_vertices() == 0)
	return 0;
	
      Union_of_balls_surface_volume_3 volume_partner(alpha_complex_partner);

      FT area = 0;
      for(typename Alpha_complex::Finite_vertices_iterator 
	    it = volume_partner.get_alpha_complex().finite_vertices_begin(); 
	  it != volume_partner.get_alpha_complex().finite_vertices_end(); it++)
	{
	  Particle_vertex_handle v = it;
	  assert(particles_map_partner.find(v) != particles_map_partner.end());
	  Particle_vertex_handle v_all = particles_map_partner.find(v)->second;
	  CGAL::Uncertain<bool> b = volume_partner.area(v) >= this->m_volume->area(v_all);
	  assert(!b.is_certain() || b);
	  area += volume_partner.area(v) - this->m_volume->area(v_all);
	}
	
    
      CGAL::Uncertain<bool> b(area >= 0);
      if(!b.is_certain() || !b)
	area = 0;
      return area;
    }
  
  };//end namespace CSB
  
}//end namespace SBL

#endif

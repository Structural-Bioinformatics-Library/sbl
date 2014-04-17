#ifndef _SBL_CSB_BURIED_SURFACE_AREA_HPP_
#define _SBL_CSB_BURIED_SURFACE_AREA_HPP_

/** \file Buried_surface_area.hpp
   \brief Model of Distances for defining a distance between conformations.
   \author F. Cazals
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  
*/


#ifndef _SBL_CSB_MOLECULAR_STRUCTURE_TRAITS_HPP_
#include <SBL/CSB/Molecular_structure_traits.hpp>
#endif

#ifndef _SBL_GT_UNION_OF_BALLS_VOLUME_3_HPP_
#include <SBL/GT/Union_of_balls_volume_3.hpp>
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

namespace SBL
{

  namespace CSB
  {

    //List of classes 
    template <class ParticleTraits, class FT>
    struct T_Buried_surface_area_without_label;
    template <class ParticleWithSystemLabelTraits, class FT>
    struct T_Buried_surface_area_with_labels;

    /**
       \addPackageComponent{Buried_surface_area,

       \struct T_Buried_surface_area_with_labels

       \brief Compute the buried surface area of two given partners


       }
    */
    template <class ParticleWithSystemLabelTraits, class FT = CGAL::Interval_nt<false> >
    struct T_Buried_surface_area_with_labels
    {

    public:
    
      typedef T_Buried_surface_area_with_labels<ParticleWithSystemLabelTraits, FT>          Self;

      typedef T_Molecular_structure_traits<ParticleWithSystemLabelTraits>       Molecular_structure_traits;

      typedef typename Molecular_structure_traits::Partner_labels_traits        Partner_labels_traits;

      typedef typename Partner_labels_traits::Label                             Partner_label;

    private:

      typedef typename Molecular_structure_traits::Partner_labels_forest        Partner_labels_forest;

      typedef typename Molecular_structure_traits::Molecular_structure          Alpha_complex;

      typedef typename Molecular_structure_traits::Particle                     Particle;

      typedef typename Molecular_structure_traits::Particle_handle              Particle_handle;

      typedef typename Alpha_complex::Triangulation_of_molecular_model          Triangulation;

      typedef CGAL::Algebraic_kernel_for_spheres_2_3<FT>                        Algebraic_kernel_for_spheres_2_3;

      typedef CGAL::Spherical_kernel_3<CGAL::Simple_cartesian<FT>,
				       Algebraic_kernel_for_spheres_2_3>        SphericalKernel3;

      typedef GT::T_Union_of_balls_volume_3<Alpha_complex, SphericalKernel3>    Union_of_balls_volume_3;

      struct Is_less_particle
      {
	inline bool operator()(Particle_handle p, Particle_handle q)const
	{
	  return *p < *q;
	}
      };

      typedef std::map<Partner_label, FT>                                       Partner_surfaces_map;

      typedef std::map<Particle_handle, Particle_handle, Is_less_particle>     Particles_map;

    private:

      Partner_labels_forest      m_partner_forest;
      
      typename Alpha_complex::FT m_added_weight;
    
      Alpha_complex*             m_alpha_complex;

      Union_of_balls_volume_3*   m_volume;

      bool                       m_is_internal_alpha_complex;

      Partner_surfaces_map       m_partner_surfaces;

    public:

      inline T_Buried_surface_area_with_labels(Alpha_complex& alpha_complex);

      template<class InputIterator>
      inline T_Buried_surface_area_with_labels(InputIterator begin, InputIterator end, const typename Alpha_complex::FT& added_weight = 0, const typename Alpha_complex::FT& alpha = 0);

      inline ~T_Buried_surface_area_with_labels(void);

    public: 

      inline FT operator()(Partner_label partner)const;

    private:

      inline FT compute_buried_surface_area(Partner_label partner,
					    Union_of_balls_volume_3& volume_partner, 
					    const Particles_map& particles_map_partner)const;

      inline void build_for_partner(Partner_label partner);

      inline void build(void);
  
    };//end struct T_Buried_surface_area_with_labels

    /**
       \addPackageComponent{Buried_surface_area,

       \struct T_Buried_surface_area_without_label

       \brief Compute the buried surface area of two given partners


       }
    */
    template <class ParticleTraits, class FT = CGAL::Interval_nt<false> >
    struct T_Buried_surface_area_without_label
    {

    public:
    
      typedef T_Buried_surface_area_without_label<ParticleTraits, FT>          Self;

      typedef T_Alpha_complex_of_molecular_model<ParticleTraits>               Alpha_complex;

    private:

      typedef typename Alpha_complex::Particle_handle                           Particle_handle;

      typedef typename Alpha_complex::Triangulation_of_molecular_model          Triangulation;

      typedef CGAL::Algebraic_kernel_for_spheres_2_3<FT>                        Algebraic_kernel_for_spheres_2_3;

      typedef CGAL::Spherical_kernel_3<CGAL::Simple_cartesian<FT>,
				       Algebraic_kernel_for_spheres_2_3>        SphericalKernel3;

      typedef GT::T_Union_of_balls_volume_3<Alpha_complex, SphericalKernel3>    Union_of_balls_volume_3;

      struct Is_less_particle
      {
	inline bool operator()(Particle_handle p, Particle_handle q)const
	{
	  return *p < *q;
	}
      };

      typedef std::map<Particle_handle, Particle_handle, Is_less_particle>     Particles_map;

    private:
      
      typename Alpha_complex::FT m_added_weight;
    
      Alpha_complex*             m_alpha_complex;

      Union_of_balls_volume_3*   m_volume;

      bool                       m_is_internal_alpha_complex;

    public:

      inline T_Buried_surface_area_without_label(Alpha_complex& alpha_complex);

      template<class InputIterator>
      inline T_Buried_surface_area_without_label(InputIterator begin, InputIterator end, const typename Alpha_complex::FT& added_weight = 0, const typename Alpha_complex::FT& alpha = 0);

      inline ~T_Buried_surface_area_without_label(void);

    public: 

      template <class IsInPartner>
      inline FT operator()(const IsInPartner& is_in_partner = IsInPartner())const;

    private:

      template <class IsInPartner>
      inline FT compute_buried_surface_area(const IsInPartner& is_in_partner = IsInPartner())const;
  
    };//end struct T_Buried_surface_area_without_label

    //Implementation

    template <class ParticleWithSystemLabelTraits, class FT>
    T_Buried_surface_area_with_labels<ParticleWithSystemLabelTraits, FT>::
    T_Buried_surface_area_with_labels(Alpha_complex& alpha_complex)
      : m_alpha_complex(&alpha_complex),
	m_volume(alpha_complex),
	m_is_internal_alpha_complex(false)
    {
      this->build();
    }

    template <class ParticleWithSystemLabelTraits, class FT>
    template<class InputIterator>
    T_Buried_surface_area_with_labels<ParticleWithSystemLabelTraits, FT>::
    T_Buried_surface_area_with_labels(InputIterator begin, InputIterator end, 
				      const typename Alpha_complex::FT& added_weight, 
				      const typename Alpha_complex::FT& alpha)
      : m_alpha_complex(NULL),
	m_volume(NULL),
	m_is_internal_alpha_complex(true),
	m_added_weight(added_weight)
    {
      Triangulation T;
      for(InputIterator it = begin; it != end; it++)
	T.insert(*it, added_weight);
      this->m_alpha_complex = new Alpha_complex(T, alpha);
      this->m_volume = new Union_of_balls_volume_3(*this->m_alpha_complex);
      this->build();
    }

    template <class ParticleWithSystemLabelTraits, class FT>
    T_Buried_surface_area_with_labels<ParticleWithSystemLabelTraits, FT>::
    ~T_Buried_surface_area_with_labels(void)
    {
      if(this->m_is_internal_alpha_complex)
	{
	  delete this->m_alpha_complex;
	  delete this->m_volume;
	}
      this->m_alpha_complex = NULL;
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
				Union_of_balls_volume_3& volume_partner, 
				const Particles_map& particles_map_partner)const
    {
      FT area = 0;
      FT area_partner = 0;
      FT area_total = 0;
      for(typename Alpha_complex::Finite_vertices_iterator 
	    it = volume_partner.get_alpha_complex().finite_vertices_begin(); 
	  it != volume_partner.get_alpha_complex().finite_vertices_end(); it++)
	if((*it).is_partner() && (*it).get_partner_label() == partner)
	  {
	    Particle_handle v = it;
	    assert(particles_map_partner.find(v) != particles_map_partner.end());
	    Particle_handle v_all = particles_map_partner.find(v)->second;
	    area_partner += volume_partner.area(v);
	    area_total += this->m_volume->area(v_all);
	    area += volume_partner.area(v) - this->m_volume->area(v_all);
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
	if((*it).is_partner() &&  ((*it).get_partner_label() == partner or
				   this->m_partner_forest.is_ancestor(partner, (*it).get_partner_label())))
	  {
	    Particle_handle v = T_partner.insert(*it, this->m_added_weight);
	    particles_map_partner.insert(std::make_pair(v, it));
	  }
      //case of a mediator that is not interfacial: we add these
      //mediators to the partner since it does not count for the bsa
	else if((*it).is_mediator())
	  {
	    Particle_handle u = it;
	    std::vector<typename Alpha_complex::Edge> edges;
	    this->m_alpha_complex->incident_edges(u, std::back_inserter(edges));
	    bool is_adjacent_partner = false;
	    bool is_adjacent_other_partner = false;
	    for(unsigned i = 0; i < edges.size() && (!is_adjacent_partner || !is_adjacent_other_partner); i++)
	      if(this->m_alpha_complex->classify(edges[i]) != Alpha_complex::EXTERIOR)
		{
		  Particle_handle v = edges[i].first->vertex(edges[i].second);
		  if(*v == *u)
		    v = edges[i].first->vertex(edges[i].third);
		
		  if(v->is_partner() && (v->get_partner_label() == partner ||
					 this->m_partner_forest.is_ancestor(partner, v->get_partner_label())))
		    is_adjacent_partner = true;
		  if(v->is_partner() && (v->get_partner_label() != partner &&
					 !this->m_partner_forest.is_ancestor(partner, v->get_partner_label())))
		    is_adjacent_other_partner = true;
		}
	    if(!is_adjacent_partner || !is_adjacent_other_partner)
	      T_partner.insert(*it, this->m_added_weight);
	  }
      //case of extra particle: we add these particles to the partner
      //since it does not count for the bsa
	else if((*it).is_extra())
	  T_partner.insert(*it, this->m_added_weight);

      Alpha_complex alpha_complex_partner(T_partner, this->m_alpha_complex->get_alpha());
      Union_of_balls_volume_3 volume_partner(alpha_complex_partner);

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
	m_volume(alpha_complex),
	m_is_internal_alpha_complex(false)
    {
      this->build();
    }

    template <class ParticleTraits, class FT>
    template<class InputIterator>
    T_Buried_surface_area_without_label<ParticleTraits, FT>::
    T_Buried_surface_area_without_label(InputIterator begin, InputIterator end, 
					const typename Alpha_complex::FT& added_weight, 
					const typename Alpha_complex::FT& alpha)
      : m_alpha_complex(NULL),
	m_volume(NULL),
	m_is_internal_alpha_complex(true),
	m_added_weight(added_weight)
    {
      Triangulation T;
      for(InputIterator it = begin; it != end; it++)
	T.insert(*it, added_weight);
      this->m_alpha_complex = new Alpha_complex(T, alpha);
      this->m_volume = new Union_of_balls_volume_3(*this->m_alpha_complex);
    }

    template <class ParticleTraits, class FT>
    T_Buried_surface_area_without_label<ParticleTraits, FT>::
    ~T_Buried_surface_area_without_label(void)
    {
      if(this->m_is_internal_alpha_complex)
	{
	  delete this->m_alpha_complex;
	  delete this->m_volume;
	}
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
	if(is_in_partner(it))
	  {
	    Particle_handle v = T_partner.insert(*it, this->m_added_weight);
	    particles_map_partner.insert(std::make_pair(v, it));
	  }

      Alpha_complex alpha_complex_partner(T_partner, this->m_alpha_complex->get_alpha());
      Union_of_balls_volume_3 volume_partner(alpha_complex_partner);

      FT area = 0;
      FT area_partner = 0;
      FT area_total = 0;
      for(typename Alpha_complex::Finite_vertices_iterator 
	    it = volume_partner.get_alpha_complex().finite_vertices_begin(); 
	  it != volume_partner.get_alpha_complex().finite_vertices_end(); it++)
	{
	  Particle_handle v = it;
	  assert(particles_map_partner.find(v) != particles_map_partner.end());
	  Particle_handle v_all = particles_map_partner.find(v)->second;
	  area_partner += volume_partner.area(v);
	  area_total += this->m_volume->area(v_all);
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

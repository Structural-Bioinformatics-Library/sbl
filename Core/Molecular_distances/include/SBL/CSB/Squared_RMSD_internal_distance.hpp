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
#ifndef _SBL_CSB_SQUARED_RMSD_INTERNAL_DISTANCE_HPP_
#define _SBL_CSB_SQUARED_RMSD_INTERNAL_DISTANCE_HPP_

/** \file Squared_RMSD_internal_distance.hpp
   \brief Model of Distance for defining a distance between conformations.
   \author T. Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  
*/

#ifndef _SBL_CSB_MOLECULAR_ALIGNMENT_DEFAULT_HPP_
#include <SBL/CSB/Molecular_alignment_default.hpp>
#endif

#ifndef _SBL_CSB_GET_PARTICLE_DEFAULT_HPP_
#include <SBL/CSB/Get_particle_default.hpp>
#endif

#ifndef _CGAL_UTILITY_H_
#define _CGAL_UTILITY_H_
#include <CGAL/utility.h>
#endif

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_HPP_
#include <SBL/Models/Conformation_traits.hpp>
#endif

namespace SBL
{

  namespace CSB
  {

    //List of classes 
    template <class Conformation, class InternalDistance, class GetParticle, class MolecularAlignment>
    class T_Squared_RMSD_internal_distance;

    /**
       \sbl_add_package_main_class{Molecular_distances, T_Squared_RMSD_internal_distance,
       Model of Distance for defining distance between two conformations,

       NT: should be (double\, float\, or even complex)


       }
    */
    template <class Conformation, class InternalDistance, 
	      class GetParticle = T_Get_particle_default<Conformation, typename InternalDistance::Point>, 
	      class MolecularAlignment = Molecular_alignment_default>
    class T_Squared_RMSD_internal_distance
    {

    public:
    
      typedef T_Squared_RMSD_internal_distance<Conformation, InternalDistance, 
					       GetParticle, MolecularAlignment>            Self;

      typedef Conformation                                                                 Point;

      typedef SBL::Models::T_Conformation_traits<Point>                                    Conformation_traits;

      typedef typename InternalDistance::FT                                                FT;

    private:

      typedef typename InternalDistance::Point                                             Particle_rep;

    private:

      MolecularAlignment*              m_alignment;

      bool                             m_is_internal_alignment;

      InternalDistance*                m_internal_distance;

      bool                             m_is_internal_internal_distance;

      GetParticle*                     m_get_particle;

      bool                             m_is_internal_get_particle;

    public: 

      inline T_Squared_RMSD_internal_distance(void);

      inline ~T_Squared_RMSD_internal_distance(void);

    public: 

      void set_internal_distance(InternalDistance& internal_distance);

      void set_alignment(MolecularAlignment& alignment);

      void set_get_particle(GetParticle& get_particle);

    public: 

      inline FT operator()(const Conformation& p, const Conformation& q)const;

      template <class OutputIterator>
      inline OutputIterator internal_distances(const Conformation& p, OutputIterator out)const;
  
    };//end class T_Squared_RMSD_internal_distance

    //Implementation
  
    template <class Conformation, class InternalDistance, class GetParticle, class MolecularAlignment>
    T_Squared_RMSD_internal_distance<Conformation, InternalDistance, GetParticle, MolecularAlignment>::
    T_Squared_RMSD_internal_distance(void)
      : m_alignment(new MolecularAlignment()),
	m_is_internal_alignment(true),
	m_internal_distance(new InternalDistance()),
	m_is_internal_internal_distance(true),
	m_get_particle(new GetParticle()),
	m_is_internal_get_particle(true)
    {
    }
  
    template <class Conformation, class InternalDistance, class GetParticle, class MolecularAlignment>
    T_Squared_RMSD_internal_distance<Conformation, InternalDistance, GetParticle, MolecularAlignment>::
    ~T_Squared_RMSD_internal_distance(void)
    {
      if(this->m_is_internal_alignment)
	delete this->m_alignment; 
      this->m_alignment = NULL;

      if(this->m_is_internal_internal_distance)
	delete this->m_internal_distance; 
      this->m_internal_distance = NULL;

      if(this->m_is_internal_get_particle)
	delete this->m_get_particle; 
      this->m_get_particle = NULL;
    }
  
    template <class Conformation, class InternalDistance, class GetParticle, class MolecularAlignment>
    void
    T_Squared_RMSD_internal_distance<Conformation, InternalDistance, GetParticle, MolecularAlignment>::
    set_internal_distance(InternalDistance& internal_distance)
    {
      if(this->m_is_internal_internal_distance)
	{
	  delete this->m_internal_distance;
	  this->m_is_internal_internal_distance = false;
	}
      this->m_internal_distance = internal_distance;
    }
  
    template <class Conformation, class InternalDistance, class GetParticle, class MolecularAlignment>
    void
    T_Squared_RMSD_internal_distance<Conformation, InternalDistance, GetParticle, MolecularAlignment>::
    set_alignment(MolecularAlignment& alignment)
    {
      if(this->m_is_internal_alignment)
	{
	  delete this->m_alignment;
	  this->m_is_internal_alignment = false;
	}
      this->m_alignment = alignment;
    }
  
    template <class Conformation, class InternalDistance, class GetParticle, class MolecularAlignment>
    void
    T_Squared_RMSD_internal_distance<Conformation, InternalDistance, GetParticle, MolecularAlignment>::
    set_get_particle(GetParticle& get_particle)
    {
      if(this->m_is_internal_get_particle)
	{
	  delete this->m_get_particle;
	  this->m_is_internal_get_particle = false;
	}
      this->m_get_particle = get_particle;
    }
  
    template <class Conformation, class InternalDistance, class GetParticle, class MolecularAlignment>
    typename T_Squared_RMSD_internal_distance<Conformation, InternalDistance, GetParticle, MolecularAlignment>::FT
    T_Squared_RMSD_internal_distance<Conformation, InternalDistance, GetParticle, MolecularAlignment>::
    operator()(const Conformation& p, const Conformation& q)const
    {
      assert(Conformation_traits::dimension(p) == Conformation_traits::dimension(q));
      assert(Conformation_traits::dimension(p) % 3 == 0);
    
      std::size_t n = Conformation_traits::dimension(p) / 3;

      std::vector<Particle_rep> points_1(n);
      for(std::size_t i = 0; i < n; i++)
	points_1[i] = (*this->m_get_particle)(p, i);
    
      std::vector<Particle_rep> points_2(n);
      for(std::size_t i = 0; i < n; i++)
	points_2[(*this->m_alignment)(i)] = (*this->m_get_particle)(q, i);

      
      FT dist_cumul = 0;
      for(std::size_t i = 0; i < n; i++)
	for(std::size_t j = 0; j < n; j++)
	  {
	    FT dist = 
	      (*this->m_internal_distance)(points_1[i], points_1[j]) - 
	      (*this->m_internal_distance)(points_2[i], points_2[j]);
	    dist_cumul += dist*dist;	      
	  }
      
      return 2*dist_cumul/(n*(n-1));
    }
  
    template <class Conformation, class InternalDistance, class GetParticle, class MolecularAlignment>
    template <class OutputIterator>
    OutputIterator
    T_Squared_RMSD_internal_distance<Conformation, InternalDistance, GetParticle, MolecularAlignment>::
    internal_distances(const Conformation& p, OutputIterator out)const
    {
      assert(Conformation_traits::dimension(p) % 3 == 0);
    
      std::size_t n = Conformation_traits::dimension(p) / 3;

      for(std::size_t i = 0; i < n; i++)
	for(std::size_t j = 0; j < n; j++)
	  *out = (*this->m_internal_distance)((*this->m_get_particle)(p, i), (*this->m_get_particle)(p, j));
      
      return out;
    }
  
  }//end namespace CSB
  
}//end namespace SBL



#endif

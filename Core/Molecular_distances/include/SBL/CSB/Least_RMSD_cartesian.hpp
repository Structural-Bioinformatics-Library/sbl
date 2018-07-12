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
#ifndef _SBL_CSB_LEAST_RMSD_CARTESIAN_HPP_
#define _SBL_CSB_LEAST_RMSD_CARTESIAN_HPP_

/** \file Least_RMSD_cartesian.hpp
   \brief Model of Distances for defining a distance between conformations.
   \author F. Cazals
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  
*/

#ifndef _SBL_GT_POINT_CLOUD_RIGID_REGISTRATION_3_HPP_
#include <SBL/GT/Point_cloud_rigid_registration_3.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_ALIGNMENT_DEFAULT_HPP_
#include <SBL/CSB/Molecular_alignment_default.hpp>
#endif

#ifndef _SBL_CSB_GET_PARTICLE_DEFAULT_HPP_
#include <SBL/CSB/Get_particle_default.hpp>
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_HPP_
#include <SBL/Models/Conformation_traits.hpp>
#endif

namespace SBL
{

  namespace CSB
  {

    //List of classes 
    template <class Conformation, class GetParticle, class MolecularAlignment>
    class T_Least_RMSD_cartesian;
    template <class Conformation, class GetParticle, class MolecularAlignment>
    class T_Least_RMSD_cartesian_with_chirality;

    /**
       \sbl_add_package_main_class{Molecular_distances, T_Least_RMSD_cartesian,
       Model of Distances for defining distance between two conformations,

       \details

       NT: should be (double\, float\, or even complex)


       }
    */
    template <class Conformation, 
	      class GetParticle = T_Get_particle_default<Conformation, CGAL::Cartesian<double>::Point_3 >,
	      class MolecularAlignment = Molecular_alignment_default>
    class T_Least_RMSD_cartesian
    {

    public:
    
      typedef T_Least_RMSD_cartesian<Conformation, GetParticle, MolecularAlignment>     Self;

      typedef Conformation                                                              Point;

      typedef SBL::Models::T_Conformation_traits<Point>                                 Conformation_traits;

      typedef typename Conformation_traits::FT                                          FT;

      typedef typename GetParticle::Particle_rep                                        Particle_rep;

    private:

      typedef GT::T_Point_cloud_rigid_registration_3<FT>                                Point_cloud_rigid_registration_3;

      typedef typename Point_cloud_rigid_registration_3::Point_3                        Point_3;
      
    private:

      Point_cloud_rigid_registration_3 m_registration;

      MolecularAlignment*              m_alignment;

      bool                             m_is_internal_alignment;

      GetParticle*                     m_get_particle;

      bool                             m_is_internal_get_particle;

    public: 

      inline T_Least_RMSD_cartesian(void);

      inline T_Least_RMSD_cartesian(const Self& other);

      inline ~T_Least_RMSD_cartesian(void);

    public: 

      void set_alignment(MolecularAlignment& alignment);

      void set_get_particle(GetParticle& get_particle);

    public: 

      inline FT operator()(const Conformation& p, const Conformation& q);
  
    };//end class T_Least_RMSD_cartesian

    /**
       \sbl_add_package_main_class{Molecular_distances, T_Least_RMSD_cartesian_with_chirality,
       Model of Distances for defining distance between two conformations,

       \details 

       NT: should be (double\, float\, or even complex)


       }
    */
    template <class Conformation, 
	      class GetParticle = T_Get_particle_default<Conformation, CGAL::Cartesian<double>::Point_3 >,
	      class MolecularAlignment = Molecular_alignment_default>
    class T_Least_RMSD_cartesian_with_chirality : public T_Least_RMSD_cartesian<Conformation, GetParticle, MolecularAlignment>
    {

    public:
    
      typedef T_Least_RMSD_cartesian_with_chirality<Conformation, GetParticle, MolecularAlignment>     Self;
    
      typedef T_Least_RMSD_cartesian<Conformation, GetParticle, MolecularAlignment>                    Base;

      typedef typename Base::Point                                                                     Point;

      typedef typename Base::Conformation_traits                                                       Conformation_traits;

      typedef typename Base::FT                                                                        FT;

      inline FT operator()(const Conformation& p, const Conformation& q);
  
    };//end class T_Least_RMSD_cartesian_with_chirality

    //Implementation
  
    template <class Conformation, class GetParticle, class MolecularAlignment>
    T_Least_RMSD_cartesian<Conformation, GetParticle, MolecularAlignment>::
    T_Least_RMSD_cartesian(void)
      : m_alignment(new MolecularAlignment()),
	m_is_internal_alignment(true),
	m_get_particle(new GetParticle()),
	m_is_internal_get_particle(true)
    {
    }
  
    template <class Conformation, class GetParticle, class MolecularAlignment>
    T_Least_RMSD_cartesian<Conformation, GetParticle, MolecularAlignment>::
    T_Least_RMSD_cartesian(const Self& other)
      : m_alignment(new MolecularAlignment()),
	m_is_internal_alignment(true),
	m_get_particle(new GetParticle()),
	m_is_internal_get_particle(true)
    {
    }
  
    template <class Conformation, class GetParticle, class MolecularAlignment>
    T_Least_RMSD_cartesian<Conformation, GetParticle, MolecularAlignment>::
    ~T_Least_RMSD_cartesian(void)
    {
      if(this->m_is_internal_alignment && this->m_alignment != NULL)
	delete this->m_alignment; 
      this->m_alignment = NULL;

      if(this->m_is_internal_get_particle && this->m_get_particle != NULL)
	delete this->m_get_particle; 
      this->m_get_particle = NULL;
    }
    
    template <class Conformation, class GetParticle, class MolecularAlignment>
    void
    T_Least_RMSD_cartesian<Conformation, GetParticle, MolecularAlignment>::
    set_alignment(MolecularAlignment& alignment)
    {
      if(this->m_is_internal_alignment)
	{
	  delete this->m_alignment;
	  this->m_is_internal_alignment = false;
	}
      this->m_alignment = alignment;
    }
  
    template <class Conformation, class GetParticle, class MolecularAlignment>
    void
    T_Least_RMSD_cartesian<Conformation, GetParticle, MolecularAlignment>::
    set_get_particle(GetParticle& get_particle)
    {
      if(this->m_is_internal_get_particle)
	{
	  delete this->m_get_particle;
	  this->m_is_internal_get_particle = false;
	}
      this->m_get_particle = get_particle;
    }
  
    template <class Conformation, class GetParticle, class MolecularAlignment>
    typename T_Least_RMSD_cartesian<Conformation, GetParticle, MolecularAlignment>::FT
    T_Least_RMSD_cartesian<Conformation, GetParticle, MolecularAlignment>::
    operator()(const Conformation& p, const Conformation& q)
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

      std::vector<Point_3> points_2_mapped;
      this->m_registration(points_1, points_2, std::back_inserter(points_2_mapped));
    
      FT d = 0;
      for(std::size_t i = 0; i < n; i++)
      	{
	  d += (points_1[i][0] - points_2_mapped[i].x())*(points_1[i][0] - points_2_mapped[i].x());
	  d += (points_1[i][1] - points_2_mapped[i].y())*(points_1[i][1] - points_2_mapped[i].y());
	  d += (points_1[i][2] - points_2_mapped[i].z())*(points_1[i][2] - points_2_mapped[i].z());
      	}
      
      return CGAL::sqrt(d/n);
	
    }
    
    template <class Conformation, class GetParticle, class MolecularAlignment>
    typename T_Least_RMSD_cartesian_with_chirality<Conformation, GetParticle, MolecularAlignment>::FT
    T_Least_RMSD_cartesian_with_chirality<Conformation, GetParticle, MolecularAlignment>::
    operator()(const Conformation& p, const Conformation& q)
    {
      FT d = Base::operator()(p, q);

      std::vector<FT> coordinates;
      for(std::size_t i = 0; i < Conformation_traits::dimension(q); i++)
	coordinates.push_back(-Conformation_traits::at(q, i));
      Conformation q_mirror;
      Conformation_traits::build(coordinates.size(), coordinates.begin(), coordinates.end(), q_mirror);

      FT d_mirror = Base::operator()(p, q_mirror);

      return std::min(d, d_mirror);
    }
    
  }//end namespace CSB
  
}//end namespace SBL



#endif

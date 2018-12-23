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
//                 Romain Tetley <romain.tetley@inria.fr>
//                
//                
#ifndef _SBL_CSB_BINET_CAUCHY_KERNEL_HPP_
#define _SBL_CSB_BINET_CAUCHY_KERNEL_HPP_

/** \file Binet_Cauchy_kernel_score.hpp
   \brief Model of Distances for defining a distance between conformations based on a Binet Cauchy kernel.
   \author R. Tetley
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  
*/

// #ifndef _SBL_GT_POINT_CLOUD_RIGID_REGISTRATION_3_HPP_
// #include <SBL/GT/Point_cloud_rigid_registration_3.hpp>
// #endif

#ifndef _SBL_CSB_MOLECULAR_ALIGNMENT_DEFAULT_HPP_
#include <SBL/CSB/Molecular_alignment_default.hpp>
#endif

#ifndef _SBL_CSB_GET_PARTICLE_DEFAULT_HPP_
#include <SBL/CSB/Get_particle_default.hpp>
#endif

#ifndef _EIGEN3_EIGEN_CORE_H_
#define _EIGEN3_EIGEN_CORE_H_
#include <eigen3/Eigen/Core>
#endif

#ifndef _EIGEN3_EIGEN_LU_H_
#define _EIGEN3_EIGEN_LU_H_
#include <eigen3/Eigen/LU>  // for determinant
#endif

#ifndef _CGAL_CARTESIAN_H_
#define _CGAL_CARTESIAN_H_
#include <CGAL/Cartesian.h>
#endif

#ifndef _CGAL_CENTROID_H_
#define _CGAL_CENTROID_H_
#include <CGAL/centroid.h>
#endif



namespace SBL
{

  namespace CSB
  {

    //List of classes 
    template <class Conformation, class GetParticle, class MolecularAlignment>
    class T_Binet_Cauchy_kernel_score;

    /**
       \sbl_add_package_main_class{Molecular_distances, T_Binet_Cauchy_kernel_score,
       Model of Distances for defining distance between two conformations,

       \details

       NT: should be (double\, float\, or even complex)


       }
    */
    template <class Conformation, 
	      class GetParticle = T_Get_particle_default<Conformation, CGAL::Cartesian<double>::Point_3 >,
	      class MolecularAlignment = Molecular_alignment_default>
    class T_Binet_Cauchy_kernel_score
    {

    private:

      
      typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>         Matrix;


    public:
    
      typedef T_Binet_Cauchy_kernel_score<Conformation, GetParticle, MolecularAlignment>     Self;

      typedef Conformation                                                                   Point;

      typedef typename GetParticle::Particle_rep                                             Particle_rep;

      typedef typename GetParticle::FT                                                       FT;

    private:

      MolecularAlignment*              m_alignment;

      bool                             m_is_internal_alignment;

      GetParticle*                     m_get_particle;

      bool                             m_is_internal_get_particle;

    public: 

      inline T_Binet_Cauchy_kernel_score(void);

      inline T_Binet_Cauchy_kernel_score(const Self& other);

      inline ~T_Binet_Cauchy_kernel_score(void);

    public: 

      void set_alignment(MolecularAlignment& alignment);

      void set_get_particle(GetParticle& get_particle);

    public: 

      inline FT operator()(const Conformation& p, const Conformation& q)const;
  
    };//end class T_Binet_Cauchy_kernel_score

    //Implementation
  
    template <class Conformation, class GetParticle, class MolecularAlignment>
    T_Binet_Cauchy_kernel_score<Conformation, GetParticle, MolecularAlignment>::
    T_Binet_Cauchy_kernel_score(void)
      : m_alignment(new MolecularAlignment()),
	m_is_internal_alignment(true),
	m_get_particle(new GetParticle()),
	m_is_internal_get_particle(true)
    {
    }
  
    template <class Conformation, class GetParticle, class MolecularAlignment>
    T_Binet_Cauchy_kernel_score<Conformation, GetParticle, MolecularAlignment>::
    T_Binet_Cauchy_kernel_score(const Self& other)
      : m_alignment(new MolecularAlignment()),
	m_is_internal_alignment(true),
	m_get_particle(new GetParticle()),
	m_is_internal_get_particle(true)
    {
    }
  
    template <class Conformation, class GetParticle, class MolecularAlignment>
    T_Binet_Cauchy_kernel_score<Conformation, GetParticle, MolecularAlignment>::
    ~T_Binet_Cauchy_kernel_score(void)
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
    T_Binet_Cauchy_kernel_score<Conformation, GetParticle, MolecularAlignment>::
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
    T_Binet_Cauchy_kernel_score<Conformation, GetParticle, MolecularAlignment>::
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
    typename T_Binet_Cauchy_kernel_score<Conformation, GetParticle, MolecularAlignment>::FT
    T_Binet_Cauchy_kernel_score<Conformation, GetParticle, MolecularAlignment>::
    operator()(const Conformation& p, const Conformation& q)const
    {
      assert(p.dimension() == q.dimension());
      assert(p.dimension() % 3 == 0);
    
      unsigned n = p.dimension() / 3;

      std::vector<Particle_rep> points_1(n);
      for(unsigned i = 0; i < n; i++)
      	points_1[i] = (*this->m_get_particle)(p, i);
    
      std::vector<Particle_rep> points_2(n);
      for(unsigned i = 0; i < n; i++)
      	points_2[(*this->m_alignment)(i)] = (*this->m_get_particle)(q, i);

      unsigned dimension = points_1.front().dimension();
      
      Matrix X(points_1.size(), dimension);
      Matrix Y(points_2.size(), dimension);

      typename CGAL::Cartesian<double>::Point_3 c1 = CGAL::centroid(points_1.begin(), points_1.end());
      typename CGAL::Cartesian<double>::Point_3 c2 = CGAL::centroid(points_2.begin(), points_2.end());

      typename std::vector<Particle_rep>::const_iterator it_1 = points_1.begin(); 
      for(unsigned i = 0; it_1 != points_1.end() && i < points_1.size(); it_1++, i++)
	for(unsigned j = 0; j < dimension; j++)
	  X(i, j) = (*it_1)[j] - c1[j]; 

      typename std::vector<Particle_rep>::const_iterator it_2 = points_2.begin(); 
      for(unsigned i = 0; it_2 != points_2.end() && i < points_2.size(); it_2++, i++)
	for(unsigned j = 0; j < dimension; j++)
	  Y(i, j) = (*it_2)[j] - c2[j]; 

      Matrix XtY = X.transpose() * Y;
      Matrix XtX = X.transpose() * X;
      Matrix YtY = Y.transpose() * Y;

      FT d = (XtY.determinant())/(CGAL::sqrt(XtX.determinant() * YtY.determinant()));
      
      return d;
	
    }
        
  }//end namespace CSB
  
}//end namespace SBL



#endif

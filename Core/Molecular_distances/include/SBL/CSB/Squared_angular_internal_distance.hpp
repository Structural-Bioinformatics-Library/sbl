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
#ifndef _SBL_CSB_SQUARED_ANGULAR_INTERNAL_DISTANCE_HPP_
#define _SBL_CSB_SQUARED_ANGULAR_INTERNAL_DISTANCE_HPP_

/** \file Squared_angular_internal_distance.hpp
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

#ifndef _CGAL_NUMBER_TYPE_CONFIG_H_
#define _CGAL_NUMBER_TYPE_CONFIG_H_
#include <CGAL/number_type_config.h>
#endif

#ifndef _CGAL_NUMBER_UTILS_H_
#define _CGAL_NUMBER_UTILS_H_
#include <CGAL/number_utils.h>
#endif

#ifndef _CGAL_UTILITY_H_
#define _CGAL_UTILITY_H_
#include <CGAL/utility.h>
#endif

#ifndef _STL_CASSERT_
#define _STL_CASSERT_
#include <cassert>
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_HPP_
#include <SBL/Models/Conformation_traits.hpp>
#endif


namespace SBL
{

  namespace CSB
  {

    //List of classes 
    template <class Conformation, class NT, class MolecularAlignment>
    class T_Squared_angular_internal_distance;
    template <class Conformation, class NT, class MolecularAlignment>
    class T_Angular_internal_distance;

    /**
       \sbl_add_package_main_class{Molecular_distances, T_Squared_angular_internal_distance,
       Model of distance between angles of two conformations given with their internal coordinates,

       \details The smallest difference between aligned angles of the two
       conformations are computed\, and the squared distance is defined
       as the sum of the square of the differences.
       }
    */
    template <class Conformation, 
	      class NT = double,
	      class MolecularAlignment = Molecular_alignment_default>
    class T_Squared_angular_internal_distance
    {

    public:
    
      typedef T_Squared_angular_internal_distance<Conformation, NT, MolecularAlignment>            Self;

      typedef Conformation                                                                 Point;

      typedef SBL::Models::T_Conformation_traits<Point>                               Conformation_traits;

      typedef NT                                                                           FT;

    private:

      MolecularAlignment*              m_alignment;

      bool                             m_is_internal_alignment;

    public: 

      inline T_Squared_angular_internal_distance(void);

      inline ~T_Squared_angular_internal_distance(void);

    public: 

      void set_alignment(MolecularAlignment& alignment);

    public: 

      inline FT operator()(const Conformation& p, const Conformation& q)const;
  
    };//end class T_Squared_angular_internal_distance

    /**
       \sbl_add_package_main_class{Molecular_distances, T_Angular_internal_distance,
       Model of Distance between angles of two conformations given with their internal coordinates,

       \details Same as SBL::CSB::T_Squared_angular_internal_distance\, but return the square root.
       }
    */
    template <class Conformation, 
	      class NT = double,
	      class MolecularAlignment = Molecular_alignment_default>
    class T_Angular_internal_distance : public T_Squared_angular_internal_distance<Conformation, NT, MolecularAlignment>
    {

    public:
    
      typedef T_Angular_internal_distance<Conformation, NT, MolecularAlignment>            Self;

      typedef T_Squared_angular_internal_distance<Conformation, NT, MolecularAlignment>    Base;

    public: 

      inline NT operator()(const Conformation& p, const Conformation& q)const;
  
    };//end class T_Angular_internal_distance

    //Implementation
  
    template <class Conformation, class NT, class MolecularAlignment>
    T_Squared_angular_internal_distance<Conformation, NT, MolecularAlignment>::
    T_Squared_angular_internal_distance(void)
      : m_alignment(new MolecularAlignment()),
	m_is_internal_alignment(true)
    {
    }
  
    template <class Conformation, class NT, class MolecularAlignment>
    T_Squared_angular_internal_distance<Conformation, NT, MolecularAlignment>::
    ~T_Squared_angular_internal_distance(void)
    {
      if(this->m_is_internal_alignment)
	delete this->m_alignment; 
      this->m_alignment = NULL;
    }
  
    template <class Conformation, class NT, class MolecularAlignment>
    void
    T_Squared_angular_internal_distance<Conformation, NT, MolecularAlignment>::
    set_alignment(MolecularAlignment& alignment)
    {
      if(this->m_is_internal_alignment)
	{
	  delete this->m_alignment;
	  this->m_is_internal_alignment = false;
	}
      this->m_alignment = alignment;
    }
  
    template <class Conformation, class NT, class MolecularAlignment>
    NT
    T_Squared_angular_internal_distance<Conformation, NT, MolecularAlignment>::
    operator()(const Conformation& p, const Conformation& q)const
    {
      assert(Conformation_traits::dimension(p) == Conformation_traits::dimension(q));
    
      FT dist_cumul = 0;
      for(std::size_t i = 0; i < Conformation_traits::dimension(p); i++)
	{
	  FT dist =  Conformation_traits::at(p,i) -  Conformation_traits::at(q, (*this->m_alignment)(i));

	  //use modulo 2PI for setting the distance right in between -PI and PI
	  while(dist < -CGAL_PI)
	    dist += 2*CGAL_PI;
	  while(CGAL_PI < dist)
	    dist -= 2*CGAL_PI;

	  //Now, the distances are in between -PI and PI, the absolute
	  //value gives the shortest distance
	  
	  //we cumulate the squared distances
	  dist_cumul += dist*dist;
	}

      return dist_cumul;
    }
  
    template <class Conformation, class NT, class MolecularAlignment>
    NT
    T_Angular_internal_distance<Conformation, NT, MolecularAlignment>::
    operator()(const Conformation& p, const Conformation& q)const
    {
      return CGAL::sqrt(Base::operator()(p, q));
    }
  
  }//end namespace CSB
  
}//end namespace SBL



#endif

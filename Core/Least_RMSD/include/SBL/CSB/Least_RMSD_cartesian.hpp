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

namespace SBL
{

  namespace CSB
  {

    //List of classes 
    template <class Conformation, class NT>
    struct T_Least_RMSD_cartesian;

    /**
       \addPackageComponent{Least_RMSD,

       \struct T_Least_RMSD_cartesian

       \brief  Model of Distances for defining distance between two conformations

       NT: should be (double\, float\, or even complex)


       }
    */
    template <class Conformation, class NT = double>
    struct T_Least_RMSD_cartesian
    {

    public:
    
      typedef T_Least_RMSD_cartesian<Conformation, NT> Self;

      typedef Conformation                             Point;

      typedef NT                                       FT;

    private:

      typedef GT::T_Point_cloud_rigid_registration_3<FT> Point_cloud_rigid_registration_3;

    private:

      Point_cloud_rigid_registration_3 m_registration;

    public: 

      inline FT operator()(const Conformation& p, const Conformation& q)const;
  
    };//end struct T_Least_RMSD_cartesian

    //Implementation
  
    template <class Conformation, class NT>
    typename T_Least_RMSD_cartesian<Conformation, NT>::FT
    T_Least_RMSD_cartesian<Conformation, NT>::
    operator()(const Conformation& p, const Conformation& q)const
    {
      return this->m_registration(p.cartesian_begin(), p.cartesian_end(), 
				  q.cartesian_begin(), q.cartesian_end());
    }
  
  }//end namespace CSB
  
}//end namespace SBL



#endif

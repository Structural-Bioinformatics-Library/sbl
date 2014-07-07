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

namespace SBL
{

  namespace CSB
  {

    //List of classes 
    template <class Conformation, class MolecularAlignment, class NT>
    struct T_Least_RMSD_cartesian;

    /**
       \addPackageComponent{Molecular_distances,

       \struct T_Least_RMSD_cartesian

       \brief  Model of Distances for defining distance between two conformations

       NT: should be (double\, float\, or even complex)


       }
    */
    template <class Conformation, class MolecularAlignment = Molecular_alignment_default, class NT = double>
    struct T_Least_RMSD_cartesian
    {

    public:
    
      typedef T_Least_RMSD_cartesian<Conformation, MolecularAlignment, NT> Self;

      typedef Conformation                                                 Point;

      typedef NT                                                           FT;

    private:

      typedef typename CGAL::Cartesian<FT>::Point_3                        Point_3;

      typedef GT::T_Point_cloud_rigid_registration_3<FT>                   Point_cloud_rigid_registration_3;

    private:

      Point_cloud_rigid_registration_3 m_registration;

      MolecularAlignment*              m_alignment;

      bool                             m_is_internal_alignment;

    public: 

      inline T_Least_RMSD_cartesian(void);

      inline T_Least_RMSD_cartesian(MolecularAlignment& alignment);

      inline ~T_Least_RMSD_cartesian(void);

    public: 

      inline FT operator()(const Conformation& p, const Conformation& q)const;
  
    };//end struct T_Least_RMSD_cartesian

    //Implementation
  
    template <class Conformation, class MolecularAlignment, class NT>
    T_Least_RMSD_cartesian<Conformation, MolecularAlignment, NT>::
    T_Least_RMSD_cartesian(void)
      : m_alignment(new MolecularAlignment()),
	m_is_internal_alignment(true)
    {
    }
  
    template <class Conformation, class MolecularAlignment, class NT>
    T_Least_RMSD_cartesian<Conformation, MolecularAlignment, NT>::
    T_Least_RMSD_cartesian(MolecularAlignment& alignment)
      : m_alignment(&alignment),
	m_is_internal_alignment(false)
    {
    }
  
    template <class Conformation, class MolecularAlignment, class NT>
    T_Least_RMSD_cartesian<Conformation, MolecularAlignment, NT>::
    ~T_Least_RMSD_cartesian(void)
    {
      if(this->m_is_internal_alignment)
	delete this->m_alignment; 
      this->m_alignment = NULL;
    }
  
    template <class Conformation, class MolecularAlignment, class NT>
    typename T_Least_RMSD_cartesian<Conformation, MolecularAlignment, NT>::FT
    T_Least_RMSD_cartesian<Conformation, MolecularAlignment, NT>::
    operator()(const Conformation& p, const Conformation& q)const
    {
      assert(p.dimension() == q.dimension());
      assert(p.dimension() % 3 == 0);
    
      int n = p.dimension() / 3;

      std::vector<Point_3> points_1(n);
      for(unsigned i = 0; i < n; i++)
	points_1[i] = Point_3(p[i], p[i + 1], p[i + 2]);
    
      std::vector<Point_3> points_2(n);
      for(unsigned i = 0; i < n; i++)
	points_2[(*this->m_alignment)(i)] = Point_3(q[i], q[i + 1], q[i + 2]);

      return this->m_registration(points_1, points_2);
    }
  
  }//end namespace CSB
  
}//end namespace SBL



#endif

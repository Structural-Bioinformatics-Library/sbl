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

#ifndef _CGAL_UTILITY_H_
#define _CGAL_UTILITY_H_
#include <CGAL/utility.h>
#endif

namespace SBL
{

  namespace CSB
  {

    //List of classes 
    template <class Conformation, class InternalDistance, class MolecularAlignment>
    struct T_Squared_RMSD_internal_distance;

    /**
       \addPackageComponent{Molecular_distances,

       \struct T_Squared_RMSD_internal_distance

       \brief  Model of Distance for defining distance between two conformations

       NT: should be (double\, float\, or even complex)


       }
    */
    template <class Conformation, class InternalDistance, class MolecularAlignment = Molecular_alignment_default>
    struct T_Squared_RMSD_internal_distance
    {

    public:
    
      typedef T_Squared_RMSD_internal_distance<Conformation, InternalDistance, MolecularAlignment> Self;

      typedef Conformation                                                                 Point;

      typedef typename InternalDistance::FT                                                FT;

    private:

      typedef typename InternalDistance::Point                                             Point_3;

    private:

      InternalDistance*                m_internal_distance;

      bool                             m_is_internal_internal_distance;

      MolecularAlignment*              m_alignment;

      bool                             m_is_internal_alignment;

    public: 

      inline T_Squared_RMSD_internal_distance(void);

      inline T_Squared_RMSD_internal_distance(MolecularAlignment& alignment);

      inline T_Squared_RMSD_internal_distance(InternalDistance& internal_distance);

      inline T_Squared_RMSD_internal_distance(InternalDistance& internal_distance, MolecularAlignment& alignment);

      inline ~T_Squared_RMSD_internal_distance(void);

    public: 

      inline FT operator()(const Conformation& p, const Conformation& q)const;
  
    };//end struct T_Squared_RMSD_internal_distance

    //Implementation
  
    template <class Conformation, class InternalDistance, class MolecularAlignment>
    T_Squared_RMSD_internal_distance<Conformation, InternalDistance, MolecularAlignment>::
    T_Squared_RMSD_internal_distance(void)
      : m_alignment(new MolecularAlignment()),
	m_is_internal_alignment(true),
	m_internal_distance(new InternalDistance()),
	m_is_internal_internal_distance(true)
    {
    }
  
    template <class Conformation, class InternalDistance, class MolecularAlignment>
    T_Squared_RMSD_internal_distance<Conformation, InternalDistance, MolecularAlignment>::
    T_Squared_RMSD_internal_distance(MolecularAlignment& alignment)
      : m_alignment(&alignment),
	m_is_internal_alignment(false),
	m_internal_distance(new InternalDistance()),
	m_is_internal_internal_distance(true)
    {
    }
  
    template <class Conformation, class InternalDistance, class MolecularAlignment>
    T_Squared_RMSD_internal_distance<Conformation, InternalDistance, MolecularAlignment>::
    T_Squared_RMSD_internal_distance(InternalDistance& internal_distance)
      : m_alignment(new MolecularAlignment()),
	m_is_internal_alignment(true),
	m_internal_distance(&internal_distance),
	m_is_internal_internal_distance(false)
    {
    }
  
    template <class Conformation, class InternalDistance, class MolecularAlignment>
    T_Squared_RMSD_internal_distance<Conformation, InternalDistance, MolecularAlignment>::
    T_Squared_RMSD_internal_distance(InternalDistance& internal_distance, MolecularAlignment& alignment)
      : m_alignment(&alignment),
	m_is_internal_alignment(false),
	m_internal_distance(&internal_distance),
	m_is_internal_internal_distance(false)
    {
    }
  
    template <class Conformation, class InternalDistance, class MolecularAlignment>
    T_Squared_RMSD_internal_distance<Conformation, InternalDistance, MolecularAlignment>::
    ~T_Squared_RMSD_internal_distance(void)
    {
      if(this->m_is_internal_alignment)
	delete this->m_alignment; 
      this->m_alignment = NULL;
      if(this->m_is_internal_internal_distance)
	delete this->m_internal_distance; 
      this->m_internal_distance = NULL;
    }
  
    template <class Conformation, class InternalDistance, class MolecularAlignment>
    typename T_Squared_RMSD_internal_distance<Conformation, InternalDistance, MolecularAlignment>::FT
    T_Squared_RMSD_internal_distance<Conformation, InternalDistance, MolecularAlignment>::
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

      
      FT dist_cumul = 0;
      for(unsigned i = 0; i < n; i++)
	for(unsigned j = 0; j < n; j++)
	  {
	    FT dist = 
	      (*this->m_internal_distance)(points_1[i], points_1[j]) - 
	      (*this->m_internal_distance)(points_2[i], points_2[j]);
	    dist_cumul += dist*dist;	      
	  }
      
      return 2*dist_cumul/(n*(n-1));
    }
  
  }//end namespace CSB
  
}//end namespace SBL



#endif

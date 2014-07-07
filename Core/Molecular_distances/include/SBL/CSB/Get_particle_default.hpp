#ifndef _SBL_CSB_GET_PARTICLE_DEFAULT_HPP__
#define _SBL_CSB_GET_PARTICLE_DEFAULT_HPP_

/** \file Get_particle_default.hpp
   \brief Model of Distance for defining a distance between conformations.
   \author T. Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  
*/

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

namespace SBL
{

  namespace CSB
  {

    //List of classes 
    template <class Conformation, class ParticleRep>
    struct T_Get_particle_default;

    /**
       \addPackageComponent{Molecular_distances,

       \struct T_Get_particle_default

       \brief  Model of Distance for defining distance between two conformations

       NT: should be (double\, float\, or even complex)


       }
    */
    template <class Conformation, class ParticleRep>
    struct T_Get_particle_default
    {

    public:
    
      typedef T_Get_particle_default<Conformation, ParticleRep>   Self;

      //a Point_3 from CGAL
      typedef ParticleRep                                         Particle_rep;

      typedef typename Particle_rep::Rep::R::FT                   FT;

    public: 

      inline ParticleRep operator()(const Conformation& p, unsigned i)const;
  
    };//end struct T_Get_particle_default

    //Implementation
  
    template <class Conformation, class ParticleRep>
    ParticleRep
    T_Get_particle_default<Conformation, ParticleRep>::
    operator()(const Conformation& p, unsigned i)const
    {
      assert(p.dimension() % 3 == 0);
      assert(i < p.dimension() / 3);
    
      return ParticleRep(p[i*3], p[i*3 + 1], p[i*3 + 2]);
    }
    
  }//end namespace CSB
  
}//end namespace SBL



#endif

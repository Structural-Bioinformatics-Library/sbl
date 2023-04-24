#ifndef _SBL_CSB_EXTERNAL_DISTANCE_HPP_
#define _SBL_CSB_EXTERNAL_DISTANCE_HPP_

/** \file External_distance.hpp
   \brief Distance computed from an external executable.
   \author F. Cazals
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  
*/

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_CSTDLIB_
#define _STL_CSTDLIB_
#include <cstdlib>
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_HPP_
#include <SBL/Models/Conformation_traits.hpp>
#endif

namespace SBL
{

  namespace CSB
  {

    //List of classes 
    template <class Conformation, class NumberType>
    class T_External_distance;

    /**
       \sbl_add_package_main_class{Molecular_distances, T_External_distance,
       Distance computed from an external executable (sbl-conf-distance.exe),
       Distance computed from an external executable (sbl-conf-distance.exe). 
       }
    */
    template <class Conformation, class NumberType>
    class T_External_distance
    {

    public:
    
      typedef T_External_distance<Conformation, NumberType>                             Self;

      typedef Conformation                                                              Point;

      typedef NumberType                                                                FT;

    public: 

      inline FT operator()(const Conformation& p, const Conformation& q)const;
  
    };//end class T_External_distance

    //Implementation
  
    template <class Conformation, class NumberType>
    NumberType
    T_External_distance<Conformation, NumberType>::
    operator()(const Conformation& p, const Conformation& q)const
    {
      std::ofstream outp("tmp_sbl_external_distance_conformation_p.txt");
      outp << p << std::endl;
      outp.close();

      std::ofstream outq("tmp_sbl_external_distance_conformation_q.txt");
      outq << q << std::endl;
      outq.close();


      int o = system("sbl-conf-distance.exe tmp_sbl_external_distance_conformation_p.txt tmp_sbl_external_distance_conformation_q.txt > tmp_sbl_external_distance_output.txt");

      assert(o==0);

      std::ifstream in("tmp_sbl_external_distance_output.txt");
      FT distance;
      in >> distance;
      in.close();

      return distance;
    }
    
  }//end namespace CSB
  
}//end namespace SBL



#endif

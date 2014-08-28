#ifndef _SBL_CSB_MOLECULAR_ALIGNMENT_DEFAULT_HPP_
#define _SBL_CSB_MOLECULAR_ALIGNMENT_DEFAULT_HPP_


/** \file Molecular_alignment_default.hpp
   \brief Make an alignment between two molecules with the same numbers of atoms, with the same order.
   \author T. Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  
*/


namespace SBL
{

  namespace CSB
  {

    //List of classes 
    struct Molecular_alignment_default;

    /**
       \addPackageComponent{Molecular_distances,
       Molecular_alignment_default,
       Make an alignment between two molecules with the same numbers of atoms\, with the same order.,
       \details Make an alignment between two molecules with the same numbers of atoms\, with the same order.
       }
    */
    struct Molecular_alignment_default
    {

    public:
    
      typedef Molecular_alignment_default Self;

    public: 

      inline unsigned operator()(unsigned i, bool first_to_second = true)const
      {
	return i;
      }
  
    };//end struct Molecular_alignment_default
  
  }//end namespace CSB
  
}//end namespace SBL

#endif



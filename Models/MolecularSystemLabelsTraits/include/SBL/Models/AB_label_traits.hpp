#ifndef _SBL_MODELS_AB_LABEL_TRAITS_HPP_
#define _SBL_MODELS_AB_LABEL_TRAITS_HPP_

/** \file AB_label_traits.hpp
   \brief Model of MolecularSystemLabelTraits for binary molecular complexes A and B.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  None\n
*/

#ifndef _STL_STRING_
#define _STL_STRING_
#include <string>
#endif

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

namespace SBL
{

  namespace Models
  {

    /**
       \addPackageComponent{MolecularSystemLabelsTraits,

       \struct AB_label_traits

       \brief Traits class defining partners' labels for binary molecular complexes A and B.
       }
    */
    struct AB_label_traits
    {

      //! \brief Enumerate the two possible labels A and B.
      enum Label
	{
	  A_LABEL = 1,
	  B_LABEL = 2
	};

      //! \brief Count the number of labels, that is always 2.
      inline static unsigned get_number_of_labels(void)
      {
	return 2;
      }

      //! \brief Count the number of primitive labels, that is always 2.
      inline static unsigned get_number_of_primitive_labels(void)
      {
	return 2;
      }
  
      //! \brief All labels being primitives, return the input label itself.
      inline static Label get_parent_of(Label label)
      {
	switch(label)
	  {
	  case A_LABEL : return A_LABEL;
	  case B_LABEL : return B_LABEL;
	  default     :assert(false);
	  }
      }

      //! \brief Return the string representation of the labels.
      static std::string to_string(Label label)
      {
	switch(label)
	  {
	  case A_LABEL : return "A";
	  case B_LABEL : return "B";
	  default     :assert(false);
	  }
      }

      //! \brief Functor returning a pair classifying a particle.
      //! \details The first member is a boolean checking that the input particle is a partner.
      //! The second member is the corresponding primitive label.
      struct Primitive_label_classifier
      {
	template <class Particle>
	std::pair<bool, Label> operator()(const Particle& p)const
	{
	  if(p.system_index() == 1)
	    return std::make_pair(true, A_LABEL);
	  else if(p.system_index() == 2)
	    return std::make_pair(true, B_LABEL);
	  else
	    return std::make_pair(false, A_LABEL);
	}
      };
  
    };

  }//end namespace Models

}//end namespace SBL

#endif

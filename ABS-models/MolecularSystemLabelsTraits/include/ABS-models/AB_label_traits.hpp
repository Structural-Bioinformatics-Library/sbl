#ifndef _ABS_MODELS_AB_LABEL_TRAITS_HPP_
#define _ABS_MODELS_AB_LABEL_TRAITS_HPP_

/* \file AB_label_traits.hpp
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

/**
   \addPackageComponent{MolecularSystemLabelsTraits}
   @{

   \struct AB_label_traits

   \brief Traits class defining partners' labels for binary molecular complexes A and B.
   @}
   \nosubgrouping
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
  
};

#endif

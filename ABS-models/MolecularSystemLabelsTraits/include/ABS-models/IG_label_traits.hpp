#ifndef _ABS_MODELS_IG_LABEL_TRAITS_HPP_
#define _ABS_MODELS_IG_LABEL_TRAITS_HPP_

/* \file IG_label_traits.hpp
   \brief Model of MolecularSystemLabelTraits for immunoglobulin (IG) hierarchical partners' labels.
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

   \struct IG_label_traits

   \brief Traits class defining  hierarchical partners' labels for immunoglobulin (IG).
   @}
   \nosubgrouping
*/
struct IG_label_traits
{

  //! \brief Enumerate the hierarchical labels in IG.
  enum Label
    {
      H1_LABEL = 1,
      L1_LABEL = 2,
      H2_LABEL = 3,
      L2_LABEL = 4,
      IG_LABEL = 5,
      C1_LABEL = 6,
      C2_LABEL = 7
    };

  //! \brief Count the number of labels, that is always 7.
  inline static unsigned get_number_of_labels(void)
  {
    return 7;
  }

  //! \brief Count the number of primitive labels, that is always 4.
  inline static unsigned get_number_of_primitive_labels(void)
  {
    return 4;
  }

  //! \brief IG is the only root of the hierarchy, and H1, L1, H2, L2 are the leaves of the hierarchy.  
  inline static Label get_parent_of(Label label)
  {
    switch(label)
      {
      case IG_LABEL : return IG_LABEL;
      case C1_LABEL : return IG_LABEL;
      case C2_LABEL : return IG_LABEL;
      case H1_LABEL : return C1_LABEL;
      case L1_LABEL : return C1_LABEL;
      case H2_LABEL : return C2_LABEL;
      case L2_LABEL : return C2_LABEL;
      default     :assert(false);
      }
  }

  //! \brief Return a string representing the label.
  static std::string to_string(Label label)
  {
    switch(label)
      {
      case IG_LABEL : return "IG";
      case C1_LABEL : return "C1";
      case C2_LABEL : return "C2";
      case H1_LABEL : return "H1";
      case L1_LABEL : return "L1";
      case H2_LABEL : return "H2";
      case L2_LABEL : return "L2";
      default     :assert(false);
      }
  }

};

#endif

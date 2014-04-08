#ifndef _SBL_MODELS_IGAg_LABEL_TRAITS_HPP_
#define _SBL_MODELS_IGAg_LABEL_TRAITS_HPP_

/** \file IGAg_label_traits.hpp
    \brief Model of MolecularSystemLabelTraits for immunoglobulin (IG) hierarchical partners' labels with its antigen (Ag).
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
   
       \struct IGAg_label_traits

       \brief Traits class defining  hierarchical partners' labels for immunoglobulin (IG) with an antigen (Ag).
       }
    */
    struct IGAg_label_traits
    {

      //! \brief Enumerate the hierarchical labels in a IG-Ag complex.
      enum Label
	{
	  L_LABEL = 1,
	  H_LABEL = 2,
	  AG_LABEL = 3,
	  IG_LABEL = 4
	};

      //! \brief Count the number of labels, that is always 8.
      inline static unsigned get_number_of_labels(void)
      {
	return 4;
      }

      //! \brief Count the number of primitive labels, that is always 5.
      inline static unsigned get_number_of_primitive_labels(void)
      {
	return 3;
      }

      //! \brief IG and Ag are the roots of the hierarchy, and H1, L1, H2, L2 and Ag are the leaves of the hierarchy. 
      inline static Label get_parent_of(Label label)
      {
	switch(label)
	  {
	  case L_LABEL  : return IG_LABEL;
	  case H_LABEL  : return IG_LABEL;
	  case AG_LABEL : return AG_LABEL;
	  case IG_LABEL : return IG_LABEL;
	  default     :assert(false);
	  }
      }

      //! \brief Return a string representing the label.
      static std::string to_string(Label label)
      {
	switch(label)
	  {
	  case L_LABEL  : return "L";
	  case H_LABEL  : return "H";
	  case AG_LABEL : return "Ag";
	  case IG_LABEL : return "IG";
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
	    return std::make_pair(true, L_LABEL);
	  else if(p.system_index() == 2)
	    return std::make_pair(true, H_LABEL);
	  else if(p.system_index() == 3)
	    return std::make_pair(true, AG_LABEL);
	  else
	    return std::make_pair(false, IG_LABEL);
	}
      };
  
    };

  }//end namespace Models

}//end namespace SBL

#endif

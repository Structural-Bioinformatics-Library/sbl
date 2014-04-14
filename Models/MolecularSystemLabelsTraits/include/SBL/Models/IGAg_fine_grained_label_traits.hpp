#ifndef _SBL_MODELS_IGAg_FINE_GRAINED_LABEL_TRAITS_HPP_
#define _SBL_MODELS_IGAg_FINE_GRAINED_LABEL_TRAITS_HPP_

/** \file IGAg_FINE_GRAINED_label_traits.hpp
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
    struct IGAg_fine_grained_label_traits
    {

      //! \brief Enumerate the hierarchical labels in a IG-Ag complex.
      enum Label
	{
	  AG_LABEL = 1,
 
	  L_CDR1_LABEL = 2,
	  L_CDR2_LABEL = 3,
	  L_CDR3_LABEL = 4,
	  L_FR1_LABEL = 5,
	  L_FR2_LABEL = 6,
	  L_FR3_LABEL = 7,
	  L_FR4_LABEL = 8,
	  L_OTHER_LABEL = 9,

	  H_CDR1_LABEL = 10,
	  H_CDR2_LABEL = 11,
	  H_CDR3_LABEL = 12,
	  H_FR1_LABEL = 13,
	  H_FR2_LABEL = 14,
	  H_FR3_LABEL = 15,
	  H_FR4_LABEL = 16,
	  H_OTHER_LABEL = 17,


	  // non-primitive labels

	  L_CDR_LABEL = 18,
	  H_CDR_LABEL = 19,
	  L_FR_LABEL = 20,
	  H_FR_LABEL = 21,
     
	  L_LABEL = 22,
	  H_LABEL = 23,
      
	  IG_LABEL = 24
	};

      //! \brief Count the number of labels, that is always 24.
      inline static unsigned get_number_of_labels(void)
      {
	return 24;
      }

      //! \brief Count the number of primitive labels, that is always 17.
      inline static unsigned get_number_of_primitive_labels(void)
      {
	return 17;
      }

      //! \brief IG and Ag are the roots of the hierarchy, and CDRx,FRx, and Ag are the leaves of the hierarchy. 
      inline static Label get_parent_of(Label label)
      {
	switch(label)
	  {
	  case IG_LABEL: return IG_LABEL;
	  case AG_LABEL : return AG_LABEL;

	  case H_LABEL : return IG_LABEL;
	  case L_LABEL : return IG_LABEL;

	  case H_CDR_LABEL : return H_LABEL;
	  case L_CDR_LABEL : return L_LABEL;
	  case H_FR_LABEL : return H_LABEL;
	  case L_FR_LABEL : return L_LABEL;
	  case H_OTHER_LABEL: return H_LABEL;	
	  case L_OTHER_LABEL: return L_LABEL;


	  case H_CDR1_LABEL : return H_CDR_LABEL;
	  case H_CDR2_LABEL : return H_CDR_LABEL;
	  case H_CDR3_LABEL : return H_CDR_LABEL;
	  case H_FR1_LABEL : return H_FR_LABEL;
	  case H_FR2_LABEL : return H_FR_LABEL;
	  case H_FR3_LABEL : return H_FR_LABEL;
	  case H_FR4_LABEL : return H_FR_LABEL;

	  case L_CDR1_LABEL : return L_CDR_LABEL;
	  case L_CDR2_LABEL : return L_CDR_LABEL;
	  case L_CDR3_LABEL : return L_CDR_LABEL;
	  case L_FR1_LABEL : return L_FR_LABEL;
	  case L_FR2_LABEL : return L_FR_LABEL;
	  case L_FR3_LABEL : return L_FR_LABEL;
	  case L_FR4_LABEL : return L_FR_LABEL;

	  default     :assert(false);
	  }
      }

      //! \brief Return a string representing the label.
      static std::string to_string(Label label)
      {
	switch(label)
	  {
	  case IG_LABEL : return "IG";
	  case AG_LABEL : return "Ag";

	  case H_LABEL : return "H";
	  case L_LABEL : return "L";

	  case H_CDR_LABEL : return "H_CDR";
	  case L_CDR_LABEL : return "L_CDR";
	  case H_FR_LABEL : return "H_FR";
	  case L_FR_LABEL : return "L_FR";
	  case H_OTHER_LABEL: return "H_OTHER";	
	  case L_OTHER_LABEL: return "L_OTHER";	
	
	  case H_CDR1_LABEL : return "H_CDR1";
	  case H_CDR2_LABEL : return "H_CDR2";
	  case H_CDR3_LABEL : return "H_CDR3";
	  case H_FR1_LABEL : return "H_FR1";
	  case H_FR2_LABEL : return "H_FR2";
	  case H_FR3_LABEL : return "H_FR3";
	  case H_FR4_LABEL : return "H_FR4";

	  case L_CDR1_LABEL : return "L_CDR1";
	  case L_CDR2_LABEL : return "L_CDR2";
	  case L_CDR3_LABEL : return "L_CDR3";
	  case L_FR1_LABEL : return "L_FR1";
	  case L_FR2_LABEL : return "L_FR2";
	  case L_FR3_LABEL : return "L_FR3";
	  case L_FR4_LABEL : return "L_FR4";

	  default     :assert(false);
	  }
      }


      //! \brief Functor returning a pair classifying a particle.
      //! \details The first member is a boolean checking that the input particle is a partner.
      //! The second member is the corresponding primitive label.
      struct Primitive_label_classifier
      {
	template <class Particle>
	std::pair<bool, Label> operator()(const Particle& p) const
	{
	  std::pair <bool, Label> type_and_label;
	  // Will probably be modified because of the way IMGT annotates the PDB files.
	  // Maybe not actually, the cast to int seems to ignore letters at the end of 
	  // the numbers. It is dirtynot so nice and probably not standard behaviour though
	  int residue_number = p.residue_sequence_number();
   
	  //std::cerr << residue_number << std::endl;


	  // is in the light chain ,assumes L is the first system to be built
	  //if (p.residue().chain().model().system().index() == 1)
	  if (p.system_index() == 1)
	    {
	      // is a partner
	      type_and_label.first = true;

	      // tests for CDR and FR according to IMGT numbering
	      if (residue_number >=1 && residue_number <= 26)
		type_and_label.second = L_FR1_LABEL;
	      else if (residue_number >26 && residue_number <= 38)
		type_and_label.second = L_CDR1_LABEL;
	      else if (residue_number >38 && residue_number <= 55)
		type_and_label.second = L_FR2_LABEL;
	      else if (residue_number >55 && residue_number <= 65)
		type_and_label.second = L_CDR2_LABEL;
	      else if (residue_number >65 && residue_number <= 104)
		type_and_label.second = L_FR3_LABEL;
	      else if (residue_number >104 && residue_number <= 117)
		type_and_label.second = L_CDR3_LABEL;
	      else if (residue_number >117 && residue_number <= 129)
		type_and_label.second = L_FR4_LABEL;
	      else 
		type_and_label.second = L_OTHER_LABEL;
	    }
	
	  // is in the heavy chain, assumes H is the second system to be built
	  //else if (p.residue().chain().model().system().index() == 2) 
	  else if (p.system_index() == 2) 
	    {
	      // is a partner
	      type_and_label.first = true;

	      // tests for CDR and FR according to IMGT numbering
	      if (residue_number >=1 && residue_number <= 26)
		type_and_label.second = H_FR1_LABEL;
	      else if (residue_number >26 && residue_number <= 38)
		type_and_label.second = H_CDR1_LABEL;
	      else if (residue_number >38 && residue_number <= 55)
		type_and_label.second = H_FR2_LABEL;
	      else if (residue_number >55 && residue_number <= 65)
		type_and_label.second = H_CDR2_LABEL;
	      else if (residue_number >65 && residue_number <= 104)
		type_and_label.second = H_FR3_LABEL;
	      else if (residue_number >104 && residue_number <= 117)
		type_and_label.second = H_CDR3_LABEL;
	      else if (residue_number >117 && residue_number <= 129)
		type_and_label.second = H_FR4_LABEL;
	      else 
		type_and_label.second = H_OTHER_LABEL;
	    }

	  // is in the Ag, assumes Ag is the third system to be built
	  //else if (p.residue().chain().model().system().index() == 3)
	  else if (p.system_index() == 3)
	    {
	      // is a partner
	      type_and_label.first = true;
	      type_and_label.second = AG_LABEL; 
	    }
	  else{
	    // is not a partner
	    type_and_label.first = false;
	    // dummy
	    type_and_label.second = IG_LABEL;
	  }

	  return type_and_label;
	}

      };
  
    };

  }//end namespace Models

}//end namespace SBL

#endif

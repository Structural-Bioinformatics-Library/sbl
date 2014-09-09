#ifndef _SBL_MODELS_WATER_LABEL_TRAITS_HPP_
#define _SBL_MODELS_WATER_LABEL_TRAITS_HPP_

/** \file Water_label_traits.hpp
   \brief Model of MolecularSystemLabelTraits for the water mediator's label.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  None\n
*/

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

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
       \addPackageComponent{MolecularSystemLabelsTraits, Water_label_traits,
       Traits class defining mediators' labels for water.,
       Traits class defining mediators' labels for water.
       }
    */
    struct Water_label_traits
    {

      //! \brief Enumerate one label for the water.
      enum Label
	{
	  W_LABEL = 1
	};

      //! \brief Count the number of labels, that is always 1.
      inline static unsigned get_number_of_labels(void)
      {
	return 1;
      }

      //! \brief Count the number of primitive labels, that is always 1. 
      inline static unsigned get_number_of_primitive_labels(void)
      {
	return 1;
      }


      //! \brief Since there is only one label, return the label itself.  
      inline static Label get_parent_of(Label label)
      {
	switch(label)
	  {
	  case W_LABEL : return W_LABEL;
	  default     :assert(false);
	  }
      }

      //! \brief Return a string representing the label.
      static std::string to_string(Label label)
      {
	switch(label)
	  {
	  case W_LABEL : return "W";
	  default     :assert(false);
	  }
      }

      //! \brief Functor returning a pair classifying a particle.
      //! \details The first member is a boolean checking that the input particle is a mediator.
      //! The second member is the corresponding primitive label.
      struct Primitive_label_classifier
      {

	inline bool set_options(boost::program_options::options_description& options)
	{
	  return false;
	}

	inline bool check_options(std::string& message)const
	{
	  return true;
	}

	inline std::string get_output_prefix(void)const
	{
	  return "";
	}

	inline bool load(bool verbose, std::ostream& out)
	{
	  return true;
	}

	template <class Particle>
	std::pair<bool, Label> operator()(const Particle& p)const
	{
	  if(p.residue_name().compare("HOH") == 0 && p.is_hetatm())
	    return std::make_pair(true, W_LABEL);
	  else
	    return std::make_pair(false, W_LABEL);
	}
      };

    };

  }//end namespace Models

}//end namespace SBL

#endif

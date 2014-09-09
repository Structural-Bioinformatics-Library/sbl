#ifndef _SBL_MODELS_NO_LABEL_TRAITS_HPP_
#define _SBL_MODELS_NO_LABEL_TRAITS_HPP_

/** \file No_label_traits.hpp
   \brief Model of MolecularSystemLabelTraits for no label.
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
       \addPackageComponent{MolecularSystemLabelsTraits, No_label_traits,
       Traits class defining no system's label.,
       Traits class defining no system's label.
       }
    */
    struct No_label_traits
    {

      //! \brief Enumerate no label.
      enum Label
	{
	};

      //! \brief Count the number of labels, that is always 0. 
      inline static unsigned get_number_of_labels(void)
      {
	return 0;
      }

      //! \brief Count the number of primitive labels, that is always 0. 
      inline static unsigned get_number_of_primitive_labels(void)
      {
	return 0;
      }

      //! \brief There is no parent since there is no label. 
      inline static Label get_parent_of(Label label)
      {
	switch(label)
	  {
	  default     :assert(false);
	  }
      }

      //! \brief Return a string representing the label.
      static std::string to_string(Label label)
      {
	switch(label)
	  {
	  default     :assert(false);
	  }
      }

      //! \brief Functor returning a pair classifying a particle.
      //! \details The first member is false since there is no label, the second member is a fake value.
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
	  return std::make_pair(false, Label());
	}
      };

    };

  }//end namespace Models

}//end namespace SBL

#endif

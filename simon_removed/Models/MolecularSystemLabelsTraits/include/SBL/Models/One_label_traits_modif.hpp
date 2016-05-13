#ifndef _SBL_MODELS_ONE_LABEL_TRAITS_HPP_
#define _SBL_MODELS_ONE_LABEL_TRAITS_HPP_

/** \file One_label_traits.hpp
   \brief Model of MolecularSystemLabelTraits for one partner's label.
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
       \addPackageComponent{MolecularSystemLabelsTraits,
   
       \struct One_label_traits

       \brief Traits class defining one partner's label.
       }
    */
    struct One_label_traits
    {

      //! \brief Enumerate one label.
      enum Label
	{
	  A_LABEL = 1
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
	  case A_LABEL : return A_LABEL;
	  default     :assert(false);
	  }
      }

      //! \brief Return a string representing the label.
      static std::string to_string(Label label)
      {
	switch(label)
	  {
	  case A_LABEL : return "A";
	  default     :assert(false);
	  }
      }

      //! \brief Functor returning a pair classifying a particle.
      //! \details The first member is always true, since it is not possible to determine independently if p is an extra. The second member is the label.
      struct Primitive_label_classifier
      {

      private:

        std::string                    m_partner;

      public:

	inline void set_options(boost::program_options::options_description& options)
	{
	  options.add_options()
	    ("partner,P",boost::program_options::value<std::string >(&this->m_partner),"Specifying the partners: regexp  [A-Z]+");
	}

	inline bool check_options(std::string& message)const
	{
	  std::cout << this->m_partner << std::endl;
	  if (this->m_partner == ""){
	    message = "No partner provided";
	    return false;
	  }
	  return true;
	}

	inline std::string get_output_prefix(void)const
	{
	  return "";
	}

	inline bool load(bool verbose, std::ostream& out)
	{
	  if(verbose)
	    {
	      out << "-- chains in partner:";
	      for(unsigned i = 0; i < this->m_partner.size(); i++)
		out << " " << this->m_partner.at(i);
	      out << std::endl;
	    }
	  return true;
	}

	/*
	inline bool statistics(bool verbose, std::ostream& out)
	{
	  return true;
	}
	*/

	template <class Particle>
	std::pair<bool, Label> operator()(const Particle& p)const
	{
	  assert(this->m_partner != "");
	  if(p.residue_name().compare("HOH") == 0)
	    return std::make_pair(false, A_LABEL);
	  if(this->m_partner.find_first_of(p.chain_identifier()) != std::string::npos){
	    return std::make_pair(true, A_LABEL);
	  }
	  return std::make_pair(false, A_LABEL);
	}
      };

    };

  }//end namespace Models

}//end namespace SBL

#endif

#ifndef _SBL_MODELS_IGAg_FINE_GRAINED_LABEL_TRAITS_HPP_
#define _SBL_MODELS_IGAg_FINE_GRAINED_LABEL_TRAITS_HPP_

/** \file IGAg_fine_grained_label_traits.hpp
    \brief Model of MolecularSystemLabelTraits for immunoglobulin (IG) hierarchical partners' labels with its antigen (Ag).
    \author Simon Marillet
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

#ifndef _BOOST_REGEX_HPP_
#define _BOOST_REGEX_HPP_
#include <boost/regex.hpp>
#endif

#ifndef _STL_STRING_
#define _STL_STRING_
#include <string>
#endif

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

class Range_type : public std::pair<unsigned, unsigned>
{
public:

  typedef std::pair<unsigned, unsigned> Base;

  template <class Pair>
  inline Range_type(const Pair& p) : Base(p.first, p.second) {}
  inline Range_type(void) : Base() {}

  friend inline std::istream& operator>>(std::istream& in, Range_type& range)
  {
    boost::regex r("(\\d+),(\\d+)");
    std::string s; 
    in >> s;
    // Do regex match and convert the interesting part to int.
    boost::smatch match;
    if (regex_match(s, match, r)) 
      {
	range.first = boost::lexical_cast<unsigned>(match[1].str());
	range.second = boost::lexical_cast<unsigned>(match[2].str());
      } 
    return in;

  }

  friend inline std::ostream& operator<<(std::ostream& out, const Range_type& range)
  {
    out << range.first << "," << range.second;
    return out;
  }

};

    // void validate(boost::any& v, 
    // 		  const std::vector<std::string>& values,
    // 		  std::pair<unsigned, unsigned>* target_type, int)
    // {
    //   boost::regex r("(\\d+),(\\d+)");
      
    //   // Make sure no previous assignment to 'a' was made.
    //   boost::program_options::validators::check_first_occurrence(v);
    //   // Extract the first string from 'values'. If there is more than
    //   // one string, it's an error, and exception will be thrown.
    //   const std::string& s = boost::program_options::validators::get_single_string(values);
      
    //   // Do regex match and convert the interesting part to 
    //   // int.
    //   boost::smatch match;
    //   if (regex_match(s, match, r)) 
    // 	{
    // 	  v = boost::any(std::make_pair(boost::lexical_cast<unsigned>(match[1].str()), 
    // 					boost::lexical_cast<unsigned>(match[2].str())));
    // 	} 
    //   else
    // 	{
    // 	  throw boost::program_options::validation_error(boost::program_options::validation_error::invalid_option_value);
    // 	}     
    // }     

//namespace std
//{
/*
  istream& operator>>(istream& is, pair<unsigned, unsigned> & ss) {
    string str;
    is >> str;
    size_t sep = str.find(',');
    assert(sep != string::npos);
    ss.first  = boost::lexical_cast<unsigned>(str.substr(0 , sep));
    ss.second = boost::lexical_cast<unsigned>(str.substr(sep + 1));
    return is;
  }
*/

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
    template <class Dummy = void>
    struct T_IGAg_fine_grained_label_traits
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

      private:
	  
	static std::string                                 s_igL;
	  
	static std::string                                 s_igH;
	  
	static std::string                                 s_ag;

	static Range_type               s_hcdr1_bounds;
	static Range_type               s_hcdr2_bounds;
	static Range_type               s_hcdr3_bounds;
	static Range_type               s_h_v_region_bounds;

	static Range_type               s_lcdr1_bounds;
	static Range_type               s_lcdr2_bounds;
	static Range_type               s_lcdr3_bounds;
	static Range_type               s_l_v_region_bounds;
	  
      public:
	  
	/*
	inline boost::program_options::options_description add_options()const
	{
	  boost::program_options::options_description options;
	  options.add_options()
	    ("igL",boost::program_options::value<std::string>(&Primitive_label_classifier::s_igL),"Specifying the light chain of IG: regexp  [A-Z]+")
	    ("igH",boost::program_options::value<std::string>(&Primitive_label_classifier::s_igH),"Specifying the heavy chain of IG: regexp  [A-Z]+")
	    ("ag",boost::program_options::value<std::string>(&Primitive_label_classifier::s_ag),"Specifying Ag: regexp  [A-Z]+")
 	    ("h-cdr1-bounds",
	     boost::program_options::value<Range_type >(&Primitive_label_classifier::s_hcdr1_bounds)->default_value(Range_type(27, 38)),
	     "Specifying the bounds of the heavy chain CDR 1 (inclusives): regexp [0-9]+,[0-9]+")
	    ("h-cdr2-bounds",
	     boost::program_options::value<Range_type >(&Primitive_label_classifier::s_hcdr2_bounds)->default_value(Range_type(56, 65)),
	     "Specifying the bounds of the heavy chain CDR 2 (inclusives): regexp [0-9]+,[0-9]+")
	    ("h-cdr3-bounds",
	     boost::program_options::value<Range_type >(&Primitive_label_classifier::s_hcdr3_bounds)->default_value(Range_type(105, 117)),
	     "Specifying the bounds of the heavy chain CDR 3 (inclusives): regexp [0-9]+,[0-9]+")
	    ("h-v-region-bounds",
	     boost::program_options::value<Range_type >(&Primitive_label_classifier::s_h_v_region_bounds)->default_value(Range_type(1, 129)),
	     "Specifying the bounds of the heavy chain V-region (inclusives): regexp [0-9]+,[0-9]+")
	    ("l-cdr1-bounds",
	     boost::program_options::value<Range_type >(&Primitive_label_classifier::s_lcdr1_bounds)->default_value(Range_type(27, 38)),
	     "Specifying the bounds of the light chain CDR 1 (inclusives): regexp [0-9]+,[0-9]+")
	    ("l-cdr2-bounds",
	     boost::program_options::value<Range_type >(&Primitive_label_classifier::s_lcdr2_bounds)->default_value(Range_type(56, 65)),
	     "Specifying the bounds of the light chain CDR 2 (inclusives): regexp [0-9]+,[0-9]+")
	    ("l-cdr3-bounds",
	     boost::program_options::value<Range_type >(&Primitive_label_classifier::s_lcdr3_bounds)->default_value(Range_type(105, 117)),
	     "Specifying the bounds of the light chain CDR 3 (inclusives): regexp [0-9]+,[0-9]+")
	    ("l-v-region-bounds",
	     boost::program_options::value<Range_type >(&Primitive_label_classifier::s_l_v_region_bounds)->default_value(Range_type(1, 129)),
	     "Specifying tle bounds of the light chain V-region (inclusives): regexp [0-9]+,[0-9]+");
	  return options;
	}
	*/
	  
	inline bool set_options(boost::program_options::options_description& options)const
	{
	  options.add_options()
	    ("igL",boost::program_options::value<std::string>(&Primitive_label_classifier::s_igL),"Specifying the light chain of IG: regexp  [A-Z]+")
	    ("igH",boost::program_options::value<std::string>(&Primitive_label_classifier::s_igH),"Specifying the heavy chain of IG: regexp  [A-Z]+")
	    ("ag",boost::program_options::value<std::string>(&Primitive_label_classifier::s_ag),"Specifying Ag: regexp  [A-Z]+")	  
 	    ("h-cdr1-bounds",
	     boost::program_options::value<Range_type >(&Primitive_label_classifier::s_hcdr1_bounds)->default_value(std::make_pair(27, 38)),
	     "Specifying the bounds of the heavy chain CDR 1 (inclusives): regexp [0-9]+,[0-9]+")
	    ("h-cdr2-bounds",
	     boost::program_options::value<Range_type >(&Primitive_label_classifier::s_hcdr2_bounds)->default_value(std::make_pair(56, 65)),
	     "Specifying the bounds of the heavy chain CDR 2 (inclusives): regexp [0-9]+,[0-9]+")
	    ("h-cdr3-bounds",
	     boost::program_options::value<Range_type >(&Primitive_label_classifier::s_hcdr3_bounds)->default_value(std::make_pair(105, 117)),
	     "Specifying the bounds of the heavy chain CDR 3 (inclusives): regexp [0-9]+,[0-9]+")
	    ("h-v-region-bounds",
	     boost::program_options::value<Range_type >(&Primitive_label_classifier::s_h_v_region_bounds)->default_value(std::make_pair(1, 129)),
	     "Specifying the bounds of the heavy chain V-region (inclusives): regexp [0-9]+,[0-9]+")
	    ("l-cdr1-bounds",
	     boost::program_options::value<Range_type >(&Primitive_label_classifier::s_lcdr1_bounds)->default_value(std::make_pair(27, 38)),
	     "Specifying the bounds of the light chain CDR 1 (inclusives): regexp [0-9]+,[0-9]+")
	    ("l-cdr2-bounds",
	     boost::program_options::value<Range_type >(&Primitive_label_classifier::s_lcdr2_bounds)->default_value(std::make_pair(56, 65)),
	     "Specifying the bounds of the light chain CDR 2 (inclusives): regexp [0-9]+,[0-9]+")
	    ("l-cdr3-bounds",
	     boost::program_options::value<Range_type >(&Primitive_label_classifier::s_lcdr3_bounds)->default_value(std::make_pair(105, 117)),
	     "Specifying the bounds of the light chain CDR 3 (inclusives): regexp [0-9]+,[0-9]+")
	    ("l-v-region-bounds",
	     boost::program_options::value<Range_type >(&Primitive_label_classifier::s_l_v_region_bounds)->default_value(std::make_pair(1, 129)),
	     "Specifying tle bounds of the light chain V-region (inclusives): regexp [0-9]+,[0-9]+");
	  return true;
	}

	inline bool check_options(std::string& message)const
	{
	  if(Primitive_label_classifier::s_igL.compare("") == 0)
	    {
	      message = "Error: you have to specify the light chains of IG.";
	      return false;
	    }
	  else if(Primitive_label_classifier::s_igH.compare("") == 0)
	    {
	      message = "Error: you have to specify the heavy chains of IG.";
	      return false;
	    }
	  else if(Primitive_label_classifier::s_ag.compare("") == 0)
	    {
	      message = "Error: you have to specify Ag.";
	      return false;
	    }
	  return true;
	}

	inline std::string get_output_prefix(void)const
	{
	  std::string prefix;
	  prefix += "_igL_" + Primitive_label_classifier::s_igL + "_";
	  prefix += "_igH_" + Primitive_label_classifier::s_igH + "_";
	  prefix += "_ag_" + Primitive_label_classifier::s_ag + "_";
	  return prefix;
	}

	inline bool load(bool verbose, std::ostream& out)
	{
	  if(verbose)
	    {
	      out << "-- chains in light chains of IG:";
	      for(unsigned i = 0; i < Primitive_label_classifier::s_igL.size(); i++)
		out << " " << Primitive_label_classifier::s_igL.at(i);
	      out << std::endl;
	      out << "-- chains in heavy chains of IG:";
	      for(unsigned i = 0; i < Primitive_label_classifier::s_igH.size(); i++)
		out << " " << Primitive_label_classifier::s_igH.at(i);
	      out << std::endl;
	      out << "-- chains in AG:";
	      for(unsigned i = 0; i < Primitive_label_classifier::s_ag.size(); i++)
		out << " " << Primitive_label_classifier::s_ag.at(i);
	      out << std::endl;
	    }
	  return true;
	}

	template <class Particle>
	std::pair<bool, Label> operator()(const Particle& p)const
	{
	  std::pair <bool, Label> type_and_label;
	  // ATT: IMGT files can have a single letters as the last character of the 
	  // residue sequence number, e.g. 122A. Since the cast to int seems to remove
	  // the letter, it is safe to use here.

	  // Remove numbered water molecules
	  if(p.residue_name().compare("HOH") == 0)
	    return std::make_pair(false, IG_LABEL); // dummy label

	  unsigned residue_number = p.residue_sequence_number();
	  
	  // is in the heavy chain
	  if (Primitive_label_classifier::s_igH.find_first_of(p.chain_identifier()) != std::string::npos) 
	    {	      
	      // is a partner
	      type_and_label.first = true;

	      // tests for CDR and FR according to IMGT numbering
	      if (residue_number >= s_h_v_region_bounds.first && residue_number < s_hcdr1_bounds.first)
		type_and_label.second = H_FR1_LABEL;
	      else if (residue_number >= s_hcdr1_bounds.first && residue_number <= s_hcdr1_bounds.second)
		type_and_label.second = H_CDR1_LABEL;
	      else if (residue_number > s_hcdr1_bounds.second && residue_number < s_hcdr2_bounds.first)
		type_and_label.second = H_FR2_LABEL;
	      else if (residue_number >= s_hcdr2_bounds.first && residue_number <= s_hcdr2_bounds.second)
		type_and_label.second = H_CDR2_LABEL;
	      else if (residue_number > s_hcdr2_bounds.second && residue_number < s_hcdr3_bounds.first)
		type_and_label.second = H_FR3_LABEL;
	      else if (residue_number >= s_hcdr3_bounds.first && residue_number <= s_hcdr3_bounds.second)
		type_and_label.second = H_CDR3_LABEL;
	      else if (residue_number > s_hcdr3_bounds.second && residue_number <= s_h_v_region_bounds.second)
		type_and_label.second = H_FR4_LABEL;
	      else 
		type_and_label.second = H_OTHER_LABEL;
	    }
	  // is in the light chain
	  else if (Primitive_label_classifier::s_igL.find_first_of(p.chain_identifier()) != std::string::npos)
	    {	      
	      // is a partner
	      type_and_label.first = true;

	      // tests for CDR and FR according to IMGT numbering
	      if (residue_number >= s_l_v_region_bounds.first && residue_number < s_lcdr1_bounds.first)
		type_and_label.second = L_FR1_LABEL;
	      else if (residue_number >= s_lcdr1_bounds.first && residue_number <= s_lcdr1_bounds.second)
		type_and_label.second = L_CDR1_LABEL;
	      else if (residue_number > s_lcdr1_bounds.second && residue_number < s_lcdr2_bounds.first)
		type_and_label.second = L_FR2_LABEL;
	      else if (residue_number >= s_lcdr2_bounds.first && residue_number <= s_lcdr2_bounds.second)
		type_and_label.second = L_CDR2_LABEL;
	      else if (residue_number > s_lcdr2_bounds.second && residue_number < s_lcdr3_bounds.first)
		type_and_label.second = L_FR3_LABEL;
	      else if (residue_number >= s_lcdr3_bounds.first && residue_number <= s_lcdr3_bounds.second)
		type_and_label.second = L_CDR3_LABEL;
	      else if (residue_number > s_lcdr3_bounds.second && residue_number <= s_l_v_region_bounds.second)
		type_and_label.second = L_FR4_LABEL;
	      else 
		type_and_label.second = L_OTHER_LABEL;
	    }
	  // is in the Ag
	  else if (Primitive_label_classifier::s_ag.find_first_of(p.chain_identifier()) != std::string::npos)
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
    
    template <class Dummy>
    std::string T_IGAg_fine_grained_label_traits<Dummy>::Primitive_label_classifier::s_ag = "";
    
    template <class Dummy>
    std::string T_IGAg_fine_grained_label_traits<Dummy>::Primitive_label_classifier::s_igL = "";
    
    template <class Dummy>
    std::string T_IGAg_fine_grained_label_traits<Dummy>::Primitive_label_classifier::s_igH = "";
    
    template <class Dummy>
    Range_type T_IGAg_fine_grained_label_traits<Dummy>::Primitive_label_classifier::s_hcdr1_bounds = std::make_pair(27, 38);

    template <class Dummy>
    Range_type T_IGAg_fine_grained_label_traits<Dummy>::Primitive_label_classifier::s_hcdr2_bounds = std::make_pair(56, 65);

    template <class Dummy>
    Range_type T_IGAg_fine_grained_label_traits<Dummy>::Primitive_label_classifier::s_hcdr3_bounds = std::make_pair(105, 117);

    template <class Dummy>
    Range_type T_IGAg_fine_grained_label_traits<Dummy>::Primitive_label_classifier::s_h_v_region_bounds = std::make_pair(1, 129);

    template <class Dummy>
    Range_type T_IGAg_fine_grained_label_traits<Dummy>::Primitive_label_classifier::s_lcdr1_bounds = std::make_pair(27, 38);

    template <class Dummy>
    Range_type T_IGAg_fine_grained_label_traits<Dummy>::Primitive_label_classifier::s_lcdr2_bounds = std::make_pair(56, 65);

    template <class Dummy>
    Range_type T_IGAg_fine_grained_label_traits<Dummy>::Primitive_label_classifier::s_lcdr3_bounds = std::make_pair(105, 117);

    template <class Dummy>
    Range_type T_IGAg_fine_grained_label_traits<Dummy>::Primitive_label_classifier::s_l_v_region_bounds = std::make_pair(1, 129);

    struct IGAg_fine_grained_label_traits : public T_IGAg_fine_grained_label_traits<>{};

  }//end namespace Models

}//end namespace SBL

#endif

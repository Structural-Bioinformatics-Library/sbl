#ifndef _SBL_MODELS_LOADED_LABEL_TRAITS_HPP_
#define _SBL_MODELS_LOADED_LABEL_TRAITS_HPP_

/** \file Loaded_label_traits.hpp
   \brief Model of MolecularSystemLabelTraits for molecular complexes defined in a file
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  None\n
*/

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _STL_MAP_
#define _STL_MAP_
#include <map>
#endif

#ifndef _STL_STRING_
#define _STL_STRING_
#include <string>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _STL_SSTREAM_
#define _STL_SSTREAM_
#include <sstream>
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

       \struct T_Loaded_label_traits

       \brief Model of MolecularSystemLabelTraits for molecular complexes defined in a file.

       \details The specification follows these rules:
       
       \li template of domains: when several chains share the same set
       of domains, it is natural to define only once the domains as a
       template, and use this template for each chain. A template
       starts with the command <b>domains-template-begin
       \<template-name\></b> and terminates with the command
       <b>end</b>. To add a domain to the template, use the following
       syntax: <b>\<domain-name\> [resid-resid|resid|*] [...] </b>. The
       first argument is the name of the domain, while all the
       following arguments define the residues in the domain:
       <b>resid</b> for a specific residue, <b>resid-resid</b> for a
       range of residues, and <b>*</b> for all residues that were not
       included in any other domain of the template. Note that
       <b>*</b> can be used only for one domain in the template and
       without any other residue's id specification for this
       domain. 
       
       \li chains enumeration: enumerating the chains consist on
       specifying which chains have an associated label, and possibly
       associating a template of domains to the chains. A enumeration
       starts with the command <b>chains-enumeration-begin</b> and
       terminates with the command <b>end</b>. To specify a chain, use
       the following syntax: <b>\<chains\> [like \<template-name\>]
       </b>. The first argument is a list of chains to specify in the
       same way : each chain is represented by its id, that is one
       character. The second optional argument allows to specify a
       template of domains to all the specified chains. If no template
       of domains is given, the entire chains are considered. As a
       result, one primitive label will be created for each specified
       chain with no template of domains, and one hierarchical label
       for each specified chain with a template of domains. Each such
       label has the name of the chain. Furthermore, for each chain
       decomposed into domains, there is one primitive label per
       domain with name the concatenation of the name of the chain
       with the name of the domain.
       
       \li chains' hierarchy: the chains' hierarchy defines a way to
       group hierarchically the chains. A hierarchy starts with the
       command <b>chains-hierarchy-begin</b> and terminates with the
       command <b>end</b>. To specify a hierarchy, use the following
       syntax: <b>\<label-name\> chain|\<label-name\> [...] </b>. The
       first argument is the name of hierarchical label, while all the
       following arguments are the name of specified chains or other
       existing hierarchical labels to be grouped under the first hierarchical
       label.
       
       }
    */
    template <class Dummy = void>
    struct T_Loaded_label_traits
    {

    public:

      typedef T_Loaded_label_traits<Dummy>  Self;

      typedef unsigned                      Label;

    private:

      enum Load_type
	{
	  NULL_LOAD_TYPE,
	  TEMPLATE_LOAD_TYPE,
	  PARTNERS_LOAD_TYPE
	};

    private:

      static unsigned                         s_number_of_primitive_labels;

      static std::vector<Label>               s_parents;

      static std::vector<std::string>         s_strings;

      static std::multimap<int,  std::pair<std::string, Label> > s_residue_id_to_label;

      static std::map<std::string, Label>                        s_chain_id_to_label;

      static int                                                 s_primitive_partner_complementary;

    private:

      //get the next line that is not a comment
      inline static bool get_line(std::ifstream& in, std::string& line)
      {
	while(!in.eof())
	  {
	    std::getline(in, line);
	    unsigned i = 0;
	    while(i < line.size() && line.at(i) == ' ')
	      i++;
	    if(i < line.size() && line.at(i) != '#')
	      return true;
	    else
	      line = "";
	  }
	return false;
      }

      inline static std::pair<Load_type, std::string> get_load_type(std::string& line)
      {
	std::istringstream iss_line(line);
	std::string load_type, name;
	iss_line >> load_type >> name;
	if(load_type.compare("residues-template-begin") == 0)
	  return std::make_pair(TEMPLATE_LOAD_TYPE, name);
	else if(load_type.compare("chains-begin") == 0)
	  return std::make_pair(PARTNERS_LOAD_TYPE, name);
	else
	  return std::make_pair(NULL_LOAD_TYPE, "");
      }

      inline static void load_domain_labels(std::istringstream& iss_line, const std::string& domain, 
					    std::multimap<std::string, int>& domain_to_residue_id)
      {
	unsigned i = 0;
	while(iss_line)
	  {
	    std::string range;
	    iss_line >> range;

	    //range is complementary
	    if(range.compare("*") == 0)
	      {
		assert(i == 0);
		domain_to_residue_id.insert(std::make_pair(domain, -1));
		return;
	      }

	    int pos = range.find_first_of("-");

	    //range is a unique residue
	    if(pos == std::string::npos)
	      {
		std::istringstream iss(range);
		unsigned id;
		iss >> id;
		domain_to_residue_id.insert(std::make_pair(domain, id));
	      }
	    else
	      {
		std::istringstream iss_1(range.substr(0, pos));
		std::istringstream iss_2(range.substr(pos+1));
		unsigned begin;
		unsigned end;
		iss_1 >> begin;
		iss_2 >> end;
		for(unsigned id = begin; id <= end; id++)
		  domain_to_residue_id.insert(std::make_pair(domain, id));
	      }
	    i++;
	  }		  
      }

      inline static void load_template_labels(std::ifstream& in, const std::string& domain_group, 
					      std::multimap<std::string, std::string>& domain_group_to_domain,
					      std::multimap<std::string, int>& domain_to_residue_id)
      {
	std::string line;
	do
	  {
	    if(!Self::get_line(in, line))
	      continue;
	    if(line.compare("end") == 0)
	      continue;

	    std::istringstream iss_line(line);
	    std::string domain_name;
	    iss_line >> domain_name;
	    domain_group_to_domain.insert(std::make_pair(domain_group, domain_name));
	    Self::load_domain_labels(iss_line, domain_name, domain_to_residue_id);
	  }
	while(!in.eof() && line.compare("end") != 0);

      }

      inline static void load_partners_labels(std::ifstream& in,  
					      std::multimap<std::string, std::string>& partner_to_chain,
					      std::multimap<std::string, std::string>& chain_to_domain_group)
      {
	std::string line;
	do
	  {
	    if(!Self::get_line(in, line))
	      continue;
	    if(line.compare("end") == 0)
	      continue;

	    std::istringstream iss_line(line);
	    std::string chains;
	    iss_line >> chains;
	    std::string domain_group;
	    if(!iss_line)
	      domain_group = "*";
	    else
	      {
		std::string like_word;
		iss_line >> like_word;
		if(!iss_line)
		  domain_group = "*";
		else
		  iss_line >> domain_group;
	      }
	    for(unsigned i = 0; i < chains.size(); i++)
	      {	  
		partner_to_chain.insert(std::make_pair("ALL", chains.substr(i,1)));
		chain_to_domain_group.insert(std::make_pair(chains.substr(i,1), domain_group));
	      }
	  }
	while(!in.eof() && line.compare("end") != 0);
    
      }


    public:

      inline static void load_labels_from_file(const std::string& file_name)
      {
	Self::s_number_of_primitive_labels = 0;
	Self::s_parents.clear();
	Self::s_strings.clear();
	Self::s_residue_id_to_label.clear();
	Self::s_chain_id_to_label.clear();
	Self::s_primitive_partner_complementary = -1;

	std::multimap<std::string, std::string> partner_to_chain;
	std::multimap<std::string, std::string> chain_to_domain_group;
	std::multimap<std::string, std::string> domain_group_to_domain;
	std::multimap<std::string, int>         domain_to_residue_id;

	//load labels from a file and make sure that there is no overlap
	//between the primitive labels
	std::ifstream in(file_name.c_str());
	assert(in.is_open());

	while(!in.eof())
	  {
	    std::string line;
	    if(!Self::get_line(in, line))
	      continue;

	    std::pair<Load_type, std::string> pair = Self::get_load_type(line);
	    switch(pair.first)
	      {
	      case TEMPLATE_LOAD_TYPE  : Self::load_template_labels(in, pair.second, domain_group_to_domain, domain_to_residue_id); break;
	      case PARTNERS_LOAD_TYPE  : Self::load_partners_labels(in, partner_to_chain, chain_to_domain_group);break;
	      default                : assert(false);
	      }
	  }
	in.close();

	std::vector<int> id_to_label;
	//now, we have to record the different labels, starting with the primitive ones (we also record the residues of the label):
	std::string last_partner = partner_to_chain.begin()->first;
	for(typename std::multimap<std::string, std::string>::const_iterator 
	      partner_it = partner_to_chain.lower_bound(last_partner);
	    partner_it != partner_to_chain.end(); partner_it = partner_to_chain.upper_bound( partner_it->first))
	  {
	    //if chain is *, the partner is a primitive label
	    if(partner_it->second.compare("*") == 0)
	      {
		Self::s_strings.push_back(partner_it->first);
		Self::s_parents.push_back(Self::s_number_of_primitive_labels + 1);
		id_to_label.push_back(Self::s_number_of_primitive_labels + 1);
		Self::s_primitive_partner_complementary = Self::s_number_of_primitive_labels + 1;
		Self::s_number_of_primitive_labels++;
	      }
	    else
	      {
		//otherwise, visit the chains
		id_to_label.push_back(-1);
		for(typename std::multimap<std::string, std::string>::const_iterator 
		      it = partner_it; it != partner_to_chain.upper_bound(partner_it->first); it++)
		  //if domain_group is *, the chain is a primitive label
		  if(chain_to_domain_group.lower_bound(it->second)->second.compare("*") == 0)
		    {
		      Self::s_strings.push_back(it->second);
		      Self::s_parents.push_back(Self::s_number_of_primitive_labels + 1);
		      id_to_label.push_back(Self::s_number_of_primitive_labels + 1);
		      Self::s_chain_id_to_label.insert(std::make_pair(it->second, Self::s_number_of_primitive_labels + 1));
		      Self::s_number_of_primitive_labels++;
		    }
		  else
		    {
		      //otherwise, visit the group domains
		      id_to_label.push_back(-1);
		      for(typename std::multimap<std::string, std::string>::const_iterator 
			    jt = chain_to_domain_group.lower_bound(it->second); jt != chain_to_domain_group.upper_bound(it->second); jt++)
			//a group domain cannot be a primitive label (it always groups at least one domain)
			{
			  id_to_label.push_back(-1);
			  for(typename std::multimap<std::string, std::string>::const_iterator 
				kt = domain_group_to_domain.lower_bound(jt->second); kt != domain_group_to_domain.upper_bound(jt->second); kt++)
			    //a domain is always a primitive label
			    {
			      Self::s_strings.push_back(jt->first + "_" + kt->second);
			      Self::s_parents.push_back(Self::s_number_of_primitive_labels + 1);
			      id_to_label.push_back(Self::s_number_of_primitive_labels + 1);
			      Self::s_number_of_primitive_labels++;
			      for(typename std::multimap<std::string, int>::const_iterator
				    res_id = domain_to_residue_id.lower_bound(kt->second); res_id != domain_to_residue_id.upper_bound(kt->second); res_id++)
				Self::s_residue_id_to_label.insert(std::make_pair(res_id->second, std::make_pair(jt->first, id_to_label.back())));
			    }
			}
		    }
	      }
	  }

	//now, we record the hierarchical labels and the parent-child relationship
	unsigned id = 0;
	last_partner = partner_to_chain.begin()->first;
	for(typename std::multimap<std::string, std::string>::const_iterator 
	      partner_it = partner_to_chain.lower_bound(last_partner);
	    partner_it != partner_to_chain.end(); partner_it = partner_to_chain.upper_bound( partner_it->first))
	  if(id_to_label[id] >= 0)
	    id++;
	  else
	    {
	      unsigned partner_label = Self::s_strings.size() + 1;
	      Self::s_strings.push_back(partner_it->first);
	      Self::s_parents.push_back(partner_label);
	      id_to_label[id] = partner_label;
	      id++;
	
	      for(typename std::multimap<std::string, std::string>::const_iterator 
		    it = partner_it; it != partner_to_chain.upper_bound(partner_it->first); it++)
		if(id_to_label[id] >= 0)
		  {
		    Self::s_parents[id_to_label[id]-1] = partner_label;
		    id++;
		  }
		else
		  {
		    unsigned chain_label = Self::s_strings.size() + 1;
		    Self::s_strings.push_back(it->second);
		    Self::s_parents.push_back(partner_label);
		    Self::s_chain_id_to_label.insert(std::make_pair(it->second, chain_label));
		    id_to_label[id] = chain_label;
		    id++;

		    for(typename std::multimap<std::string, std::string>::const_iterator 
			  jt = chain_to_domain_group.lower_bound(it->second); jt != chain_to_domain_group.upper_bound(it->second); jt++)
		      if(id_to_label[id] >= 0)
			{
			  Self::s_parents[id_to_label[id]-1] = chain_label;
			  id++;
			}
		      else
			{
			  unsigned domain_group_label = Self::s_strings.size() + 1;
			  Self::s_strings.push_back(jt->first + "_" + jt->second);
			  Self::s_parents.push_back(chain_label);
			  id_to_label[id] = domain_group_label;
			  id++;

			  for(typename std::multimap<std::string, std::string>::const_iterator 
				kt = domain_group_to_domain.lower_bound(jt->second); kt != domain_group_to_domain.upper_bound(jt->second); kt++)
			    {
			      assert(id_to_label[id] >= 0);
			      Self::s_parents[id_to_label[id]-1] = domain_group_label;
			      id++;
			    }
			}
		  }
	    }

      }
  
    public:

      inline static unsigned get_number_of_labels(void)
      {
	return Self::s_strings.size();
      }

      inline static unsigned get_number_of_primitive_labels(void)
      {
	return Self::s_number_of_primitive_labels;
      }
  
      inline static Label get_parent_of(Label label)
      {
	assert(0 < label && label <=  Self::get_number_of_labels());
	return Self::s_parents[label - 1];
      }

      //! \brief Return the string representation of the labels.
      static std::string to_string(Label label)
      {
	assert(0 < label && label <=  Self::get_number_of_labels());
	return Self::s_strings[label - 1];
      }

      //! \brief Functor returning a pair classifying a particle.
      //! \details The first member is a boolean checking that the input particle is a partner.
      //! The second member is the corresponding primitive label.
      struct Primitive_label_classifier
      {

      public:

	template <class Particle>
	inline std::pair<bool, Label> operator()(const Particle& p)const
	{
	  if(p.is_fake() || !p.is_atom())
	    return std::make_pair(false, 0);
	
	  int res_id = p.residue_sequence_number();
	  std::ostringstream oss; 
	  oss << p.chain_identifier();
	  std::string chain_id = oss.str();
	  if(Self::s_residue_id_to_label.find(res_id) != Self::s_residue_id_to_label.end())
	    {
	      for(typename std::multimap<int, std::pair<std::string, Label> >::const_iterator
		    it = Self::s_residue_id_to_label.lower_bound(res_id);
		  it != Self::s_residue_id_to_label.upper_bound(res_id); it++)
		if(it->second.first.compare(chain_id) == 0)
		  return std::make_pair(true, it->second.second);  
	    }

	  //if residue id not found, look for complementary of domains
	  for(typename std::multimap<int, std::pair<std::string, Label> >::const_iterator
		it = Self::s_residue_id_to_label.lower_bound(-1);
	      it != Self::s_residue_id_to_label.upper_bound(-1); it++)
	    if(it->second.first.compare(chain_id) == 0)
	      return std::make_pair(true, it->second.second);
      
	  //if residue id not found at all, look for the chain
	  if(Self::s_chain_id_to_label.find(chain_id) != Self::s_chain_id_to_label.end())
	    return std::make_pair(true, Self::s_chain_id_to_label.find(chain_id)->second);

	  //if chain not found, look for the primitive top partner
	  if(Self::s_primitive_partner_complementary > 0)
	    return std::make_pair(true, Self::s_primitive_partner_complementary);

	  //if not found at all, return false
	  return std::make_pair(false, 0);
	}

      };
  
    };

    template <class Dummy>
    unsigned T_Loaded_label_traits<Dummy>::s_number_of_primitive_labels = 0;

    template <class Dummy>
    std::vector<typename T_Loaded_label_traits<Dummy>::Label> 
    T_Loaded_label_traits<Dummy>::s_parents;

    template <class Dummy>
    std::vector<std::string> 
    T_Loaded_label_traits<Dummy>::s_strings;

    template <class Dummy>
    std::multimap<int, std::pair<std::string, typename T_Loaded_label_traits<Dummy>::Label> > 
    T_Loaded_label_traits<Dummy>::s_residue_id_to_label;

    template <class Dummy>
    std::map<std::string, typename T_Loaded_label_traits<Dummy>::Label> 
    T_Loaded_label_traits<Dummy>::s_chain_id_to_label;

    template <class Dummy>
    int
    T_Loaded_label_traits<Dummy>::s_primitive_partner_complementary = -1;


    typedef T_Loaded_label_traits<> Loaded_label_traits;

  }//end namespace Models

}//end namespace SBL

#endif

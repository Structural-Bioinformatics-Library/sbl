// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                
//                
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

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _STL_SET_
#define _STL_SET_
#include <set>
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

#ifndef _BOOST_FILESYSTEM_HPP_
#define _BOOST_FILESYSTEM_HPP_
#include <boost/filesystem.hpp>
#endif

namespace SBL
{

  namespace Models
  {

    /**
       \addPackageInternalComponent{MolecularSystemLabelsTraits, 
       \struct T_Loaded_label_traits
       \copydoc SBL::Models::Loaded_label_traits
       }
    */
    template <class Dummy = void>
    struct T_Loaded_label_traits
    {

    public:

      typedef T_Loaded_label_traits<Dummy>  Self;

      typedef unsigned                      Label;

    private:

      static unsigned                         s_number_of_primitive_labels;

      static std::vector<Label>               s_parents;

      static std::vector<std::string>         s_strings;

	//map a residue to a pair <chain, label-domain>
      static std::multimap<int,  std::pair<std::string, Label> > s_residue_id_to_label;

	//map a chain id to its label
      static std::map<std::string, Label>                        s_chain_id_to_label;
  
    public:

      //! Total number of system's labels.
      inline static unsigned get_number_of_labels(void)
      {
	return Self::s_strings.size();
      }

      //! Number of primitive system's labels.
      inline static unsigned get_number_of_primitive_labels(void)
      {
	return Self::s_number_of_primitive_labels;
      }
  
      //! Return the parent label of the input label.
      inline static Label get_parent_of(Label label)
      {
	assert(0 < label && label <=  Self::get_number_of_labels());
	return Self::s_parents[label - 1];
      }

      //! Return the string representation of the label.
      static std::string to_string(Label label)
      {
	assert(0 < label && label <=  Self::get_number_of_labels());
	return "(" + Self::s_strings[label - 1] + ")";
      }

      //! \brief Functor returning a pair classifying a particle.
      //! \details The first member is a boolean checking that the input particle is a partner.
      //! The second member is the corresponding primitive label.
      struct Primitive_label_classifier
      {

      private:

	enum Load_type
	  {
	    NULL_TYPE,
	    TEMPLATE_OF_DOMAINS_TYPE,
	    ENUMERATION_OF_CHAINS_TYPE,
	    HIERARCHY_OF_CHAINS_TYPE
	  };

      private:
	
	std::string m_labels_file_name;

	bool        m_serialize_labels;

      private:

	//get the next line that is not a comment
	inline bool get_line(std::ifstream& in, std::string& line)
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

	inline std::pair<Load_type, std::string> get_load_type(std::string& line)
	{
	  std::istringstream iss_line(line);
	  std::string load_type, name;
	  iss_line >> load_type >> name;
	  if(load_type.compare("domains-template-begin") == 0)
	    return std::make_pair( TEMPLATE_OF_DOMAINS_TYPE, name);
	  else if(load_type.compare("chains-enumeration-begin") == 0)
	    return std::make_pair(ENUMERATION_OF_CHAINS_TYPE, name);
	  else if(load_type.compare("chains-hierarchy-begin") == 0)
	    return std::make_pair(HIERARCHY_OF_CHAINS_TYPE, name);
	  else
	    return std::make_pair(NULL_TYPE, "");
	}

	inline void load_domain_labels(std::istringstream& iss_line, std::vector<int>& residue_ids)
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
		  residue_ids.push_back(-1);
		  return;
		}

	      int pos = range.find_first_of("-");

	      //range is a unique residue
	      if(pos == std::string::npos)
		{
		  std::istringstream iss(range);
		  unsigned id;
		  iss >> id;
		  residue_ids.push_back(id);
		}
	      //range is a range of residues
	      else
		{
		  std::istringstream iss_1(range.substr(0, pos));
		  std::istringstream iss_2(range.substr(pos+1));
		  unsigned begin;
		  unsigned end;
		  iss_1 >> begin;
		  iss_2 >> end;
		  for(unsigned id = begin; id <= end; id++)
		    residue_ids.push_back(id);
		}
	      i++;
	    }		  
	}

	inline void load_template_of_domains(std::ifstream& in, const std::string& template_name, 
					     std::multimap<std::string, std::pair<std::string, std::vector<int> > >& template_to_domains)
	{
	  std::string line;
	  do
	    {
	      if(!this->get_line(in, line))
		continue;
	      if(line.compare("end") == 0)
		continue;

	      std::istringstream iss_line(line);
	      std::string domain_name;
	      iss_line >> domain_name;
	      std::vector<int> residue_ids;
	      this->load_domain_labels(iss_line, residue_ids);
	      template_to_domains.insert(std::make_pair(template_name, std::make_pair(domain_name, residue_ids)));
	    }
	  while(!in.eof() && line.compare("end") != 0);

	}

	inline void load_enumeration_of_chains(std::ifstream& in,  
					       std::map<std::string, std::string>& chain_to_template)
	{
	  std::string line;
	  do
	    {
	      if(!this->get_line(in, line))
		continue;
	      if(line.compare("end") == 0)
		continue;
	    
	      std::istringstream iss_line(line);
	      std::string chains;
	      iss_line >> chains;
	      std::string template_name;
	      if(!iss_line)
		{
		  template_name = "NONE";
		}
	      else
		{
		  std::string like_word;
		  iss_line >> like_word;
		  if(!iss_line || like_word.compare("") == 0)
		    template_name = "NONE";
		  else
		    iss_line >> template_name;
		}
	      for(unsigned i = 0; i < chains.size(); i++)
		chain_to_template.insert(std::make_pair(chains.substr(i,1), template_name));
	    }
	  while(!in.eof() && line.compare("end") != 0);
    
	}

	inline void load_hierarchy_of_chains(std::istringstream& iss, const std::string& parent_label,
					     std::multimap<std::string, std::string>& parent_to_child_labels)
	{
	  while(iss)
	    {
	      std::string child_label;
	      iss >> child_label;
	      if(!iss)
		continue;
	      if(child_label.compare("") == 0)
		continue;
	      parent_to_child_labels.insert(std::make_pair(parent_label, child_label));
	    }
	}

	inline void load_hierarchy_of_chains(std::ifstream& in,  
					     std::multimap<std::string, std::string>& parent_to_child_labels)
	{
	  std::string line;
	  do
	    {
	      if(!this->get_line(in, line))
		continue;
	      if(line.compare("end") == 0)
		continue;
	      std::istringstream iss_line(line);
	      std::string parent_label;
	      iss_line >> parent_label;
	      this->load_hierarchy_of_chains(iss_line, parent_label, parent_to_child_labels);
	    }
	  while(!in.eof() && line.compare("end") != 0);
    
	}

	inline void create_primitive_label(const std::string& label,
					   std::map<std::string, int>& name_to_label)
	{
	  Self::s_number_of_primitive_labels++;
	  Self::s_strings.push_back(label);
	  Self::s_parents.push_back(Self::s_number_of_primitive_labels);
	  name_to_label.insert(std::make_pair(Self::s_strings.back(), Self::s_number_of_primitive_labels));
	}

	inline void create_primitive_labels(const std::map<std::string, std::string>& chain_to_template,
					    const std::multimap<std::string, std::pair<std::string, std::vector<int> > >& template_to_domains,
					    std::map<std::string, int>& name_to_label)
	{
	  for(typename std::map<std::string, std::string>::const_iterator 
		it = chain_to_template.begin(); it != chain_to_template.end(); it++)
	    if(it->second.compare("NONE") == 0)
	      {
		this->create_primitive_label(it->first, name_to_label);
	      }
	    else
	      {
		typename std::multimap<std::string, std::pair<std::string, std::vector<int> > >::const_iterator
		  jt_end = template_to_domains.upper_bound(it->second);
		for(typename std::multimap<std::string, std::pair<std::string, std::vector<int> > >::const_iterator
		      jt = template_to_domains.lower_bound(it->second);  jt != jt_end; jt++)
		  this->create_primitive_label(it->first + "/" + jt->second.first, name_to_label);
	      }
	
	}

	inline void create_hierarchical_label(const std::string& label,
					      std::map<std::string, int>& name_to_label)
	{
	  Self::s_strings.push_back(label);
	  Self::s_parents.push_back(Self::s_strings.size());
	  name_to_label.insert(std::make_pair(Self::s_strings.back(), Self::s_strings.size()));
	}

	inline void make_hierarchy(const std::string& parent, const std::string& child,
				   std::map<std::string, int>& name_to_label)
	{
	  Self::s_parents[name_to_label[child] - 1] = name_to_label[parent];
	}

	inline void create_hierarchical_labels(const std::multimap<std::string, std::string>& parent_to_child_labels,
					       const std::map<std::string, std::string>& chain_to_template,
					       const std::multimap<std::string, std::pair<std::string, std::vector<int> > >& template_to_domains,
					       std::map<std::string, int>& name_to_label)
	{
	  std::set<std::string> labels;
	  //first create the hierarchy with the chains having domains
	  for(typename std::map<std::string, std::string>::const_iterator 
		it = chain_to_template.begin(); it != chain_to_template.end(); it++)
	    if(it->second.compare("NONE") != 0)
	      {
		labels.insert(it->first);
		this->create_hierarchical_label(it->first, name_to_label);
		Self::s_chain_id_to_label.insert(std::make_pair(it->first, name_to_label[it->first]));
		typename std::multimap<std::string, std::pair<std::string, std::vector<int> > >::const_iterator
		  jt_end = template_to_domains.upper_bound(it->second);
		for(typename std::multimap<std::string, std::pair<std::string, std::vector<int> > >::const_iterator
		      jt = template_to_domains.lower_bound(it->second);  jt != jt_end; jt++)
		  this->make_hierarchy(it->first, it->first  + "/" + jt->second.first, name_to_label);
	      }
	    else
	      {
		labels.insert(it->first);
		Self::s_chain_id_to_label.insert(std::make_pair(it->first, name_to_label[it->first]));
	      }
	    

	  //second create the hierarchy with parent_to_child_labels
	  for(typename std::multimap<std::string, std::string>::const_iterator 
		it = parent_to_child_labels.begin(); it != parent_to_child_labels.end(); it++)
	    {
	      if(labels.find(it->first) == labels.end())
		{
		  this->create_hierarchical_label(it->first, name_to_label);
		  labels.insert(it->first);
		}
	      this->make_hierarchy(it->first, it->second, name_to_label);
	    }
	}

	inline void register_residue_ids(const std::map<std::string, std::string>& chain_to_template,
					 const std::multimap<std::string, std::pair<std::string, std::vector<int> > >& template_to_domains,
					 std::map<std::string, int>& name_to_label)
	{
	  for(typename std::map<std::string, std::string>::const_iterator 
		it = chain_to_template.begin(); it != chain_to_template.end(); it++)
	    if(it->second.compare("NONE") != 0)
	      {
		for(typename std::multimap<std::string, std::pair<std::string, std::vector<int> > >::const_iterator
		      jt = template_to_domains.lower_bound(it->second); jt != template_to_domains.upper_bound(it->second); jt++)
		  {
		    std::pair<std::string, std::vector<int> > p = jt->second;
		    for(unsigned i = 0; i < p.second.size(); i++)
		      Self::s_residue_id_to_label.insert(std::make_pair(p.second[i], std::make_pair(it->first, name_to_label[it->first  + "/" + p.first])));
		  }
	      }
	    
	}

	inline void load_labels_from_file(const std::string& file_name)
	{
	  Self::s_number_of_primitive_labels = 0;
	  Self::s_parents.clear();
	  Self::s_strings.clear();
	  Self::s_residue_id_to_label.clear();
	  Self::s_chain_id_to_label.clear();

	  std::multimap<std::string, std::pair<std::string, std::vector<int> > > template_to_domains;
	  std::map<std::string, std::string>                                     chain_to_template;
	  std::multimap<std::string, std::string>                                parent_to_child_labels;

	  //load labels from a file and make sure that there is no overlap
	  //between the primitive labels
	  std::ifstream in(file_name.c_str());
	  assert(in.is_open());

	  while(!in.eof())
	    {
	      std::string line;
	      if(!this->get_line(in, line))
		continue;

	      std::pair<Load_type, std::string> pair = this->get_load_type(line);
	      switch(pair.first)
		{
		case TEMPLATE_OF_DOMAINS_TYPE    : this->load_template_of_domains(in, pair.second, template_to_domains); break;
		case ENUMERATION_OF_CHAINS_TYPE  : this->load_enumeration_of_chains(in, chain_to_template);break;
		case HIERARCHY_OF_CHAINS_TYPE    : this->load_hierarchy_of_chains(in, parent_to_child_labels);break;
		default : assert(false);
		}
	    }
	  in.close();

	  std::map<std::string, int> name_to_label;
	  //First, create all the primitive labels
	  this->create_primitive_labels(chain_to_template, template_to_domains, name_to_label);

	  //Second, create all the hierarchical labels
	  this->create_hierarchical_labels(parent_to_child_labels, chain_to_template, template_to_domains, name_to_label);

	  //Third, associate the residues ids to the primitive labels
	  this->register_residue_ids(chain_to_template, template_to_domains, name_to_label);
	}

      public:

	inline void set_serialize_labels(bool b)
	{
	  this->m_serialize_labels = b;
	}

	inline bool get_serialize_labels(void)const
	{
	  return this->m_serialize_labels;
	}

	inline bool set_options(boost::program_options::options_description& options)
	{
	  options.add_options()
	    ("loaded-labels",boost::program_options::value<std::string>(&this->m_labels_file_name),"Specification file name for loaded labels")
	    ("serialize-labels",boost::program_options::value<bool>(&this->m_serialize_labels)->default_value(false)->implicit_value(true),"Tag checking that labels are serialized with the particles.");
	  return true;
	}

	inline bool check_options(std::string& message)const
	{
	  std::ifstream in(this->m_labels_file_name.c_str());
	  if(!in.is_open())
	    {
	      message = "Error: cannot open specification file for labels: " + this->m_labels_file_name;
	      return false;
	    }
	  else
	    in.close();
	  return true;
	}

	inline std::string get_output_prefix(void)const
	{
	  boost::filesystem::path path(this->m_labels_file_name);
	  std::ostringstream prefix_oss;
	  prefix_oss << "_loaded_labels_"  << path.stem().string() << "_";
	  return prefix_oss.str();
	}

	inline bool load(bool verbose, std::ostream& out)
	{
	  this->load_labels_from_file(this->m_labels_file_name);
	  if(verbose)
	    {
	      out << "Attribution of labels:" << std::endl;
	      out << "-- number of loaded primitive labels:" << Self::get_number_of_primitive_labels() << std::endl;
	      out << "-- number of loaded labels:" << Self::get_number_of_labels() << std::endl;
	      out << "-- loaded labels with their parents:" << std::endl;
	      for(unsigned i = 1; i <= Self::get_number_of_labels(); i++)
		out << "-- -- " << Self::to_string(i) << " child of "  << Self::to_string(Self::get_parent_of(i)) << std::endl;
	    }
	  return true;
	}

	template <class Particle>
	inline std::pair<bool, Label> operator()(const Particle& p)const
	{
	  if(p.is_fake())
	    return std::make_pair(false, 0);
	
	  int res_id = p.residue_sequence_number();
	  std::ostringstream oss; 
	  oss << p.chain_identifier();
	  std::string chain_id = oss.str();
	  for(typename std::multimap<int, std::pair<std::string, Label> >::const_iterator
		it = Self::s_residue_id_to_label.lower_bound(res_id);
	      it != Self::s_residue_id_to_label.upper_bound(res_id); it++)
	    if(it->second.first.compare(chain_id) == 0)
	      return std::make_pair(true, it->second.second);  

	  //if residue id not found, look for complementary of domains
	  for(typename std::multimap<int, std::pair<std::string, Label> >::const_iterator
		it = Self::s_residue_id_to_label.lower_bound(-1);
	      it != Self::s_residue_id_to_label.upper_bound(-1); it++)
	    {
	      if(it->second.first.compare(chain_id) == 0)
		return std::make_pair(true, it->second.second);
	    }
      
	  //if residue id not found at all, look for the chain
	  if(Self::s_chain_id_to_label.find(chain_id) != Self::s_chain_id_to_label.end())
	    return std::make_pair(true, Self::s_chain_id_to_label.find(chain_id)->second);

	  //if not found at all, return false
	  return std::make_pair(false, 0);
	}

      };//end class Primitive_label_classifier
  
    };//end class Loaded_label_traits

    template <class Dummy>
    unsigned T_Loaded_label_traits<Dummy>::s_number_of_primitive_labels = 0;

    template <class Dummy>
    std::vector<typename T_Loaded_label_traits<Dummy>::Label> 
    T_Loaded_label_traits<Dummy>::s_parents;

    template <class Dummy>
    std::vector<std::string> 
    T_Loaded_label_traits<Dummy>::s_strings;

    template <class Dummy>
    std::multimap<int,  std::pair<std::string, typename T_Loaded_label_traits<Dummy>::Label> > 
    T_Loaded_label_traits<Dummy>::s_residue_id_to_label;

    template <class Dummy>
    std::map<std::string, typename T_Loaded_label_traits<Dummy>::Label>
    T_Loaded_label_traits<Dummy>::s_chain_id_to_label;

    /**
       \addPackageComponent{MolecularSystemLabelsTraits, Loaded_label_traits,
       Model of MolecularSystemLabelTraits for molecular complexes defined in a file,

       \details The specification follows these rules:
       
       \li template of domains: when several chains share the same set
       of domains\, it is natural to define only once the domains as a
       template\, and use this template for each chain. A template
       starts with the command <b>domains-template-begin
       \<template-name\></b> and terminates with the command
       <b>end</b>. To add a domain to the template\, use the following
       syntax: <b>\<domain-name\> [resid-resid|resid|*] [...] </b>. The
       first argument is the name of the domain\, while all the
       following arguments define the residues in the domain:
       <b>resid</b> for a specific residue\, <b>resid-resid</b> for a
       range of residues\, and <b>*</b> for all residues that were not
       included in any other domain of the template. Note that
       <b>*</b> can be used only for one domain in the template and
       without any other residue's id specification for this
       domain. 
       
       \li chains enumeration: enumerating the chains consist on
       specifying which chains have an associated label\, and possibly
       associating a template of domains to the chains. A enumeration
       starts with the command <b>chains-enumeration-begin</b> and
       terminates with the command <b>end</b>. To specify a chain\, use
       the following syntax: <b>\<chains\> [like \<template-name\>]
       </b>. The first argument is a list of chains to specify in the
       same way : each chain is represented by its id\, that is one
       character. The second optional argument allows to specify a
       template of domains to all the specified chains. If no template
       of domains is given\, the entire chains are considered. As a
       result\, one primitive label will be created for each specified
       chain with no template of domains\, and one hierarchical label
       for each specified chain with a template of domains. Each such
       label has the name of the chain. Furthermore\, for each chain
       decomposed into domains\, there is one primitive label per
       domain with name the concatenation of the name of the chain
       with the name of the domain.
       
       \li chains' hierarchy: the chains' hierarchy defines a way to
       group hierarchically the chains. A hierarchy starts with the
       command <b>chains-hierarchy-begin</b> and terminates with the
       command <b>end</b>. To specify a hierarchy\, use the following
       syntax: <b>\<label-name\> chain|\<label-name\> [...] </b>. The
       first argument is the name of hierarchical label\, while all the
       following arguments are the name of specified chains or other
       existing hierarchical labels to be grouped under the first hierarchical
       label.

       The next example shows a configuration file for representing
       the contacts within the domains within a homo-trimer (EFF-1):

       \include "../demos/data/secret-C_elegans-EFF-1-partners.txt"
       
       }
    */
    struct Loaded_label_traits : public T_Loaded_label_traits<>
    {
    };

  }//end namespace Models

}//end namespace SBL

#endif

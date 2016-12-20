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
//                 Simon Marillet <simon.marillet@inria.fr>
//                
//                
#ifndef _SBL_MODELS_SEQUENCES_LOADER_HPP_
#define _SBL_MODELS_SEQUENCES_LOADER_HPP_

/** \file src/Earth_mover_distance/Sequences_loader.hpp
   \brief Loader for exactly two sequences.
   \author T. Dreyfus and S. Marillet
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :\n

   \li boost/program_options
   
*/

#ifndef _SBL_MODULE_LOADER_BASE_HPP_
#include <SBL/IO/Loader_base.hpp>
#endif

#ifndef _STL_ASSERT_
#define _STL_ASSERT_
#include <assert.h>
#endif

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

namespace SBL
{

  namespace Models
  {

    //List of classes
    template <class FT> class T_Sequences_loader;


    /**
       \sbl_add_package_main_class{Earth_mover_distance, T_Sequences_loader,
       Loader for exactly two sequences.

       \tparam FT  Representation of a weight.
       }
    */
    template <class FT>
    class T_Sequences_loader : public SBL::IO::Loader_base
    {

      //Types

    public:
  
      typedef T_Sequences_loader<FT>                              Self;

      typedef SBL::IO::Loader_base                                Base;


      //! \name Attributes
      //! @{

    private:

      //! @}
      //! \name Constructors
      //! @{
    
    public:

      //! Default constructor
      inline T_Sequences_loader(void);

      //! @}
      //! \name Options Descriptions
      //! @{
    
    public:

      //! Check that the parsed options are valid for this loader.
      inline bool check_options(std::string& message)const;

      //! @}
      //! \name Output Prefix
      //! @{
    
    public:

      //! Access to the output prefix of this loader.
      inline std::string get_name(void)const
      {
	return "SBL::Models::T_Sequences_loader";
      }

      //! Access to the output prefix of this loader.
      inline std::string get_output_prefix(void)const;

      //! @}
      //! \name Data Management
      //! @{
    
    public:

      inline boost::program_options::options_description add_options(void)const;

      //! Once the command line options were parsed, build the containers of weights from the input files.
      inline bool load(unsigned verbose = false, std::ostream& out = std::cout);

      //! Print high level statistics on the loaded weights.
      inline void statistics(std::ostream& out)const;

      //! @}

    };//end class T_Sequences_loader

    //Implementation

    template <class FT>
    std::vector<std::string> T_Sequences_loader<FT>::s_filenames;

    template <class FT>
    std::string T_Sequences_loader<FT>::s_sequence_type = "aa";

    template <class FT>
    T_Sequences_loader<FT>::
    T_Sequences_loader(void)
      : Base()
    {
    }

    template <class FT>
    boost::program_options::options_description
    T_Sequences_loader<FT>::
    add_options(void)const
    {
      boost::program_options::options_description options("Sequences loader");
      options.add_options()
	("count-files", boost::program_options::value<std::vector<std::string> >(Self::s_filenames),
	 "Sequence count files (exactly two)")
	("seq-type", boost::program_options::value<std::string>(Self::s_sequence_type)->default_value("aa"),
	 "Sequence type ('nt' or 'aa' for nucleotides or amino-acids)");
      return options;
    }

    template <class FT>
    std::string
    T_Sequences_loader<FT>::
    get_output_prefix(void)const
    {
      std::ostringstream prefix_oss;
      for(std::size_t i = 0; i < Self::s_filenames.size(); i++)
	{
	  std::size_t pos = Self::s_filenames[i].find_last_of('/');
	  if(pos == std::string::npos) pos = 0;
	  else pos+=1;
	  std::size_t j = Self::s_filenames.find_last_of('.');
	  if(j == std::string::npos)
	    j = Self::s_filenames.size();
	  std::string sub_file_name = Self::s_filenames.substr(pos, j - pos);
	  prefix_oss << "_count_file_" << sub_file_name << "_";
	}
      
      return prefix_oss.str();
    }

    template <class FT>
    bool
    T_Sequences_loader<FT>::
    check_options(std::string& message)const
    {
      std::ostringstream oss;
      oss << "Error: ";

      if(Self::s_filenames.size() != 2)
	{
	  oss << "You have to provide exactly 2 input sequences.";
	  message = oss.str();
	  return false;
	}
      for(std::size_t i = 0; i < Self::s_filenames.size(); i++)
	{
	  std::ifstream in(Self::s_filenames.c_str());
	  if(!in.is_open())
	    {
	      oss << "Cannot open " << Self::s_filenames[i] << " .";
	      message = oss.str();
	      return false;
	    }
	  
	}
      
      return true;
    }

    template <class FT>
    bool
    T_Sequences_loader<FT>::
    load(unsigned verbose, std::ostream& out)
    {
      std::vector<EMD_vertices_accessor::Weighted_vertex> cont;
      std::vector<double> weights1, weights2;
      double total_weight1 = load_weights(fpath1, weights1),
	total_weight2 = load_weights(fpath2, weights2);

      if (normalize)
	{
	  for (unsigned i = 0; i < weights1.size(); i++)
	    cont1.push_back(EMD_vertices_accessor::Weighted_vertex(i, weights1[i] / total_weight1));
	  for (unsigned i = 0; i < weights2.size(); i++)
	    cont2.push_back(EMD_vertices_accessor::Weighted_vertex(i, weights2[i] / total_weight2));
	}
      else
	{
	  for (unsigned i = 0; i < weights1.size(); i++)
	    cont1.push_back(EMD_vertices_accessor::Weighted_vertex(i, weights1[i]));

	  for (unsigned i = 0; i < weights2.size(); i++)
	    cont2.push_back(EMD_vertices_accessor::Weighted_vertex(i, weights2[i])); 	  
	}

      if(verbose)
	this->statistics(out);

      return true;
    }

    template <class FT>
    void
    T_Sequences_loader<FT>::
    statistics(std::ostream& out)const
    {
      out << "Number of loaded vertices / edges: " << boost::num_vertices(this->m_graph) << " / " << boost::num_edges(this->m_graph) << std::endl;
    }

  }//end namespace Models

}//end namespace SBL


#endif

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
#ifndef _SBL_MODELS_WEIGHTS_FILE_LOADER_HPP_
#define _SBL_MODELS_WEIGHTS_FILE_LOADER_HPP_

/** \file Weights_file_loader.hpp
   \brief Loader for one or more txt files listing weights.
   \author Tom Dreyfus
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
    template <class FT> class T_Weights_file_loader;


    /**
       \sbl_add_package_main_class{MolecularGeometryLoader, T_Weights_file_loader,
       Loader for one or more txt files listing weights,

       \tparam FT  Representation of a weight.
       }
    */
    template <class FT>
    class T_Weights_file_loader : public SBL::IO::Loader_base
    {

      //Types

    public:
  
      typedef T_Weights_file_loader<FT>            Self;

      typedef SBL::IO::Loader_base            Base;

      //! List of weights in a file.
      typedef std::vector<FT>                       Weight_vector;

      //! \name Attributes
      //! @{

    private:

      //! Containers for the weights, one per file.
      std::vector<Weight_vector>                 m_weights;

      //! File names listing the weights.
      static std::vector<std::string>            s_file_names;

      static bool                                s_perturb_weights;

      //! @}
      //! \name Constructors
      //! @{
    
    public:

      //! Default constructor
      inline T_Weights_file_loader(void);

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
	return "SBL::Modules::T_Weights_file_loader";
      }

      //! Access to the output prefix of this loader.
      inline std::string get_output_prefix(void)const;

      //! @}
      //! \name Data Management
      //! @{
    
    public:

      inline boost::program_options::options_description add_options(void)const;

      //! Access to all the containers of weights (const).
      inline const std::vector<Weight_vector>& get_all_data(void)const;

      //! Access to all the containers of weights.
      inline std::vector<Weight_vector>& get_all_data(void);

      //! Number of containers of weights.
      inline unsigned get_number_of_data(void)const;

      //! ith container of weights corresponding to the ith input file (const).
      inline const Weight_vector& get_data(unsigned i)const;

      //! ith container of weights corresponding to the ith input file.
      inline Weight_vector& get_data(unsigned i);

      //! Container of weights (use only if one input file was provided) (const).
      inline const Weight_vector& get_data(void)const;

      //! Container of weights (use only if one input file was provided).
      inline Weight_vector& get_data(void);

      //! Once the command line options were parsed, build the containers of weights from the input files.
      inline bool load(bool verbose = false, std::ostream& out = std::cout);

      //! Print high level statistics on the loaded weights.
      inline void statistics(std::ostream& out)const;

      //! @}

    };//end class T_Weights_file_loader

    //Implementation

    template <class FT>
    std::vector<std::string> T_Weights_file_loader<FT>::s_file_names;

    template <class FT>
    bool T_Weights_file_loader<FT>::s_perturb_weights = false;

    template <class FT>
    T_Weights_file_loader<FT>::
    T_Weights_file_loader(void)
      : Base()
    {
    }

    template <class FT>
    boost::program_options::options_description 
    T_Weights_file_loader<FT>::
    add_options(void)const
    {
      boost::program_options::options_description options("Heights loader");
      options.add_options()
	("heights-file",
	 boost::program_options::value<std::vector<std::string> >(&Self::s_file_names), 
	 "Input text file of heights ")
	("perturb-heights",
	 boost::program_options::value<bool>(&Self::s_perturb_weights)->default_value(false)->implicit_value(true), 
	 "Perturb the heights such that there is no identical heights, but the order remains the same for previously different heights (default is false) ");
      return options;
    }

    template <class FT>
    const std::vector<typename T_Weights_file_loader<FT>::Weight_vector>&
    T_Weights_file_loader<FT>::
    get_all_data(void)const
    {
      return this->m_weights;
    }

    template <class FT>
    std::vector<typename T_Weights_file_loader<FT>::Weight_vector>&
    T_Weights_file_loader<FT>::
    get_all_data(void)
    {
      return this->m_weights;
    }

    template <class FT>
    unsigned
    T_Weights_file_loader<FT>::
    get_number_of_data(void)const
    {
      return this->m_weights.size();
    }

    template <class FT>
    const typename T_Weights_file_loader<FT>::Weight_vector&
    T_Weights_file_loader<FT>::
    get_data(unsigned i)const
    {
      assert(i < this->get_number_of_data());
      return this->m_weights[i];
    }

    template <class FT>
    typename T_Weights_file_loader<FT>::Weight_vector&
    T_Weights_file_loader<FT>::
    get_data(unsigned i)
    {
      assert(i < this->get_number_of_data());
      return this->m_weights[i];
    }

    template <class FT>
    const typename T_Weights_file_loader<FT>::Weight_vector&
    T_Weights_file_loader<FT>::
    get_data(void)const
    {
      assert(this->get_number_of_data() == 1);
      return this->m_weights[0];
    }

    template <class FT>
    typename T_Weights_file_loader<FT>::Weight_vector&
    T_Weights_file_loader<FT>::
    get_data(void)
    {
      assert(this->get_number_of_data() == 1);
      return this->m_weights[0];
    }

    template <class FT>
    std::string
    T_Weights_file_loader<FT>::
    get_output_prefix(void)const
    {
      std::ostringstream prefix_oss;
      for(unsigned index = 0; index < Self::s_file_names.size(); index++)
	{
	  int i = Self::s_file_names[index].find_last_of('/');
	  if(i == std::string::npos) i = 0;
	  else i+=1;
	  int j = Self::s_file_names[index].find_last_of('.');
	  if(j == std::string::npos)  j = Self::s_file_names[index].size();
	  std::string sub_file_name = Self::s_file_names[index].substr(i, j - i);
	  prefix_oss << "_f_" << sub_file_name << "_";
	}
  

      return prefix_oss.str();
    }

    template <class FT>
    bool
    T_Weights_file_loader<FT>::
    check_options(std::string& message)const
    {
      std::ostringstream oss;
      oss << "Error: ";
      for(unsigned i = 0; i < Self::s_file_names.size(); i++)
	{
	  std::ifstream in(Self::s_file_names[i].c_str());
	  if(!in.is_open())
	    {
	      oss << "Cannot open " << Self::s_file_names[i] << " .";
	      message = oss.str();
	      return false;
	    }
	  in.close();
	}

      return true;
    }

    template <class FT>
    bool
    T_Weights_file_loader<FT>::
    load(bool verbose, std::ostream& out)
    {
      this->m_weights.clear();
      for(unsigned i = 0; i < Self::s_file_names.size(); i++)
	{
	  std::multimap<FT, unsigned> sorted_weights;
	  unsigned index = 0;
	  std::ifstream in(Self::s_file_names[i].c_str());
	  this->m_weights.push_back(Weight_vector());
	  while(!in.eof())
	    {
	      FT w;
	      try
		{
		  in >> w;
		  if(in.eof())
		    continue;
		  if(sorted_weights.find(w) != sorted_weights.end())
		    {
		      if(!Self::s_perturb_weights)
			{
			  std::cerr << "Error: identical weights found, you should perturb your weights (option --perturb-weights)" << std::endl;
			  exit(EXIT_FAILURE);
			}
		    }

		  sorted_weights.insert(std::make_pair(w, index));
		  this->m_weights.back().push_back(w);
		  index++;
		}
	      catch(std::exception e)
		{
		  std::cerr << "Error while parsing the file " << Self::s_file_names[i] << std::endl;
		  return false;
		}
	    }
  
	  in.close();

	  if(Self::s_perturb_weights)
	    {

	      typename std::multimap<FT, unsigned>::const_iterator it = sorted_weights.begin(); 
	      typename std::multimap<FT, unsigned>::const_iterator last = sorted_weights.begin(); 
	      it++;
	      FT interval = it->first - last->first;
	      for(; it != sorted_weights.end(); it++, last++)
		if(it->first - last->first > 0 && it->first - last->first < interval)
		  interval = it->first - last->first;
	      if(verbose)
		out << "Perturbation of all weights with delta: " << interval << std::endl;
	      for(unsigned j = 0; j < this->m_weights.back().size(); j++)
		{
		  this->m_weights.back()[j] += (double)rand() / (double)RAND_MAX * interval;
		  if(this->m_weights.back()[j] > 0)
		    std::cerr << this->m_weights.back()[j] << std::endl;
		}
	    }
	  
	}

      if(verbose)
	this->statistics(out);

      return true;
    }

    template <class FT>
    void
    T_Weights_file_loader<FT>::
    statistics(std::ostream& out)const
    {
      out << "Number of loaded data: " << this->m_weights.size() << std::endl;
      for(unsigned i = 0; i < this->m_weights.size(); i++)
	out << "-- Number of loaded weights: " << this->m_weights[i].size() << std::endl;
    }

  }//end namespace Models

}//end namespace SBL


#endif

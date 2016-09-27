// Copyright (c) 2008-2016 Inria Sophia Antipolis - Méditerranée (France).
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
//                 Dorian Mazauric <dorian.mazauric@inria.fr>
//                
//    
#ifndef _WEIGHTED_POINTS_D_LOADER_HPP_
#define _WEIGHTED_POINTS_D_LOADER_HPP_

/** \file Weighted_points_d_loader.hpp
   \brief Loader for one or more txt files listing dD points.
   \author Frederic Cazals and Tom Dreyfus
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

  namespace IO
  {

    //List of classes
    template <class PointD, class WeightType> class T_Weighted_points_d_loader;


    template <class PointD, class WeightType>
    class T_Weighted_points_d_loader : public SBL::IO::Loader_base
    {

      //Types

    public:
  
      typedef T_Weighted_points_d_loader<PointD, WeightType>            Self;

      typedef SBL::IO::Loader_base                                      Base;

      //! Representation of a point.
      typedef PointD                                                    Point;

      //! Representation of a weighted point.
      typedef std::pair<PointD, WeightType>                             Weighted_point;

      //! List of weighted points in a file.
      typedef std::vector<Weighted_point>                               Weighted_point_ensemble;

      //! \name Attributes
      //! @{

    private:

      //! File names listing the points.
      static std::vector<std::string>             s_points_file_names;

      //! File names listing the weights.
      static std::vector<std::string>             s_weights_file_names;

      //! Containers for the points, one per file.
      std::vector<Weighted_point_ensemble>        m_weighted_points;

      //! @}
      //! \name Constructors
      //! @{
    
    public:

      //! Default constructor
      inline T_Weighted_points_d_loader(void);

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

      inline boost::program_options::options_description add_options(void)const;

      inline std::string get_name(void)const;

      //! Access to the output prefix of this loader.
      inline std::string get_output_prefix(void)const;

      //! @}
      //! \name Data Management
      //! @{
    
    public:
      
      //! Number of containers of points.
      inline unsigned get_number_of_loaded_data(void)const;

      //! ith container of points corresponding to the ith input file (const).
      inline const Weighted_point_ensemble& get_data(unsigned i)const;

      //! ith container of points corresponding to the ith input file.
      inline Weighted_point_ensemble& get_data(unsigned i);

      //! Container of points (use only if one input file was provided) (const).
      inline const Weighted_point_ensemble& get_data(void)const;

      //! Container of points (use only if one input file was provided).
      inline Weighted_point_ensemble& get_data(void);

      //! Once the command line options were parsed, build the containers of points from the input files.
      inline bool load(unsigned verbose = false, std::ostream& out = std::cout);

      //! Print high level statistics on the loaded points.
      inline void statistics(std::ostream& out)const;

      //! @}

    };//end class T_Weighted_points_d_loader

    //Implementation

    template <class PointD, class WeightType>
    std::vector<std::string> T_Weighted_points_d_loader<PointD, WeightType>::s_points_file_names;

    template <class PointD, class WeightType>
    std::vector<std::string> T_Weighted_points_d_loader<PointD, WeightType>::s_weights_file_names;

    template <class PointD, class WeightType>
    T_Weighted_points_d_loader<PointD, WeightType>::
    T_Weighted_points_d_loader(void)
      : Base()
    {
    }

    template <class PointD, class WeightType>
    boost::program_options::options_description
    T_Weighted_points_d_loader<PointD, WeightType>::add_options(void)const
    {
      boost::program_options::options_description options( "D-dimensional Points loader");
      options.add_options()
	("points-file",
	 boost::program_options::value<std::vector<std::string> >(&Self::s_points_file_names), 
	 "Input text file of d-dimensional points")
	("weights-file",
	 boost::program_options::value<std::vector<std::string> >(&Self::s_weights_file_names), 
	 "Input text file of weights, one per d-dimensional points file");
      return options;
    }
    
    template <class PointD, class WeightType>
    unsigned
    T_Weighted_points_d_loader<PointD, WeightType>::
    get_number_of_loaded_data(void)const
    {
      return this->m_weighted_points.size();
    }

    template <class PointD, class WeightType>
    const typename T_Weighted_points_d_loader<PointD, WeightType>::Weighted_point_ensemble&
    T_Weighted_points_d_loader<PointD, WeightType>::
    get_data(unsigned i)const
    {
      assert(i < this->get_number_of_loaded_data());
      return this->m_weighted_points[i];
    }

    template <class PointD, class WeightType>
    typename T_Weighted_points_d_loader<PointD, WeightType>::Weighted_point_ensemble&
    T_Weighted_points_d_loader<PointD, WeightType>::
    get_data(unsigned i)
    {
      assert(i < this->get_number_of_loaded_data());
      return this->m_weighted_points[i];
    }

    template <class PointD, class WeightType>
    const typename T_Weighted_points_d_loader<PointD, WeightType>::Weighted_point_ensemble&
    T_Weighted_points_d_loader<PointD, WeightType>::
    get_data(void)const
    {
      assert(this->get_number_of_loaded_data() == 1);
      return this->m_weighted_points[0];
    }

    template <class PointD, class WeightType>
    typename T_Weighted_points_d_loader<PointD, WeightType>::Weighted_point_ensemble&
    T_Weighted_points_d_loader<PointD, WeightType>::
    get_data(void)
    {
      assert(this->get_number_of_loaded_data() == 1);
      return this->m_weighted_points[0];
    }

    template <class PointD, class WeightType>
    std::string
    T_Weighted_points_d_loader<PointD, WeightType>::
    get_name(void)const
    {
      return "SBL::Models::T_Weighted_points_d_loader";
    }

    template <class PointD, class WeightType>
    std::string
    T_Weighted_points_d_loader<PointD, WeightType>::
    get_output_prefix(void)const
    {
      std::ostringstream prefix_oss;
      for(unsigned index = 0; index < Self::s_points_file_names.size(); index++)
	{
	  std::size_t i = Self::s_points_file_names[index].find_last_of('/');
	  if(i == std::string::npos) i = 0;
	  else i+=1;
	  std::size_t j = Self::s_points_file_names[index].find_last_of('.');
	  if(j == std::string::npos)  j = Self::s_points_file_names[index].size();
	  std::string sub_points_file_name = Self::s_points_file_names[index].substr(i, j - i);
	  
	  i = Self::s_weights_file_names[index].find_last_of('/');
	  if(i == std::string::npos) i = 0;
	  else i+=1;
	  j = Self::s_weights_file_names[index].find_last_of('.');
	  if(j == std::string::npos)  j = Self::s_weights_file_names[index].size();
	  std::string sub_weights_file_name = Self::s_weights_file_names[index].substr(i, j - i);
	  prefix_oss << "_points_file_" << sub_points_file_name << "__weights_file_" << sub_weights_file_name << "_";
	}
  

      return prefix_oss.str();
    }

    template <class PointD, class WeightType>
    bool
    T_Weighted_points_d_loader<PointD, WeightType>::
    check_options(std::string& message)const
    {
      std::ostringstream oss;
      oss << "Error: ";
      if(Self::s_points_file_names.size() != Self::s_weights_file_names.size())
	{
	  oss << "Number of points files (" << Self::s_points_file_names.size() << ") should be exactly the number of weights files (" << Self::s_weights_file_names.size() << ").";
	  message = oss.str();
	  return false;
	}
      
      for(unsigned i = 0; i < Self::s_points_file_names.size(); i++)
	{
	  std::ifstream in(Self::s_points_file_names[i].c_str());
	  if(!in.is_open())
	    {
	      oss << "Cannot open " << Self::s_points_file_names[i] << " .";
	      message = oss.str();
	      return false;
	    }
	  in.close();
	}

      return true;
    }

    template <class PointD, class WeightType>
    bool
    T_Weighted_points_d_loader<PointD, WeightType>::
    load(unsigned verbose, std::ostream& out)
    {
      this->m_weighted_points.clear();
      for(unsigned i = 0; i < Self::s_points_file_names.size(); i++)
	{
	  std::ifstream pin(Self::s_points_file_names[i].c_str());
	  std::ifstream win(Self::s_weights_file_names[i].c_str());
	  this->m_weighted_points.push_back(Weighted_point_ensemble());
	  while(!pin.eof())
	    {
	      Weighted_point wp;
	      wp.second = 0;
	      try
		{
		  //waiting that a better solution is implemented for checking a line format
		  std::string line;
		  std::getline(pin, line);
		  if(line.size() < 2)
		    continue;
		  std::istringstream iss(line);
		  iss >> wp.first;
		  win >> wp.second;
		  this->m_weighted_points.back().push_back(wp);
		}
	      catch(std::exception e)
		{
		  std::cerr << "Error while parsing the files " << Self::s_points_file_names[i] << " or " << Self::s_weights_file_names[i] << std::endl;
		  pin.close();
		  win.close();
		  return false;
		}
	    }
  
	  pin.close();
	  win.close();
	}

      if(verbose)
	this->statistics(out);

      return true;
    }

    template <class PointD, class WeightType>
    void
    T_Weighted_points_d_loader<PointD, WeightType>::
    statistics(std::ostream& out)const
    {
      out << "Number of loaded data: " << this->m_weighted_points.size() << std::endl;
      for(unsigned i = 0; i < this->m_weighted_points.size(); i++)
	out << "-- Number of loaded weighted points in ensemble: " << this->m_weighted_points[i].size() << std::endl;
    }

  }//end namespace IO

}//end namespace SBL

#endif

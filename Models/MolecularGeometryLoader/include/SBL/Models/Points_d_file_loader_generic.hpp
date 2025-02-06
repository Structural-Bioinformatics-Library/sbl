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
#ifndef _SBL_MODELS_POINTS_D_FILE_LOADER_GENERIC_HPP_
#define _SBL_MODELS_POINTS_D_FILE_LOADER_GENERIC_HPP_

/** \file Points_d_file_loader_generic.hpp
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

#include <SBL/Models/Point_adaptor.hpp>

namespace SBL
{

  namespace Models
  {

    //List of classes
    template <class PointD, class PointD_filler> class T_Points_d_file_loader_generic;


    /**
       \sbl_add_loader{MolecularGeometryLoader, T_Points_d_file_loader_generic,
       Loader for one or more txt files listing dD points,
       Loader for one or more txt files listing dD points
       \tparam PointD  Representation of a points in dimension D.
       }
    */
    template <class PointD, class PointD_filler>
    class T_Points_d_file_loader_generic : public SBL::IO::Loader_base
    {

      //Types

    public:
  
      typedef T_Points_d_file_loader_generic<PointD, PointD_filler>            Self;

      typedef SBL::IO::Loader_base                      Base;

      //! Representation of a point.
      typedef PointD                                    Point;

      //! List of points in a file.
      typedef std::vector<Point>                        Points_ensemble;

      //! \name Attributes
      //! @{

    private:

      //! File names listing the points.
      static std::vector<std::string>             s_file_names;

      //! Containers for the points, one per file.
      std::vector<Points_ensemble>  m_points;

      //! @}
      //! \name Constructors
      //! @{
    
    public:

      //! Default constructor
      inline T_Points_d_file_loader_generic(void);

      //! @}
      //! \name Options Descriptions
      //! @{
    
    public:

      //! Check that the parsed options are valid for this loader.
      inline bool check_options(std::string& message) const override;

      //! @}
      //! \name Output Prefix
      //! @{
    
    public:

      inline boost::program_options::options_description add_options(void) override;

      inline std::string get_name(void) const override;

      //! Access to the output prefix of this loader.
      inline std::string get_output_prefix(void) const override;

      //! @}
      //! \name Data Management
      //! @{
    
    public:

      inline static void add_file_name(const std::string& file_name);
      
      //! Access to all the containers of points (const).
      inline std::vector<std::string>& get_file_names(void);
      
      //! Number of containers of points.
      inline unsigned get_number_of_loaded_data(void)const;

      //! ith container of points corresponding to the ith input file (const).
      inline const Points_ensemble& get_data(unsigned i)const;

      //! ith container of points corresponding to the ith input file.
      inline Points_ensemble& get_data(unsigned i);

      //! Container of points (use only if one input file was provided) (const).
      inline const Points_ensemble& get_data(void)const;

      //! Container of points (use only if one input file was provided).
      inline Points_ensemble& get_data(void);

      //! Once the command line options were parsed, build the containers of points from the input files.
      inline bool load(unsigned verbose = false, std::ostream& out = std::cout) override;

      //! Print high level statistics on the loaded points.
      inline void statistics(std::ostream& out) const;

      //! @}

    };//end class T_Points_d_file_loader_generic

    //Implementation

    template <class PointD, class PointD_filler>
    std::vector<std::string> T_Points_d_file_loader_generic<PointD, PointD_filler>::s_file_names;

    template <class PointD, class PointD_filler>
    T_Points_d_file_loader_generic<PointD, PointD_filler>::
    T_Points_d_file_loader_generic(void)
      : Base()
    {
    }

    template <class PointD, class PointD_filler>
    boost::program_options::options_description
    T_Points_d_file_loader_generic<PointD, PointD_filler>::add_options(void)
    {
      boost::program_options::options_description options( "D-dimensional Points loader");
      options.add_options()
	("points-file",
	 boost::program_options::value<std::vector<std::string> >(&Self::s_file_names), 
	 "Input text file of d-dimensional points ");
      return options;
    }

    template <class PointD, class PointD_filler>
    void
    T_Points_d_file_loader_generic<PointD, PointD_filler>::add_file_name(const std::string& file_name)
    {
      Self::s_file_names.push_back(file_name);
    }
    
    template <class PointD, class PointD_filler>
    std::vector<std::string>&
    T_Points_d_file_loader_generic<PointD, PointD_filler>::get_file_names(void)
    {
      return Self::s_file_names;
    }
    
    template <class PointD, class PointD_filler>
    unsigned
    T_Points_d_file_loader_generic<PointD, PointD_filler>::
    get_number_of_loaded_data(void)const
    {
      return this->m_points.size();
    }

    template <class PointD, class PointD_filler>
    const typename T_Points_d_file_loader_generic<PointD, PointD_filler>::Points_ensemble&
    T_Points_d_file_loader_generic<PointD, PointD_filler>::
    get_data(unsigned i)const
    {
      assert(i < this->get_number_of_loaded_data());
      return this->m_points[i];
    }

    template <class PointD, class PointD_filler>
    typename T_Points_d_file_loader_generic<PointD, PointD_filler>::Points_ensemble&
    T_Points_d_file_loader_generic<PointD, PointD_filler>::
    get_data(unsigned i)
    {
      assert(i < this->get_number_of_loaded_data());
      return this->m_points[i];
    }

    template <class PointD, class PointD_filler>
    const typename T_Points_d_file_loader_generic<PointD, PointD_filler>::Points_ensemble&
    T_Points_d_file_loader_generic<PointD, PointD_filler>::
    get_data(void)const
    {
      assert(this->get_number_of_loaded_data() == 1);
      return this->m_points[0];
    }

    template <class PointD, class PointD_filler>
    typename T_Points_d_file_loader_generic<PointD, PointD_filler>::Points_ensemble&
    T_Points_d_file_loader_generic<PointD, PointD_filler>::
    get_data(void)
    {
      assert(this->get_number_of_loaded_data() == 1);
      return this->m_points[0];
    }

    template <class PointD, class PointD_filler>
    std::string
    T_Points_d_file_loader_generic<PointD, PointD_filler>::
    get_name(void)const
    {
      return "SBL::Models::T_Points_d_file_loader_generic";
    }

    template <class PointD, class PointD_filler>
    std::string
    T_Points_d_file_loader_generic<PointD, PointD_filler>::
    get_output_prefix(void)const
    {
      std::ostringstream prefix_oss;
      for(unsigned index = 0; index < Self::s_file_names.size(); index++)
	{
	  std::size_t i = Self::s_file_names[index].find_last_of('/');
	  if(i == std::string::npos) i = 0;
	  else i+=1;
	  std::size_t j = Self::s_file_names[index].find_last_of('.');
	  if(j == std::string::npos)  j = Self::s_file_names[index].size();
	  std::string sub_file_name = Self::s_file_names[index].substr(i, j - i);
	  prefix_oss << "_f_" << sub_file_name << "_";
	}
  

      return prefix_oss.str();
    }

    template <class PointD, class PointD_filler>
    bool
    T_Points_d_file_loader_generic<PointD, PointD_filler>::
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

    template <class PointD, class PointD_filler>
    bool
    T_Points_d_file_loader_generic<PointD, PointD_filler>::
    load(unsigned verbose, std::ostream& out)
    {
      this->m_points.clear();
      for(unsigned i = 0; i < Self::s_file_names.size(); i++)
	{
	  std::ifstream in(Self::s_file_names[i].c_str());
	  this->m_points.push_back(Points_ensemble());
	  while(!in.eof())
	    {
	      Point p;
	      try
		{
		  //waiting that a better solution is implemented for checking a line format
		  std::string line;
		  std::getline(in, line);
		  if(line.size() < 2)
		    continue;
      p = PointD_filler()(line);
      if (get_dimension(p) == 0)
        continue;
		  this->m_points.back().push_back(p);
		}
	      catch(std::exception e)
		{
		  std::cerr << "Error while parsing the file " << Self::s_file_names[i] << std::endl;
		  return false;
		}
	    }
  
	  in.close();
	}

      if(verbose)
	this->statistics(out);

      return true;
    }

    template <class PointD, class PointD_filler>
    void
    T_Points_d_file_loader_generic<PointD, PointD_filler>::
    statistics(std::ostream& out)const
    {
      out << "Number of loaded data: " << this->m_points.size() << std::endl;
      for(unsigned i = 0; i < this->m_points.size(); i++)
	out << "-- Number of loaded points in ensemble: " << this->m_points[i].size() << std::endl;
    }

  }//end namespace Models

}//end namespace SBL


#endif

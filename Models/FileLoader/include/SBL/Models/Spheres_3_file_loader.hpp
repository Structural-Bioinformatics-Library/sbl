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
#ifndef _SBL_MODELS_SPHERES_3_FILE_LOADER_HPP_
#define _SBL_MODELS_SPHERES_3_FILE_LOADER_HPP_

/** \file Spheres_3_file_loader.hpp
   \brief Loader for one or more text files listing 3D spheres.
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :\n

   \li boost/program_options

*/

#ifndef _SBL_MODULE_LOADER_BASE_HPP_
#include <SBL/Modules/Loader_base.hpp>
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
    template <class Sphere3, class Point3> class T_Spheres_3_file_loader;

    /**
       \addLoader{FileLoader, T_Spheres_3_file_loader,       
       Loader for one or more txt files listing 3D spheres,

       \details It simply loads one or more files listing 3D spheres
       (1 sphere per line with the center coordinates and the radius)
       onto containers. Note that for compatibility with the <a
       href="http://www.cgal.org">CGAL</a> library\, even if the
       spheres are describes with their radius in the input file\, the
       squared radius is stored in the objects of type
       \TParam{Sphere3}
       
       \tparam Sphere3  Representation of a 3D sphere\, that should be constructible from its center and its radius.
       
       \tparam Point3  Representation of the center of a 3D sphere\, that should be constructible from its coordinates.
       }
    */
    template <class Sphere3, class Point3>
    class T_Spheres_3_file_loader : public SBL::Modules::Loader_base
    {

      //Types

    public:
  
      typedef T_Spheres_3_file_loader<Sphere3, Point3>    Self;

      typedef SBL::Modules::Loader_base                   Base;

      //! \name Other Types
      //! @{

    private:

      //! Container of the 3D spheres loaded from one file.
      typedef std::vector<Sphere3>                        Sphere_3_vector;

      //! @}
      //! \name Attributes
      //! @{

    private:

      //! File names listing the 3D spheres.
      std::vector<std::string>                    m_file_names;

      //! Containers for the 3D spheres, one per file.
      std::vector<Sphere_3_vector>                m_spheres;

      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{
        
    public:

      //! Default constructor
      inline T_Spheres_3_file_loader(void);

      //! \endcond

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      //! Number of loaded files.
      inline unsigned get_number_of_data(void)const;

      //! \brief ith container of the loaded 3D spheres from the ith file (const).
      //! \pre there are at least (i+1) loaded files.
      inline const Sphere_3_vector& get_data(unsigned i)const;

      //! \brief ith container of the loaded 3D spheres from the ith file.
      //! \pre there are at least (i+1) loaded files.
      inline Sphere_3_vector& get_data(unsigned i);

      //! \brief Container of the loaded 3D spheres (const).
      //! \pre Only one text file name was given.
      inline const Sphere_3_vector& get_data(void)const;

      //! \brief Container of the loaded 3D spheres.
      //! \pre Only one text file name was given.
      inline Sphere_3_vector& get_data(void);

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Loader_base::load
      inline bool load(bool verbose, std::ostream& out);

      //! \copydoc SBL::Modules::Loader_base::check_options
      inline bool check_options(std::string& message)const;

      //! \copydoc SBL::Modules::Loader_base::get_output_prefix
      inline std::string get_output_prefix(void)const;

      //! \copydoc SBL::Modules::Loader_base::get_name
      inline std::string get_name(void)const;

      //! @}
      //! \name Optional Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Loader_base::get_options(void)const
      inline const boost::program_options::options_description* get_options(void)const;

      //! \copydoc SBL::Modules::Loader_base::get_options(void)
      inline boost::program_options::options_description*& get_options(void);

      //! @}
      //! \name Internal Methods
      //! @{
    
    private:

      //! Print high level statistics on all the loaded 3D spheres.
      inline void statistics(std::ostream& out)const;

      //! @}

    };//end class T_Spheres_3_file_loader

    //Implementation

    //! \cond INTERNAL_PUBLIC_METHODS

    template <class Sphere3, class Point3>
    T_Spheres_3_file_loader<Sphere3, Point3>::
    T_Spheres_3_file_loader(void)
      : Base("3D spheres loader")
    {
      this->get_options()->add_options()
	("filename,f",
	  boost::program_options::value<std::vector<std::string> >(&this->m_file_names), 
	 "Input text file of 3D spheres (center + radius)");
    }

    //! \endcond

    template <class Sphere3, class Point3>
    unsigned
    T_Spheres_3_file_loader<Sphere3, Point3>::
    get_number_of_data(void)const
    {
      return this->m_spheres.size();
    }

    template <class Sphere3, class Point3>
    const typename T_Spheres_3_file_loader<Sphere3, Point3>::Sphere_3_vector&
    T_Spheres_3_file_loader<Sphere3, Point3>::
    get_data(unsigned i)const
    {
      assert(i < this->get_number_of_data());
      return this->m_spheres[i];
    }

    template <class Sphere3, class Point3>
    typename T_Spheres_3_file_loader<Sphere3, Point3>::Sphere_3_vector&
    T_Spheres_3_file_loader<Sphere3, Point3>::
    get_data(unsigned i)
    {
      assert(i < this->get_number_of_data());
      return this->m_spheres[i];
    }

    template <class Sphere3, class Point3>
    const typename T_Spheres_3_file_loader<Sphere3, Point3>::Sphere_3_vector&
    T_Spheres_3_file_loader<Sphere3, Point3>::
    get_data(void)const
    {
      assert(this->get_number_of_data() == 1);
      return this->m_spheres.front();
    }

    template <class Sphere3, class Point3>
    typename T_Spheres_3_file_loader<Sphere3, Point3>::Sphere_3_vector&
    T_Spheres_3_file_loader<Sphere3, Point3>::
    get_data(void)
    {
      assert(this->get_number_of_data() == 1);
      return this->m_spheres.front();
    }

    template <class Sphere3, class Point3>
    bool
    T_Spheres_3_file_loader<Sphere3, Point3>::
    load(bool verbose, std::ostream& out)
    {
      this->m_spheres.clear();
      for(unsigned i = 0; i < this->m_file_names.size(); i++)
	{
	  std::ifstream in(this->m_file_names[i].c_str());
	  this->m_spheres.push_back(Sphere_3_vector());
	  while(!in.eof())
	    {
      
	      double x, y, z, r;
	      Point3 p;
	      try
		{
		  in >> x >> y >> z >> r;
		  if(in.eof())
		    continue;
		  this->m_spheres.back().push_back(Sphere3(Point3(x, y, z), r*r));
		}
	      catch(std::exception e)
		{
		  return false;
		}
	    }
	  in.close();
	}

      if(verbose)
	{
	  out << "Spheres 3 File Loader statistics: " << std::endl;
	  this->statistics(out);
	}
      return true;
    }

    template <class Sphere3, class Point3>
    bool
    T_Spheres_3_file_loader<Sphere3, Point3>::
    check_options(std::string& message)const
    {
      if(this->m_file_names.empty())
	{
	  message = "Error: You have to provide at least one file name.";
	  return false;
	}
      std::ostringstream oss;
      oss << "Error: ";
      for(unsigned i = 0; i < this->m_file_names.size(); i++)
	{
	  std::ifstream in(this->m_file_names[i].c_str());
	  if(!in.is_open())
	    {
	      oss << "Cannot open " << this->m_file_names[i] << " .";
	      message = oss.str();
	      return false;
	    }
	  in.close();
	}

      return true;
    }

    template <class Sphere3, class Point3>
    std::string
    T_Spheres_3_file_loader<Sphere3, Point3>::
    get_output_prefix(void)const
    {
      std::ostringstream prefix_oss;
      for(unsigned index = 0; index < this->m_file_names.size(); index++)
	{
	  int i = this->m_file_names[index].find_last_of('/');
	  if(i == std::string::npos) i = 0;
	  else i+=1;
	  int j = this->m_file_names[index].find_last_of('.');
	  if(j == std::string::npos)  j = this->m_file_names[index].size();
	  std::string sub_file_name = this->m_file_names[index].substr(i, j - i);
	  prefix_oss << "_f_" << sub_file_name << "_";
	}

      return prefix_oss.str();
    }

    template <class Sphere3, class Point3>
    std::string
    T_Spheres_3_file_loader<Sphere3, Point3>::
    get_name(void)const
    {
      return "SBL::Models::T_Spheres_3_file_loader";
    }

    template <class Sphere3, class Point3>
    const boost::program_options::options_description*
    T_Spheres_3_file_loader<Sphere3, Point3>::
    get_options(void)const
    {
      return Base::get_options();
    }

    template <class Sphere3, class Point3>
    boost::program_options::options_description*&
    T_Spheres_3_file_loader<Sphere3, Point3>::
    get_options(void)
    {
      return Base::get_options();
    }

    template <class Sphere3, class Point3>
    void
    T_Spheres_3_file_loader<Sphere3, Point3>::
    statistics(std::ostream& out)const
    {
      out << "Number of loaded data: " << this->m_spheres.size() << std::endl;
      for(unsigned i = 0; i < this->m_spheres.size(); i++)
	out << "-- Number of loaded spheres: " << this->m_spheres[i].size() << std::endl;
    }

  }//end namespace Models

}//end namespace SBL


#endif

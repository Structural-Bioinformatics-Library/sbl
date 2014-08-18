#ifndef _SBL_MODELS_POINTS_2_WITH_ENERGY_FILE_LOADER_HPP_
#define _SBL_MODELS_POINTS_2_WITH_ENERGY_FILE_LOADER_HPP_

/** \file Points_2_with_energy_file_loader.hpp
   \brief Loader for one or more txt files listing dD points.
   \author Tom Dreyfus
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
    template <class Point2WithEnergy> class T_Points_2_with_energy_file_loader;


    /**
       \addPackageComponent{FileLoader, T_Points_2_with_energy_file_loader,
       Loader for one or more txt files listing dD points,

       \tparam Point2WithEnergy  Representation of a points in dimension D.
       }
    */
    template <class Point2WithEnergy>
    class T_Points_2_with_energy_file_loader : public SBL::Modules::Loader_base
    {

      //Types

    public:
  
      typedef T_Points_2_with_energy_file_loader<Point2WithEnergy>            Self;

      typedef SBL::Modules::Loader_base                   Base;

      //! Representation of a point.
      typedef Point2WithEnergy                                    Point;

      //! List of points in a file.
      typedef std::vector<Point2WithEnergy>                       Point_vector;

      //! \name Attributes
      //! @{

    private:

      //! File names listing the points.
      std::vector<std::string>                    m_file_names;

      //! Containers for the points, one per file.
      std::vector<Point_vector>                 m_points;

      //! @}
      //! \name Constructors
      //! @{
    
    public:

      //! Default constructor
      inline T_Points_2_with_energy_file_loader(void);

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
      inline std::string get_output_prefix(void)const;

      //! @}
      //! \name Data Management
      //! @{
    
    public:

      //! Access to all the containers of points (const).
      inline const std::vector<Point_vector>& get_all_data(void)const;

      //! Access to all the containers of points.
      inline std::vector<Point_vector>& get_all_data(void);

      //! Number of containers of points.
      inline unsigned get_number_of_data(void)const;

      //! ith container of points corresponding to the ith input file (const).
      inline const Point_vector& get_data(unsigned i)const;

      //! ith container of points corresponding to the ith input file.
      inline Point_vector& get_data(unsigned i);

      //! Container of points (use only if one input file was provided) (const).
      inline const Point_vector& get_data(void)const;

      //! Container of points (use only if one input file was provided).
      inline Point_vector& get_data(void);

      //! Once the command line options were parsed, build the containers of points from the input files.
      inline bool load(bool verbose = false, std::ostream& out = std::cout);

      //! Print high level statistics on the loaded points.
      inline void statistics(std::ostream& out)const;

      //! @}

    };//end class T_Points_2_with_energy_file_loader

    //Implementation

    template <class Point2WithEnergy>
    T_Points_2_with_energy_file_loader<Point2WithEnergy>::
    T_Points_2_with_energy_file_loader(void)
      : Base("2D Points With Energy loader")
    {
      Base::get_options()->add_options()
	("points-file",
	 boost::program_options::value<std::vector<std::string> >(&this->m_file_names), 
	 "Input text file of 2d points wit htheir energy");
    }

    template <class Point2WithEnergy>
    const std::vector<typename T_Points_2_with_energy_file_loader<Point2WithEnergy>::Point_vector>&
    T_Points_2_with_energy_file_loader<Point2WithEnergy>::
    get_all_data(void)const
    {
      return this->m_points;
    }

    template <class Point2WithEnergy>
    std::vector<typename T_Points_2_with_energy_file_loader<Point2WithEnergy>::Point_vector>&
    T_Points_2_with_energy_file_loader<Point2WithEnergy>::
    get_all_data(void)
    {
      return this->m_points;
    }

    template <class Point2WithEnergy>
    unsigned
    T_Points_2_with_energy_file_loader<Point2WithEnergy>::
    get_number_of_data(void)const
    {
      return this->m_points.size();
    }

    template <class Point2WithEnergy>
    const typename T_Points_2_with_energy_file_loader<Point2WithEnergy>::Point_vector&
    T_Points_2_with_energy_file_loader<Point2WithEnergy>::
    get_data(unsigned i)const
    {
      assert(i < this->get_number_of_data());
      return this->m_points[i];
    }

    template <class Point2WithEnergy>
    typename T_Points_2_with_energy_file_loader<Point2WithEnergy>::Point_vector&
    T_Points_2_with_energy_file_loader<Point2WithEnergy>::
    get_data(unsigned i)
    {
      assert(i < this->get_number_of_data());
      return this->m_points[i];
    }

    template <class Point2WithEnergy>
    const typename T_Points_2_with_energy_file_loader<Point2WithEnergy>::Point_vector&
    T_Points_2_with_energy_file_loader<Point2WithEnergy>::
    get_data(void)const
    {
      assert(this->get_number_of_data() == 1);
      return this->m_points[0];
    }

    template <class Point2WithEnergy>
    typename T_Points_2_with_energy_file_loader<Point2WithEnergy>::Point_vector&
    T_Points_2_with_energy_file_loader<Point2WithEnergy>::
    get_data(void)
    {
      assert(this->get_number_of_data() == 1);
      return this->m_points[0];
    }

    template <class Point2WithEnergy>
    std::string
    T_Points_2_with_energy_file_loader<Point2WithEnergy>::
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

    template <class Point2WithEnergy>
    bool
    T_Points_2_with_energy_file_loader<Point2WithEnergy>::
    check_options(std::string& message)const
    {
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

    template <class Point2WithEnergy>
    bool
    T_Points_2_with_energy_file_loader<Point2WithEnergy>::
    load(bool verbose, std::ostream& out)
    {
      this->m_points.clear();
      for(unsigned i = 0; i < this->m_file_names.size(); i++)
	{
	  std::ifstream in(this->m_file_names[i].c_str());
	  this->m_points.push_back(Point_vector());
	  while(!in.eof())
	    {
	      double x, y, h;
	      try
		{
		  //waiting that a better solution is implemented for checking a line format
		  std::string line;
		  std::getline(in, line);
		  if(line.size() < 2)
		    continue;
		  std::istringstream iss(line);
		  iss >> x >> y >> h;
		  this->m_points.back().push_back(Point(x, y, h));
		}
	      catch(std::exception e)
		{
		  std::cerr << "Error while parsing the file " << this->m_file_names[i] << std::endl;
		  return false;
		}
	    }
  
	  in.close();
	}

      if(verbose)
	this->statistics(out);

      return true;
    }

    template <class Point2WithEnergy>
    void
    T_Points_2_with_energy_file_loader<Point2WithEnergy>::
    statistics(std::ostream& out)const
    {
      out << "Number of loaded data: " << this->m_points.size() << std::endl;
      for(unsigned i = 0; i < this->m_points.size(); i++)
	out << "-- Number of loaded points: " << this->m_points[i].size() << std::endl;
    }

  }//end namespace Models

}//end namespace SBL


#endif

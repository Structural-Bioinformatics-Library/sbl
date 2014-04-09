#ifndef _SBL_MODELS_POINTS_D_FILE_LOADER_HPP_
#define _SBL_MODELS_POINTS_D_FILE_LOADER_HPP_

/** \file Points_d_file_loader.hpp
   \brief Application allowing to load a text file listing CGAL weighted points.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :
   
*/

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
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
    template <class PointD> class T_Points_d_file_loader;

    /**
       \addPackageComponent{FileLoader,
     
       \class T_Points_d_file_loader
     
       \brief Generic application allowing to load a text file into a vector of CGAL objects.

       }     
    */
    template <class PointD>
    class T_Points_d_file_loader
    {

      //Types

    public:
  
      typedef T_Points_d_file_loader<PointD>            Self;

      typedef PointD                                    Point;

      typedef std::vector<PointD>                       Point_d_vector;

      //! \name Attributes
      //! @{

    private:

      //input

      boost::program_options::options_description m_description;

      std::vector<std::string>                    m_file_names;

      //output

      std::vector<Point_d_vector>                 m_points;

      //! @}
      //! \name Constructors
      //! @{
    
    public:

      inline T_Points_d_file_loader(void);

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      inline const std::vector<Point_d_vector>& get_all_data(void)const;

      inline std::vector<Point_d_vector>& get_all_data(void);

      inline unsigned get_number_of_data(void)const;

      inline const Point_d_vector& get_data(unsigned i)const;

      inline Point_d_vector& get_data(unsigned i);

      inline const Point_d_vector& get_data(void)const;

      inline Point_d_vector& get_data(void);

      inline const boost::program_options::options_description& get_options_description(void)const;

      inline boost::program_options::options_description& get_options_description(void);

      inline std::string get_output_prefix(void)const;

      //! @}
      //! \name Query
      //! @{
    
    public:

      inline bool is_valid_options(std::string& message)const;

      //! @}
      //! \name Builder
      //! @{
    
    public:

      inline bool build(void);

      //! @}
      //! \name Statistics
      //! @{
    
    public:

      inline void statistics(std::ostream& out)const;

      //! @}

    };//end class T_Points_d_file_loader

    //Implementation

    template <class PointD>
    T_Points_d_file_loader<PointD>::
    T_Points_d_file_loader(void)
      : m_description("Points loader")
    {
      this->m_description.add_options()
	("filename,f",
	 boost::program_options::value<std::vector<std::string> >(&this->m_file_names), 
	 "Input text file of d-dimensional points ");
    }

    template <class PointD>
    const std::vector<typename T_Points_d_file_loader<PointD>::Point_d_vector>&
    T_Points_d_file_loader<PointD>::
    get_all_data(void)const
    {
      return this->m_points;
    }

    template <class PointD>
    std::vector<typename T_Points_d_file_loader<PointD>::Point_d_vector>&
    T_Points_d_file_loader<PointD>::
    get_all_data(void)
    {
      return this->m_points;
    }

    template <class PointD>
    unsigned
    T_Points_d_file_loader<PointD>::
    get_number_of_data(void)const
    {
      return this->m_points.size();
    }

    template <class PointD>
    const typename T_Points_d_file_loader<PointD>::Point_d_vector&
    T_Points_d_file_loader<PointD>::
    get_data(unsigned i)const
    {
      assert(i < this->get_number_of_data());
      return this->m_points[i];
    }

    template <class PointD>
    typename T_Points_d_file_loader<PointD>::Point_d_vector&
    T_Points_d_file_loader<PointD>::
    get_data(unsigned i)
    {
      assert(i < this->get_number_of_data());
      return this->m_points[i];
    }

    template <class PointD>
    const typename T_Points_d_file_loader<PointD>::Point_d_vector&
    T_Points_d_file_loader<PointD>::
    get_data(void)const
    {
      assert(this->get_number_of_data() == 1);
      return this->m_points[0];
    }

    template <class PointD>
    typename T_Points_d_file_loader<PointD>::Point_d_vector&
    T_Points_d_file_loader<PointD>::
    get_data(void)
    {
      assert(this->get_number_of_data() == 1);
      return this->m_points[0];
    }
    
    template <class PointD>
    const boost::program_options::options_description&
    T_Points_d_file_loader<PointD>::
    get_options_description(void)const
    {
      return this->m_description;
    }

    template <class PointD>
    boost::program_options::options_description&
    T_Points_d_file_loader<PointD>::
    get_options_description(void)
    {
      return this->m_description;
    }

    template <class PointD>
    std::string
    T_Points_d_file_loader<PointD>::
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

    template <class PointD>
    bool
    T_Points_d_file_loader<PointD>::
    is_valid_options(std::string& message)const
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

    template <class PointD>
    bool
    T_Points_d_file_loader<PointD>::
    build(void)
    {
      this->m_points.clear();
      for(unsigned i = 0; i < this->m_file_names.size(); i++)
	{
	  std::ifstream in(this->m_file_names[i].c_str());
	  this->m_points.push_back(Point_d_vector());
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
		  std::istringstream iss(line);
		  iss >> p;
		  this->m_points.back().push_back(p);
		}
	      catch(std::exception e)
		{
		  std::cerr << "Error while parsing the file " << this->m_file_names[i] << std::endl;
		  return false;
		}
	    }
  
	  in.close();
	}
      return true;
    }

    template <class PointD>
    void
    T_Points_d_file_loader<PointD>::
    statistics(std::ostream& out)const
    {
      out << "Number of loaded data: " << this->m_points.size() << std::endl;
      for(unsigned i = 0; i < this->m_points.size(); i++)
	out << "-- Number of loaded points: " << this->m_points[i].size() << std::endl;
    }

  }//end namespace Models

}//end namespace SBL


#endif

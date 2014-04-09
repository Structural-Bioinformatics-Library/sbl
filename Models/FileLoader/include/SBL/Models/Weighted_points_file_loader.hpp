#ifndef _SBL_MODELS_WEIGHTED_POINTS_FILE_LOADER_HPP_
#define _SBL_MODELS_WEIGHTED_POINTS_FILE_LOADER_HPP_

/** \file Weighted_points_file_loader.hpp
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
    template <class WeightedPoint> class T_Weighted_points_file_loader;

    /**
       \addPackageComponent{FileLoader,
     
       \class T_Weighted_points_file_loader
     
       \brief Generic application allowing to load a text file into a vector of CGAL objects.

       }     
    */
    template <class WeightedPoint>
    class T_Weighted_points_file_loader
    {

      //Types

    public:
  
      typedef T_Weighted_points_file_loader<WeightedPoint>            Self;

      typedef std::vector<WeightedPoint>                              Weighted_point_vector;

      typedef typename WeightedPoint::Point                           Point;

      //! \name Attributes
      //! @{

    private:

      //input

      boost::program_options::options_description m_description;

      std::string                                 m_file_name;

      //output

      Weighted_point_vector                         m_points;

      //! @}
      //! \name Constructors
      //! @{
    
    public:

      inline T_Weighted_points_file_loader(void);

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      inline const Weighted_point_vector& get_data(void)const;

      inline Weighted_point_vector& get_data(void);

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

    };//end class T_Weighted_points_file_loader

    //Implementation

    template <class WeightedPoint>
    T_Weighted_points_file_loader<WeightedPoint>::
    T_Weighted_points_file_loader(void)
      : m_description("CGAL objects loader")
    {
      this->m_description.add_options()
	("filename,f",
	 boost::program_options::value<std::string>(&this->m_file_name)->default_value(""), 
	 "Input text file of weighted points");
    }

    template <class WeightedPoint>
    const typename T_Weighted_points_file_loader<WeightedPoint>::Weighted_point_vector&
    T_Weighted_points_file_loader<WeightedPoint>::
    get_data(void)const
    {
      return this->m_points;
    }

    template <class WeightedPoint>
    typename T_Weighted_points_file_loader<WeightedPoint>::Weighted_point_vector&
    T_Weighted_points_file_loader<WeightedPoint>::
    get_data(void)
    {
      return this->m_points;
    }
    
    template <class WeightedPoint>
    const boost::program_options::options_description&
    T_Weighted_points_file_loader<WeightedPoint>::
    get_options_description(void)const
    {
      return this->m_description;
    }

    template <class WeightedPoint>
    boost::program_options::options_description&
    T_Weighted_points_file_loader<WeightedPoint>::
    get_options_description(void)
    {
      return this->m_description;
    }

    template <class WeightedPoint>
    std::string
    T_Weighted_points_file_loader<WeightedPoint>::
    get_output_prefix(void)const
    {
      std::ostringstream prefix_oss;
      int i = this->m_file_name.find_last_of('/');
      if(i == std::string::npos) i = 0;
      else i+=1;
      int j = this->m_file_name.find_last_of('.');
      if(j == std::string::npos)  j = this->m_file_name.size();
      std::string sub_file_name = this->m_file_name.substr(i, j - i);
      prefix_oss << "_f_" << sub_file_name << "_";

      return prefix_oss.str();
    }

    template <class WeightedPoint>
    bool
    T_Weighted_points_file_loader<WeightedPoint>::
    is_valid_options(std::string& message)const
    {
      std::ostringstream oss;
      oss << "Error: ";
      if(this->m_file_name.compare("") == 0)
	{
	  oss << " You have to provide a input file name.";
	  message = oss.str();
	  return false;
	}
      else
	{
	  std::ifstream in(this->m_file_name.c_str());
	  if(!in.is_open())
	    {
	      oss << "Cannot open " << this->m_file_name << " .";
	      message = oss.str();
	      return false;
	    }
	  in.close();
	}

      return true;
    }

    template <class WeightedPoint>
    bool
    T_Weighted_points_file_loader<WeightedPoint>::
    build(void)
    {
      this->m_points.clear();
      std::ifstream in(this->m_file_name.c_str());
      while(!in.eof())
	{
	  double w;
	  Point p;
	  try
	    {
	      in >> p >> w;
	      if(in.eof())
		continue;
	      this->m_points.push_back(WeightedPoint(p, w));
	    }
	  catch(std::exception e)
	    {
	      return false;
	    }
	}
      in.close();
      return true;
    }

    template <class WeightedPoint>
    void
    T_Weighted_points_file_loader<WeightedPoint>::
    statistics(std::ostream& out)const
    {
      out << "Number of loaded objects: " << this->m_points.size() << std::endl;
    }


  }//end namespace Models

}//end namespace SBL


#endif

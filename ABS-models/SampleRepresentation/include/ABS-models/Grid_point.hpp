#ifndef _GRID_POINT_HPP_
#define _GRID_POINT_HPP_

#include <boost/serialization/nvp.hpp>
#include <boost/serialization/split_member.hpp>


/*****************************************************************************//**
\file Grid_point.hpp

\brief This file defines a model for the concept Sample_representation.

\todo Define the concept for this model.
**********************************************************************************/


/*****************************************************************************//**

\class T_Grid_point 
\brief Represents a model for a sample located on a d-dimensional grid. 

\details Its coordinates are imposed as a Point_d.

**********************************************************************************/

template <class LinearKernelD> class T_Grid_point : public  LinearKernelD::Point_d{
  
public:
  
  typedef T_Grid_point<LinearKernelD>             Grid_point;

  typedef typename LinearKernelD::Point_d         Base;
  
  //! geometric types
  typedef LinearKernelD                            Linear_kernel_d;
  typedef typename LinearKernelD::FT               FT;
  typedef typename LinearKernelD::Point_d          Point_d;
  typedef typename LinearKernelD::Vector_d         Vector_d;  

  //! grid position types
  typedef std::vector<int>                         Grid_position;
protected:
  std::vector<int> m_grid_pos;

public:
  T_Grid_point() : Base(){}
  T_Grid_point(const Base& p) : Base(p){}
  template <class InputIterator>
  T_Grid_point(unsigned dim, InputIterator begin, InputIterator end,Grid_position& grid_pos) : 
    Base(dim, begin, end),m_grid_pos(grid_pos){}
  T_Grid_point(const Base& p,Grid_position& grid_pos) : Base(p),m_grid_pos(grid_pos){}

  Grid_position& get_grid_pos(){
    return m_grid_pos;
  }
  const Grid_position& get_grid_pos()const{
    return m_grid_pos;
  }
  friend std::ostream& operator <<(std::ostream& out, const Grid_point& p){
    return out;
  }

    //Serialization
      
  public:

    friend class access;
      
    template<class Archive>
    void save(Archive& ar, const unsigned version)const
    {
      // int n = this->dimension();
      // ar << boost::serialization::make_nvp("dimension", n);
      // for(unsigned i = 0; i < this->dimension(); i++)
      // 	{
      // 	  double x = CGAL::to_double((*this)[i]);
      // 	  std::ostringstream oss;
      // 	  oss <<"coordinate_"  << i;
      // 	  ar << boost::serialization::make_nvp(oss.str().c_str(), x);
      // 	}
      // n = this->m_ii_wales;
      // ar << boost::serialization::make_nvp("wales_index", n);
      // n = this->m_ii_wales_of_minima.first;
      // ar << boost::serialization::make_nvp("wales_minima_first", n);
      // n = this->m_ii_wales_of_minima.second;
      // ar << boost::serialization::make_nvp("wales_minima_second", n);
      // n = (int) this->m_cpt_tag;
      // ar << boost::serialization::make_nvp("cpt_tag", n);
    }
      
    template<class Archive> 
    void load(Archive& ar, const unsigned version)
    {
      assert(false);
      // int dim;
      // ar >> boost::serialization::make_nvp("dimension", dim);
      // std::vector<FT> coords;
      // for(unsigned i = 0; i < dim; i++)
      // 	{
      // 	  double x;
      // 	  std::ostringstream oss;
      // 	  oss <<"coordinate_"  << i;
      // 	  ar >> boost::serialization::make_nvp(oss.str().c_str(), x);
      // 	  coords.push_back(coords);
      // 	}
      // assert(this->m_point == NULL);
      // this->m_point = new Point_d(coords.size(), coords.begin(), coords.end());
      // int n;
      // ar >> boost::serialization::make_nvp("wales_index", n);
      // this->m_ii_wales = n;
      // ar >> boost::serialization::make_nvp("wales_minima_first", n);
      // this->m_ii_wales_of_minima.first= n;
      // ar >> boost::serialization::make_nvp("wales_minima_second", n);
      // this->m_ii_wales_of_minima.second = n;
      // ar >> boost::serialization::make_nvp("cpt_tag", n);
      // this->m_cpt_tag = (CPT_tag)n;
    }
            
    BOOST_SERIALIZATION_SPLIT_MEMBER();
};

#endif

//Geometry
#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>

template <class EL_sample_type, class NumberType>
class T_Euclidean_distance
{
  public:
  typedef NumberType      FT;
  typedef EL_sample_type* Point;
  FT operator()(const Point& p, const Point& q)const
    {
      return CGAL::sqrt((p->get_point() - q->get_point()).squared_length());
    }
};

template <class EL_sample_type, class NumberType>
class T_Lrmsd_distance
{
public:
  typedef NumberType      FT;
  typedef EL_sample_type* Point;
  typedef typename CGAL::Cartesian_d<FT>::Point_d Point_d;
  typedef SBL::CSB::T_Least_RMSD_cartesian<Point_d> Lrmsd;

  FT operator()(const Point& p, const Point& q)const
  {
    return Lrmsd()(p->get_point(), q->get_point());
  }
};



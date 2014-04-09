#ifndef _STOP_CRITERIA_H_
#define _STOP_CRITERIA_H_


///This functor defines the criterion to decide if splitting should be continued or not 
///Returns true if splitting went to far
template <class PointcloudSlice>
class T_StdErr_Stop_functor{
  
public:
  typedef typename PointcloudSlice::K		Kernel;
  typedef typename PointcloudSlice::iterator	iterator;
  typedef typename PointcloudSlice::point_d_iterator	point_d_iterator;
  typedef typename PointcloudSlice::tuple	tuple;

  typedef typename Kernel::FT			FT;
  typedef typename Kernel::Point_d		Point_d;

public:
  bool operator()(PointcloudSlice& all){
   
    return true;
  }
};

#endif
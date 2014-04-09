#ifndef _PROB_MODEL_H_
#define _PROB_MODEL_H_

#include <list>
#include <CGAL/basic.h>

template < class Kernel_d, class Codelength_f > 
class Weighted_flags{
public:
  typedef typename Kernel_d::FT FT;
  typedef typename Kernel_d::Point_d Point_d;
  typedef std::pair<Point_d,FT> fw_pair_type;
  typedef std::list<fw_pair_type> fw_list_type;
  typedef typename std::list<fw_pair_type>::iterator fw_list_iterator_type;

protected:
  fw_list_type fw_list;

public:
  Weighted_flags(fw_list_type & fwl):fw_list(fwl){}
  
  ///finds the flag that assigns the highest probability (shortest codelength) to the given point
  ///according to the flag's weight and the distance to it, according to the universal prior for integers
  ///Returns the representative flag and the probability as arguments by ref
  ///and the corresponding codelength
  FT highest_prob_flag(Point_d p, Point_d &  rep,FT & prob){
    CGAL_precondition(!(fw_list.empty()));
    Codelength_f cf;
    fw_list_iterator_type it=fw_list.begin();
    rep=it->first;
    FT min_codelength=cf.cost(p-rep);
    it++;
    for(;it!=fw_list.end();it++){
      Point_d aux_rep=it->first;
      FT aux_min_codelength=cf.cost(p-aux_rep);
      if(aux_min_codelength<min_codelength){
	min_codelength=aux_min_codelength;
	rep=aux_rep;
	
      }
    }

    prob=it->second * pow(2,min_codelength);
    return min_codelength;
    
  }
  
};





#endif
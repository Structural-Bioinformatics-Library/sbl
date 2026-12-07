#ifndef __CONST_LUT__
#define __CONST_LUT__

#include <vector>
#include <ostream>
#include <iostream>

class Const_look_up_table{
  // This class is a lookup table for a static const 2d table
  // it has linear interpolation for parameter nb_point but not for k
  private :
    const static std::vector<unsigned> M_ik_to_k_map;
    const static std::vector<unsigned> M_inbp_to_nbp_map;
    const static std::vector<std::vector<double>> M_table;

  public :
  // largest value of k in the table
  static unsigned get_max_k(){return M_ik_to_k_map.back(); }
  
    static unsigned find_inbp(unsigned nbp) {
      unsigned i = 0;
      for (; i<M_inbp_to_nbp_map.size() and M_inbp_to_nbp_map[i] < nbp; i++);
      return i;
    }
    static unsigned find_ik(unsigned k) {
      unsigned i = 0;
      for (;i<M_ik_to_k_map.size() and M_ik_to_k_map[i] < k; i++);
      return i; 
    }

    static double get_value(unsigned k, unsigned nb_points) {
      unsigned ik = find_ik(k);
      unsigned inbp_high = find_inbp(nb_points);
      double value = 0;
      if (M_inbp_to_nbp_map[inbp_high] == nb_points)
        value = M_table[ik][inbp_high];
      else {
        double coef = (nb_points - M_inbp_to_nbp_map[inbp_high - 1]) / (double)(M_inbp_to_nbp_map[inbp_high] - M_inbp_to_nbp_map[inbp_high - 1]);
        value = M_table[ik][inbp_high - 1] + coef * (M_table[ik][inbp_high] - M_table[ik][inbp_high - 1]);
      }
      return value;
    } 

};
#endif


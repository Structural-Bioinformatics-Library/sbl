#ifndef _DATA_GENERATOR_H_
#define _DATA_GENERATOR_H_

// various types of synthetic data
class Data_generator{

protected:

public:
  
  static int option;
  Data_generator() {}
  
  void generate_data();
  void random_terrain_3d();
  void terrain_over_2d_grid();
  void rosenbrock();
  void muller_brown();
  void rastigrin();
    };

#endif

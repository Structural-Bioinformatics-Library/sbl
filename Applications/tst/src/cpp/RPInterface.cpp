
#include "Instantiations.h"


static Point_cloud pc;


void buildRPTree (char * fname0,char * fname1){

  pc.load_point_cloud(fname0);
  pc.load_point_cloud(fname1);

} 

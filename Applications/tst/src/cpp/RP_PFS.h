#ifndef _RP_PFS_H_
#define _RP_PFS_H_



/*template <class Point_d>
  struct Point_dComp {
    bool operator()(const Point_d& v1, const Point_d& v2){
      return std::lexicographical_compare(v1.cartesian_begin(),v1.cartesian_end(),v2.cartesian_begin(),v2.cartesian_end());
    } 
  };
*/


template <class Ctxt, class RPTree>
  class RPTreeContextFilter{
 public:
  
  typedef typename RPTree::CellIndex FilteredCtxt;
  typedef typename RPTree::PartIndex PartIndex;
  typedef typename RPTree::Point_cloud PointCloud;

  
  //static RPTree * t_ptr;
  
  //static void setRPTree(RPTree * ptr);
  
  RPTree t;

  RPTreeContextFilter( PointCloud & pc, double delta){
    cout<<"KPOTUFE'S RPTREE, delta: "<< delta <<endl;
    t.adaptiveRPtree(pc,delta);
    //t.summary(delta);

  }


  PartIndex getNumberOfPartitions(){
    return t.getNumberOfPartitions();
  }

 void operator()(PartIndex part_index,const Ctxt & c, FilteredCtxt & filtered_c){
   //if(t_ptr==NULL){
   //   std::cerr<<"Tree not set"<<std::endl;
   //   exit(1);
   // }

    if(part_index>=t.getNumberOfPartitions()){
      std::cerr<<"Wrong partition index "<<part_index<<" max is "<<t.getNumberOfPartitions()<<std::endl;
      exit(1);
    }
    filtered_c=t.classifyKpo(part_index,c);
 }
 
};




//template <class Ctxt, class RPTree>
//RPTree * RPTreeContextFilter<Ctxt,RPTree>::t_ptr=NULL;


//template <class Ctxt, class RPTree>
//void RPTreeContextFilter<Ctxt,RPTree>::setRPTree(RPTree * ptr){
//  t_ptr=ptr;
//}


#endif

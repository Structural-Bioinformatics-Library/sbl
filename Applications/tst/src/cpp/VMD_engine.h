#ifndef VMD_ENGINE_H
#define VMD_ENGINE_H
#include "RPTree.h"
#include <string.h>

#include <iostream>
#include <fstream>

#define MOL_ID "mol_id"
#define MAX_COLOR 15

#include "Splitters.h"

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

#include <CGAL/Cartesian.h>

#include <CGAL/intersections_d.h>

#include <CGAL/min_quadrilateral_2.h>
#include <CGAL/convex_hull_2.h>


#define RESOLUTION 4

//const double PI =3.1416;

const double vmd_point_radius=0.1 ;
const double vmd_delta = vmd_point_radius / 10.0;
//one sphere representing one point should have the same radius as the point + delta (just to cover the point ball)
const double vmd_constant = 4.0 * PI *vmd_point_radius *vmd_point_radius *vmd_point_radius / 3.0;

template <class Kernel_d, class Kernel_3>
typename Kernel_3::Point_3 point_d_to_3(typename Kernel_d::Point_d & p){
  typename Kernel_3::FT p0(CGAL::to_double(p[0]));
  typename Kernel_3::FT p1(CGAL::to_double(p[1]));
  typename Kernel_3::FT p2(CGAL::to_double(p[2]));
  typename Kernel_3::Point_3 p3(p0,p1,p2);
  return p3;
//  return typename Kernel_3::Point_3(p[0],p[1],p[2]);
}

template <class Kernel_d, class Kernel_3>
typename Kernel_3::Vector_3 vector_d_to_3(typename Kernel_d::Vector_d & v){
  return typename Kernel_3::Vector_3(CGAL::to_double(v[0]),CGAL::to_double(v[1]),CGAL::to_double(v[2]));
}


typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef K::Point_3 Point_3;
typedef K::Vector_3 Vector_3;
typedef K::Plane_3 Plane_3;
typedef std::vector<Point_3> Point_3_vec;
typedef std::vector<Point_3>::iterator Point_3_vec_iter;

typedef CGAL::Polygon_2<K> Polygon_2;
typedef K::Point_2 Point_2;
typedef std::vector<Point_2> Point_2_vec;
typedef std::vector<Point_2>::iterator Point_2_vec_iter;

// int slices_mol_id(int level){return 2*level;}
// int cuts_mol_id(int level){return 2*level+1;}

 int slices_mol_id(int level){return 3*level;}
 int cuts_mol_id(int level){return 3*level+1;}
 int rep_mol_id(int level){return 3*level+2;}


template <class Kernel>
void VMDrepresentation(std::ofstream &  fp, Point_3_vec_iter beg, Point_3_vec_iter end, typename Kernel::Hyperplane_d & cut_geom, int level){
    //convert plane to 3D
    typename Kernel::Vector_d v=cut_geom.orthogonal_vector() ;
    typename Kernel::Point_d orig(3, CGAL::ORIGIN);
    typename Kernel::Line_d line_orig(orig,v);
    typename Kernel::Point_d p=CGAL::object_cast<typename Kernel::Point_d>(CGAL::intersection(cut_geom, line_orig) );

    Point_3 p3=point_d_to_3<Kernel,K>(p);
    Vector_3 v3=vector_d_to_3<Kernel,K>(v);
    
    Plane_3 h(p3,v3);
    
    //project relevant points onto plane
    //and transform to 2d using plane
    Point_2_vec projected_vec;
    projected_vec.reserve(end-beg);
    for(Point_3_vec_iter it=beg; it!=end;it++)
      projected_vec.push_back(h.to_2d(*it));
    
/*    //DEBUG
    Point_3_vec projected_vec3;
    for(Point_2_vec_iter it=projected_vec.begin(); it!=projected_vec.end();it++)
      projected_vec3.push_back(h.to_3d(*it));
    print_point_3_coll(fp,projected_vec3.begin(),projected_vec3.end(),level);  

    for(Point_2_vec_iter it=projected_vec.begin(); it!=projected_vec.end();it++)
      cerr<<"PROJ_2D "<<*it<<endl;
    
    //DEBUG END*/
    
    //min rectangle, in 2d coordinates
    Point_2_vec convex_hull;
    CGAL::convex_hull_2( projected_vec.begin(), projected_vec.end(), std::back_inserter(convex_hull) );

    Polygon_2 p_m;
    CGAL::min_rectangle_2(convex_hull.begin(),convex_hull.end(),std::back_inserter(p_m));
 
    //output 2 triangles, in 3d coordinates
    std::vector<Point_3> vert;
    vert.reserve(4);
    vert.resize(4);

    int i=0;
    for(Polygon_2::Vertex_iterator it=p_m.vertices_begin();it!=p_m.vertices_end();it++){
      vert[i]=h.to_3d(*it);
      i++;
    }

//     //DEBUG
//     for(std::vector<Point_3>::iterator it=vert.begin();it!=vert.end();it++){
//       print_VMDsphere(fp, *it, 1, RESOLUTION, level);
//     }
//     for(Polygon_2::Vertex_iterator it=p_m.vertices_begin();it!=p_m.vertices_end();it++)
//       cerr<<"RECTANGLE_2D "<<*it<<endl;
// 
//     //DEBUG END

    fp<<"graphics $"<<MOL_ID<<cuts_mol_id(level)<<" triangle "  
      <<"{ "<<vert[0][0]<<" "<<vert[0][1]<<" "<<vert[0][2]<<" } "
      <<"{ "<<vert[1][0]<<" "<<vert[1][1]<<" "<<vert[1][2]<<" } "
      <<"{ "<<vert[2][0]<<" "<<vert[2][1]<<" "<<vert[2][2]<<" } "
      <<endl;

    fp<<"graphics $"<<MOL_ID<<cuts_mol_id(level)<<" triangle "  
      <<"{ "<<vert[2][0]<<" "<<vert[2][1]<<" "<<vert[2][2]<<" } "
      <<"{ "<<vert[3][0]<<" "<<vert[3][1]<<" "<<vert[3][2]<<" } "
      <<"{ "<<vert[0][0]<<" "<<vert[0][1]<<" "<<vert[0][2]<<" } "
      <<endl;
    
    
}


template <class Kernel>
void VMDrepresentation(std::ofstream &  fp, Point_3_vec_iter beg, Point_3_vec_iter end, Cut_geometry<Kernel> & cut_geom, int level){
  if(cut_geom.which()==1){//hyperplane
    VMDrepresentation<Kernel>(fp,beg,end,cut_geom.getHyperplane(),level);
    
  }else{//SPHERE
    typename Kernel::Point_d center=cut_geom.getSphere().center ;
    double radius=CGAL::sqrt(CGAL::to_double(cut_geom.getSphere().squared_radius)) ;

//    fp<<"graphics $"<<MOL_ID<<level<<" material Transparent"<<endl; // this doesn't work like color command, it affects the whole molecule....
    fp<<"graphics $"<<MOL_ID<<cuts_mol_id(level)<<" sphere { "<<CGAL::to_double(center[0])<<" "<<CGAL::to_double(center[1])<<" "<<CGAL::to_double(center[2])<<" } radius "<<radius<<" resolution "<<20<<endl;
//    fp<<"graphics $"<<MOL_ID<<level<<" material Opaque"<<endl; //


  }
}

#include "Representatives.h"

template <class PointCloudSlice>
void VMDrepresentation(std::ofstream &  fp, T_mean_representative<PointCloudSlice> & rep,int level, bool leaf){
    typename PointCloudSlice::Point_d center=rep.get_center();
  
  //volume is proportional to the number of represented points, for 1 point, radius must be equal to the point radius
  double radius=vmd_delta + pow( 3.0 * vmd_constant * rep.get_slice_ptr()->size() / (4.0*PI),1.0/3.0);
    
  if(!leaf){
    //fp<<"graphics $"<<MOL_ID<<rep_mol_id(level)<<" sphere { "<<CGAL::to_double(center[0]) <<" "<<CGAL::to_double(center[1])<<" "<<CGAL::to_double(center[2])<<" } radius "<<1/pow(2,level/3)<<" resolution "<<20<<endl;
    fp<<"graphics $"<<MOL_ID<<rep_mol_id(level)<<" sphere { "<<CGAL::to_double(center[0]) <<" "<<CGAL::to_double(center[1])<<" "<<CGAL::to_double(center[2])<<" } radius "<<radius<<" resolution "<<20<<endl;

  }else
    ////we divide level by 3, in order to have double the volume when a representative stands for a doubled quantity of points
    //fp<<"graphics $reps"<<" sphere { "<<CGAL::to_double(center[0]) <<" "<<CGAL::to_double(center[1])<<" "<<CGAL::to_double(center[2])<<" } radius "<<2*1/pow(2,level/3)<<" resolution "<<20<<endl;

    fp<<"graphics $reps"<<" sphere { "<<CGAL::to_double(center[0]) <<" "<<CGAL::to_double(center[1])<<" "<<CGAL::to_double(center[2])<<" } radius "<<radius<<" resolution "<<20<<endl;

  
}

//set leaf=true for special leaf representation
template <class PointCloudSlice>
void VMDrepresentation(std::ofstream &  fp, T_enc_ball_representative<PointCloudSlice> & rep,int level, bool leaf){
  typename PointCloudSlice::Point_d center=rep.get_center();
  
   //volume is proportional to the number of represented points, for 1 point, radius must be equal to the point radius
  double radius=vmd_delta + pow( 3.0 * vmd_constant * rep.get_slice_ptr()->size() / (4.0*PI),1.0/3.0);

  if(!leaf){
    //when enc sphere contains only one point its radius is 0, thatś why we use max
    fp<<"graphics $"<<MOL_ID<<rep_mol_id(level)<<" sphere { "<<CGAL::to_double(center[0]) <<" "<<CGAL::to_double(center[1])<<" "<<CGAL::to_double(center[2])<<" } radius "<<max(vmd_point_radius,CGAL::sqrt(CGAL::to_double(rep.get_squared_radius())))<<" resolution "<<20<<endl;
    //fp<<"graphics $reps"<<" sphere { "<<center[0] <<" "<<center[1]<<" "<<center[2]<<" } radius "<<sqrt(rep.get_squared_radius())<<" resolution "<<20<<endl;
  }else
//    //we divide level by 3, in order to have double the volume when a representative stands for a doubled quantity of points
//    fp<<"graphics $reps"<<" sphere { "<<CGAL::to_double(center[0]) <<" "<<CGAL::to_double(center[1])<<" "<<CGAL::to_double(center[2])<<" } radius "<<2*1/pow(2,level/3)<<" resolution "<<20<<endl;
    fp<<"graphics $reps"<<" sphere { "<<CGAL::to_double(center[0]) <<" "<<CGAL::to_double(center[1])<<" "<<CGAL::to_double(center[2])<<" } radius "<<radius<<" resolution "<<20<<endl;

}


template <class PointCloudSlice>
void VMDrepresentation(std::ofstream &  fp, T_mut_info_representative<PointCloudSlice> & rep,int level, bool leaf){
}

template <class PointCloudSlice>
void VMDrepresentation(std::ofstream &  fp, T_prob_representative<PointCloudSlice> & rep,int level, bool leaf){
}


///This class outputs a VMD file representing a 3D Point cloud and the RPTree constructed on it
///This class is parameterized by a tree traits and, thus, how the specific objects like Cut_geometry
///are represented are implemented outside.
///
///Each level of the tree is represented by two "molecule" objects in VMD: one for the slices that are present at the level and one for the cutting objects 
///corresponding to the level. level 0 is the first slice containing the whole point cloud (level 0 is the root node and so on)
///
///breadth first traversal is not performed. Simply, level is taken into account to associate each object to the corresponding "molecule".
template <class TreeTraits, class Representative>
class VMD_engine
{


public:
    typedef T_RPTree<TreeTraits> RPTree;
    typedef T_RPTree_node<typename TreeTraits::Node_traits, Representative> Tree_node;    
    typedef typename Tree_node::Point_cloud_slice Slice_type;
    typedef typename Slice_type::K Kernel_d;
    typedef typename Kernel_d::Point_d Point_d;
    typedef typename Kernel_d::FT FT;
    typedef typename Slice_type::point_d_iterator iterator;
    typedef typename Tree_node::Cut_geometry Cut_geometry;

//    typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
    typedef K::Point_3 Point_3;
    typedef std::vector<Point_3> Point_3_vec;
    typedef std::vector<Point_3>::iterator Point_3_vec_iter;
    
    
    VMD_engine(std::string fname){
      fp.open(fname.c_str(), std::ios::out);
      // check
      if (! fp.good()){
	std::cerr << "Fatal error: Cannot open file <" << fname << ">\n";
	exit(EXIT_FAILURE);
      }
      deepest_level_reached=-1;
      present_color=0;
            
    };
    
    ~VMD_engine(){  
      fp << "mol off all"<<endl;
      fp << "display resetview"<<endl;

      fp.close();}
    
    void generate_VMD_file(RPTree & t );

protected:    
    void check_new_level( int level);
//    void define_levels( int levels);

    void node_recursion(Tree_node * n, int level);
    void print_VMDsphere(Point_d center, FT radius, int resolution, int level);
    void set_new_color(int level);
    void print_point_d_coll(iterator it_beg, iterator it_end, int level);

    std::ofstream fp;
    int deepest_level_reached; // we use one molecule per level in order to progresively see cuts
    int present_color;
    Point_3_vec vect3;

    
private:
    VMD_engine(){}
  
    
};

template <class TreeTraits, class Representative>
void VMD_engine<TreeTraits, Representative>::generate_VMD_file(RPTree & t)
{
  fp << "## RPTREE REPRESENTATION"<<endl;
  if(t.get_root()!=NULL){
    
    //convert Point_d to Point_3
    size_t vec_size=t.get_root()->get_whole_pc().get_size();
    vect3.reserve(vec_size);
    //vect3.resize(vec_size);
    for(iterator it = t.get_root()->get_whole_pc().get_begin_point_d(); it != t.get_root()->get_whole_pc().get_end_point_d() ; it++){
      CGAL_precondition(it->dimension() == 3);
      Point_d aux=*it;
      vect3.push_back(point_d_to_3<Kernel_d,K>(aux));  
      
    }
    
    //for TESTing
    //cerr<<"D->3 CONVERSION"<<endl;
    //for(int j=0;j<vec_size;j++)
    //  cerr<<t.get_root()->get_whole_pc().at(j)<<" "<<vect3.at(j)<<endl;
    
   
    // print the whole point cloud just to be able to verify visually that nothing is lost
//     check_new_level(0);
//     set_new_color(0);
//     print_point_d_coll(t.get_root()->get_whole_pc().get_begin_point_d(),t.get_root()->get_whole_pc().get_end_point_d(),0);
//    node_recursion(t.get_root(),1);



    fp<<"mol new"<<endl;
    fp<<"mol delrep 0 top"<<endl;
    fp<<"mol rename top {REPRESENTATIVES}"<<endl; 
    fp<<"set reps [molinfo top]"<<endl;
    fp<<"graphics $reps material Opaque"<<endl; 
    fp<<"graphics $reps color 8"<<endl;

    node_recursion(t.get_root(),0);

  }
  
}

//since we use a molecule for each level, if some new level has been reached, we need to add its definition
template <class TreeTraits, class Representative>
void VMD_engine<TreeTraits, Representative>::check_new_level( int level)
{
  CGAL_precondition(level<=deepest_level_reached+1); //otherwise some level has been skipped
  if(level>deepest_level_reached){
      deepest_level_reached=level;
      fp<<"mol new"<<endl;
      fp<<"mol delrep 0 top"<<endl;
      fp<<"mol rename top {SLICES_LEVEL"<<level<<"}"<<endl; 
      fp<<"set mol_id"<<slices_mol_id(level)<<" [molinfo top]"<<endl;
      fp<<"set molid("<<slices_mol_id(level)<<") $"<< MOL_ID <<slices_mol_id(level)<<endl;
      fp<<"graphics $"<<MOL_ID<<slices_mol_id(level)<<" material Opaque"<<endl; // this doesn't work like color command, it affects the whole molecule....

      fp<<"mol new"<<endl;
      fp<<"mol delrep 0 top"<<endl;
      fp<<"mol rename top {CUTS_LEVEL"<<level<<"}"<<endl; 
      fp<<"set mol_id"<<cuts_mol_id(level)<<" [molinfo top]"<<endl;
      fp<<"set molid("<<cuts_mol_id(level)<<") $"<< MOL_ID <<cuts_mol_id(level)<<endl;
      fp<<"graphics $"<<MOL_ID<<cuts_mol_id(level)<<" material Transparent"<<endl; // this doesn't work like color command, it affects the whole molecule....

      fp<<"mol new"<<endl;
      fp<<"mol delrep 0 top"<<endl;
      fp<<"mol rename top {REPRESENTATIVES_LEVEL"<<level<<"}"<<endl; 
      fp<<"set mol_id"<<rep_mol_id(level)<<" [molinfo top]"<<endl;
      fp<<"set molid("<<rep_mol_id(level)<<") $"<< MOL_ID <<rep_mol_id(level)<<endl;
      fp<<"graphics $"<<MOL_ID<<rep_mol_id(level)<<" material Transparent"<<endl; // this doesn't work like color command, it affects the whole molecule....


    }
}

// template <class TreeTraits>
// void VMD_engine<TreeTraits>::define_levels( int levels){
//  
//   for(int i=0;i<levels+1;i++){ //+1 because we are showing the whole point cloud first
//     fp<<"mol new"<<endl;
//     fp<<"mol delrep 0 top"<<endl;
//     fp<<"mol rename top {Level"<<level-1<<"}"<<endl; //-1 since we are showing the whole point cloud twice
//     fp<<"set mol_id"<<level<<" [molinfo top]"<<endl;
//     fp<<"set molid("<<level<<") $"<< MOL_ID <<level<<endl;
//   }  
// }



//this sets a new color for next objects belonging to the specified level
template <class TreeTraits, class Representative>
void VMD_engine<TreeTraits, Representative>::set_new_color(int level)
{
  fp<<"graphics $"<<MOL_ID<<cuts_mol_id(level)<<" color "<<present_color<<endl;
  fp<<"graphics $"<<MOL_ID<<slices_mol_id(level)<<" color "<<present_color<<endl;
  fp<<"graphics $"<<MOL_ID<<rep_mol_id(level)<<" color "<<present_color<<endl;

  present_color=(present_color+1)%MAX_COLOR;

  
}


template <class TreeTraits, class Representative>
void VMD_engine<TreeTraits, Representative>::print_VMDsphere(Point_d center, FT radius, int resolution, int level){
  fp<<"graphics $"<<MOL_ID<<slices_mol_id(level)<<" sphere { "<<CGAL::to_double(center[0])<<" "<<CGAL::to_double(center[1])<<" "<<CGAL::to_double(center[2])<<" } radius "<<CGAL::to_double(radius)<<" resolution "<<resolution<<endl;
  
}

template <class TreeTraits, class Representative>
void VMD_engine<TreeTraits, Representative>::print_point_d_coll(iterator it_beg, iterator it_end, int level)
{
  for(iterator it = it_beg;it!=it_end;it++)
    print_VMDsphere(*it,vmd_point_radius,RESOLUTION,level);//we represent each point as a small sphere //center, radius, resolution

  
}


template <class TreeTraits, class Representative>
void VMD_engine<TreeTraits, Representative>::node_recursion(Tree_node *n, int level)
{
  CGAL_precondition(n != NULL);
  //level needs to be taken into account in printing out the color# for VMD
  check_new_level(level);
  set_new_color(level);

    VMDrepresentation<typename TreeTraits::Point_cloud_slice_type>(fp,n->rep,level,false);

    //print the representative as center if leaf
    if(((n->left==NULL)&&(n->right==NULL))||n->pruned)
      VMDrepresentation<typename TreeTraits::Point_cloud_slice_type>(fp,n->rep,level,true);

    
  //print the slice
  print_point_d_coll(n->slice->get_begin_point_d(), n->slice->get_end_point_d(),level);
    
  
  if((n->cut_geom !=NULL)&&!n->pruned){
  // THIS NEEDS TO BE IMPLEMENTED FOR THE SPECIFIC CUT_GEOM CLASS WE ARE USING, OUTSIDE THIS CLASSS
   VMDrepresentation<Kernel_d>(fp, vect3.begin()+ n->slice->get_bound_beg(), vect3.begin()+ n->slice->get_bound_end()+1, *(n->cut_geom),level);
  
    
  }
  if((n->left!=NULL)&&!n->pruned)
    node_recursion(n->left,level+1);
  if((n->right!=NULL)&&!n->pruned)
    node_recursion(n->right,level+1);

}




#endif // VMD_ENGINE_H

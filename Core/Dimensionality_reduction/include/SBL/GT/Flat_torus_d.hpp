

// Point_d on a flat torus
//i===============================================================================

template <class FT>
class T_Flat_torus_point_d{

  typedef T_Flat_torus_point_d<FT> FT_Point_d;

  // Constructor from container


};

// Embedding a point into the local frame of another one
//i===============================================================================
temlate <class FTPointd>
class T_Flat_torus_d_embedder{

  // Embed point p in the local frame of point o
  FTPointd operator()(const FTPointd& o, const FTPointd& p) {}

};

// Various distances on the flat torus
//i===============================================================================
temlate <class FTPointd>
class T_Flat_torus_d_squared_euclidean_distance{

  // Embed point p in the local frame of point o
  FTPointd operator()(const FTPointd& o, const FTPointd& p) {}

};

temlate <class FTPointd>
class T_Flat_torus_d_L1_distance{

  // Embed point p in the local frame of point o
  FTPointd operator()(const FTPointd& o, const FTPointd& p) {}

};


// Function using eigen representations
//i===============================================================================
// Distance used to perform ANN queries
template <class Eigen_matrix_type> class Distance_functor{
public:

      typedef typename Eigen_matrix_type::Scalar    FT;
      typedef Eigen_matrix_type Point;


 FT operator()(const Point& p, const Point& q)const  {
     Point Euclidiancenterdiff(p.rows(),p.cols());
     Euclidiancenterdiff=p-q;
     for(unsigned j=0;j<p.cols();j++){
         if(Euclidiancenterdiff(0,j)>CGAL_PI)
             Euclidiancenterdiff(0,j)+=-2*CGAL_PI;
         else if(Euclidiancenterdiff(0,j)<-CGAL_PI)
             Euclidiancenterdiff(0,j)+=2*CGAL_PI;
     }
     return Euclidiancenterdiff.norm();
 }
};

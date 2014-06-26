#include <SBL/Modules/Module_base.hpp>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include <fstream>
#include <iostream>
#include <CGAL/Cartesian_d.h> 

// Defining a simple module requires three steps:
// -- First, define required types and in particular the Module_input class
// -- Second, defint the internal and output types
// -- Third, re-implement the required functions, which are virtual in the base class

// In the sequel, we provide a module computing the factorial of an integer


template<class Traits>
class T_Sampling_diversity_assessment_module: public SBL::Modules::Module_base
{
public:

  // First, define required types
  typedef SBL::Modules::Module_base Base;

typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>  Matrix;

typedef CGAL::Cartesian<double>                              K3;

typedef K3::Point_3                                          Point_3;

typedef CGAL::Cartesian_d<double>                            K;

typedef K::FT                                                FT;

typedef K::Point_d                                           Point_d;

typedef Point_d                                              Conformation;

typedef SBL::CSB::T_Least_RMSD_cartesian<Conformation>            LRMSD;

  
  //Input base for this module: declares the inputs 
  // NB: the number whose factorial will be computed is an attribute
  class Sampling_diversity_assessment_input : public Base::Module_input
  {
  public:
    
    std::vector<Point_d>* points;
    
    Sampling_diversity_assessment_input(void){}


  };
  typedef Sampling_diversity_assessment_input  Module_input;



  typedef SBL::CSB::T_Least_RMSD_cartesian<Point_d> Distance_base;
  
  struct Distance : Distance_base
  {
  inline typename Distance_base::FT operator()(Point_d& p , Point_d& q)const
  {
    std::vector<typename Distance_base::FT> coords;
    
    for(unsigned i = 0; i < p.dimension(); i++)
      coords.push_back(-p[i]);
    
    Point_d mp(coords.size(), coords.begin(), coords.end());

    typename Distance_base::FT dist_pq =  Distance_base::operator()(p, q);
    typename Distance_base::FT dist_mpq = Distance_base::operator()(mp, q);
    typename Distance_base::FT dist = std::min(dist_pq, dist_mpq);

    return dist;
  }
};
  
  //Output type: the spanning tree of the nng

  std::multimap<double, unsigned> m_lengths_bb;


  // Third, re-implement the required functions, which are virtual in the base class

  //Construction by initializing the Base class: there is no argument given to
  //the constructor of the base class, meaning that there is no command line option associated to this module
  T_Sampling_diversity_assessment_module(void)  : Base()
  {
  }

  //Reimplement the run method of the base class: the input argument has to be cast to the input type of this module.
  void run(typename Base::Module_input& input, bool verbose, std::ostream& out)
  {
    Module_input& input_spe = (Module_input&)input;
    compute_bounding_box(input_spe.points->begin(), input_spe.points->end());

  }


  //Reimplement the statistics method of the base class
  void statistics(std::ostream& out)
  {

    typename std::multimap<double, unsigned>::const_iterator median = m_lengths_bb.begin();
    std::advance(median, m_lengths_bb.size() / 2);

    double mean = 0;
    for(typename std::multimap<double, unsigned>::const_iterator it = m_lengths_bb.begin(); it != m_lengths_bb.end(); it++)
      mean += it->first / m_lengths_bb.size();
    
    std::cout << "min length in bounding box: " << m_lengths_bb.begin()->first << std::endl;
    std::cout << "max length in bounding box: " << m_lengths_bb.rbegin()->first << std::endl;
    std::cout << "median length in bounding box: " << median->first << std::endl;
    std::cout << "mean length in bounding box: " << mean << std::endl;

  }

  template <class InputIterator>
  void compute_bounding_box(InputIterator begin, InputIterator end)
  {
    assert(std::distance(begin, end) > 0);
    assert(begin->dimension() % 3 == 0);

    unsigned n = std::distance(begin, end);
    unsigned dim = begin->dimension();

    std::list<Matrix> matrices;
    for(InputIterator it = begin; it != end; it++)
      {
	Matrix M(3, (begin->dimension() / 3));
	compute_centered_matrix(*it, M);
	matrices.push_back(M);
      }
    
    std::list<Matrix> rotated_matrices;
    for(std::list<Matrix>::const_iterator it = matrices.begin(); it != matrices.end(); it++)
      if(it == matrices.begin())
	rotated_matrices.push_back(*it);
      else
	{
	  Matrix M(3, (begin->dimension() / 3));
	  compute_rotated_matrix(3, *matrices.begin(), *it, M);
	  rotated_matrices.push_back(M);
	}
    
    std::vector<double> min(dim, 0.);
    std::vector<double> max(dim, 0.);
    for(typename std::list<Matrix>::const_iterator it = rotated_matrices.begin(); it != rotated_matrices.end(); it++)
      for(unsigned j = 0; j < dim; j++)
	{
	  if(it == matrices.begin() || (*it)(j % 3, j / 3) < min[j])
	    min[j] = (*it)(j % 3, j / 3);
	  if(it == matrices.begin() || (*it)(j % 3, j / 3) > max[j])
	    max[j] = (*it)(j % 3, j / 3);
	}

    std::multimap<double, unsigned> lengths;
    for(unsigned i = 0; i < min.size(); i++)
      lengths.insert(std::make_pair(max[i] - min[i], i));


  }
void compute_rotated_matrix(int dimension, const Matrix& ref, const Matrix& M, Matrix& res)
{
  // 2. opt translation
  // 2a. Covariance matrix C = M1 * M2^t; then, decompose C as C = V S W^t
  Matrix C  = ref * M.transpose();

  // Computes / recomputes the SVD decomposition C = V S W^*
  Eigen::JacobiSVD<Matrix> svd(C, Eigen::ComputeFullU | Eigen::ComputeFullV);
  Matrix V = svd.matrixU();
  Matrix W = svd.matrixV();
  assert(CGAL::sign((W*V.transpose()).determinant()) == CGAL::sign(C.determinant()));

  Matrix E(dimension, dimension);
  for(unsigned i = 0; i < dimension; i++)
    for(unsigned j = 0; j < dimension; j++)
      if(i == j && i + 1 < dimension)
	E(i, j) = 1;
      else if(i == j && i + 1 == dimension)
	E(i, j) = CGAL::sign(C.determinant());
      else
	E(i, j) = 0;
    
  // Finally, the optimation rigid motion
  Matrix U = W * E * V.transpose();

  res = U.transpose()*M;
}
template <class PointD>
void compute_centered_matrix(const PointD& p, Matrix& M)
  {
  assert(p.dimension() % 3 == 0);

  std::list<Point_3> points;
  for(unsigned i = 0; i < p.dimension(); i += 3)
    points.push_back(Point_3(p[i], p[i+1], p[i+2]));
  
  Point_3 centroid = CGAL::centroid(points.begin(), points.end());
  for(unsigned i = 0; i < p.dimension(); i++)
    M(i % 3, i / 3) = p[i] - centroid[p.dimension() % 3]; 

}
};//end T_Sampling_diversity_assessment_module

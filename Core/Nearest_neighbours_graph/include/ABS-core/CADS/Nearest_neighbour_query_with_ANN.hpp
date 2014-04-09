#ifndef _NEAREST_NEIGHBOUR_QUERY_WITH_ANN_H_
#define _NEAREST_NEIGHBOUR_QUERY_WITH_ANN_H_

#include <cstdlib>
#include <ANN/ANN.h>
#include <complex>
#include <assert.h>

class Nearest_neighbour_query_with_ANN{

private:

  
  //! the approximation error needed by ANN 
  double           m_eps;

  //! the dimension of the samples
  unsigned         m_dim_d;

  ANNpointArray    m_points_ann;
 
  //! the kd tree: the core of ANN
  ANNkd_tree*      m_kdTree ;
  //! the nb of neighbours sought
  unsigned         m_nb_nn;

public:

  Nearest_neighbour_query_with_ANN(unsigned nb_nn, const double& eps);

  ~Nearest_neighbour_query_with_ANN(void);
  
  
  //! \name Private internal methods

 private:

  ///translates the set of samples into the format requiered to use ANN
  template <class InputIterator>
  void create_points_in_ANN_format(InputIterator begin, InputIterator end);
  //!\name Functor

 public:
  template <class InputIterator, class Dummy>
  void init(InputIterator begin, InputIterator end, Dummy d);

  //!find exact neighbours and put them in a map index to vector of distances
  //! note: the default config of ANN is to report self-neighbors. thus, we seek nb_nn+1 neighbors
  //! and discard the first one
  template<class OutputIterator>
  OutputIterator operator()(unsigned index_u, OutputIterator out);

};


Nearest_neighbour_query_with_ANN::
Nearest_neighbour_query_with_ANN(unsigned nb_nn,const double& eps):
  m_eps(eps), m_nb_nn(nb_nn)
{
}
Nearest_neighbour_query_with_ANN::
~Nearest_neighbour_query_with_ANN(void){
    
  delete[] this->m_points_ann;
  delete this->m_kdTree;

}
template <class InputIterator, class Dummy>
void Nearest_neighbour_query_with_ANN::
init(InputIterator begin, InputIterator end, Dummy d)
{
  assert(begin != end);
  m_dim_d = (*begin)->dimension();

  //adapt the points into ANN compatible format
  this->create_points_in_ANN_format(begin, end);

  //initialize the kd tree
  this->m_kdTree = new ANNkd_tree(this->m_points_ann, std::distance(begin, end), this->m_dim_d);
}

template <class InputIterator>
void Nearest_neighbour_query_with_ANN::
  create_points_in_ANN_format(InputIterator begin, InputIterator end)
{

  //allocate storage for input points
  this->m_points_ann = annAllocPts(std::distance(begin, end), this->m_dim_d);
    
  unsigned n = 0;
  for (InputIterator it = begin; it != end; it++, n++)
    // Fill the coordinates of the i-th sample
    for (unsigned i = 0; i < this->m_dim_d; i++)
      {
	double coord = (*it)->cartesian(i);
	this->m_points_ann[n][i] =coord;
      }
      
}

template<class OutputIterator>
OutputIterator Nearest_neighbour_query_with_ANN::
operator()(unsigned index_u, OutputIterator out)
{
  ANNidxArray nnIdx = new ANNidx[m_nb_nn+1];   // indices of the k approx NN
  ANNdistArray dists = new ANNdist[m_nb_nn+1]; // corresponding distances
    
  m_kdTree->annkSearch(m_points_ann[index_u], m_nb_nn+1, nnIdx, dists , this->m_eps);

  for(int i = 0; i < m_nb_nn+1; i++){

    // skip the self neighbor
    if (dists[ i ] == 0) continue;
	
    *out = std::make_pair(nnIdx[i], dists[i]);
    out++;
	  
  }//neighbors of sample recorded in NNG
          
  delete[] nnIdx;
  delete[] dists;
  annClose();

  return out;
    
}
// template<class OutputIterator>
// OutputIterator Nearest_neighbour_query_with_ANN::
// operator()(unsigned index_u, OutputIterator out)
// {
//   ANNidxArray nnIdx = new ANNidx[m_nb_nn+1];   // indices of the k approx NN
//   ANNdistArray dists = new ANNdist[m_nb_nn+1]; // corresponding distances
    
//   m_kdTree->annkSearch(m_points_ann[index_u], m_nb_nn+1, nnIdx, dists , this->m_eps);

//   for(int i = 0; i < m_nb_nn+1; i++){

//     // skip the self neighbor
//     if (dists[ i ] == 0) continue;
	
//     *out = std::make_pair(nnIdx[i], dists[i]);
//     out++;
	  
//   }//neighbors of sample recorded in NNG
          
//   delete[] nnIdx;
//   delete[] dists;
//   annClose();

//   return out;
    
// }

#endif

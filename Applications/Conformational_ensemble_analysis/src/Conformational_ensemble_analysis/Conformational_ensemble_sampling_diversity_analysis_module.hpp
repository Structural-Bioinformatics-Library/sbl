#ifndef _SBL_MODULES_CONFORMATIONAL_ENSEMBLE_SAMPLING_DIVERSITY_ANALYSIS_MODULE_HPP_
#define _SBL_MODULES_CONFORMATIONAL_ENSEMBLE_SAMPLING_DIVERSITY_ANALYSIS_MODULE_HPP_

#include <SBL/Modules/Module_base.hpp>

#include <SBL/CSB/Least_RMSD_cartesian.hpp>

#include <boost/serialization/nvp.hpp>

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template<class ModuleInput, class ModuleTraits>
    class T_Conformational_ensemble_sampling_diversity_analysis_module;

    template<class ModuleInput, class ModuleTraits>
    class T_Conformational_ensemble_sampling_diversity_analysis_module: public SBL::Modules::Module_base
    {
    public:

      // First, define required types
      typedef SBL::Modules::Module_base Base;

      typedef typename ModuleTraits::Conformation                    Conformation;

      typedef typename ModuleTraits::Point_3                         Point_3;

    private:

      typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>  Matrix;

      typedef SBL::CSB::T_Least_RMSD_cartesian<Conformation>         Distance_base;

      typedef typename Distance_base::FT                             FT;
  
      struct Distance;
  
    private:

      //Parameters
      char                            m_mode;

      //Output type
      std::multimap<double, unsigned> m_lengths_bb;

      std::vector<FT>                 m_rmsf;

      std::vector<Conformation>       m_duplicata;

    public:

      // Third, re-implement the required functions, which are virtual in the base class

      inline T_Conformational_ensemble_sampling_diversity_analysis_module(void);

      //Reimplement the run method of the base class: the input argument has to be cast to the input type of this module.
      inline void run(SBL::Modules::Module_input& input, bool verbose, std::ostream& out);

      //Reimplement the statistics method of the base class
      inline void statistics(std::ostream& out);

      //Reimplement the report
      inline void report(const std::string& prefix);
  
      //Serialization
      template <class Archive>inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version);
      

      //Bounding Box Computations

    private:

      template <class InputIterator>
      inline void compute_bounding_box(InputIterator begin, InputIterator end);

      inline void compute_rotated_matrix(int dimension, const Matrix& ref, const Matrix& M, Matrix& res);

      inline void compute_centered_matrix(const Conformation& p, Matrix& M);

      template <class InputIterator, class OutputIterator>
      inline OutputIterator compute_registered_matrices(InputIterator begin, InputIterator end, OutputIterator out);

      //RMSF Computations

    private:

      template <class InputIterator>
      inline void compute_rmsf(InputIterator begin, InputIterator end, unsigned atom_position);

      template <class InputIterator>
      inline void compute_rmsf(InputIterator begin, InputIterator end);


    };//end T_Conformational_ensemble_sampling_diversity_analysis_module

    //Implementation

    template <class ModuleInput, class ModuleTraits>
    struct T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleInput, ModuleTraits>::
      Distance : public Distance_base
    {
      inline typename Distance_base::FT operator()(const Conformation& p , const Conformation& q)const
      {
	std::vector<typename Distance_base::FT> coords;
    
	for(unsigned i = 0; i < p.dimension(); i++)
	  coords.push_back(-p[i]);
    
	Conformation mp(coords.size(), coords.begin(), coords.end());

	typename Distance_base::FT dist_pq =  Distance_base::operator()(p, q);
	typename Distance_base::FT dist_mpq = Distance_base::operator()(mp, q);
	typename Distance_base::FT dist = std::min(dist_pq, dist_mpq);

	return dist;
      }
    };//end class Distance

    template <class ModuleInput, class ModuleTraits>
    T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleInput, ModuleTraits>::
    T_Conformational_ensemble_sampling_diversity_analysis_module(void) 
      : Base(),
	m_mode('c'),
	m_rmsf()
    {
    }

    template <class ModuleInput, class ModuleTraits>
    void
    T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleInput, ModuleTraits>::
    run(SBL::Modules::Module_input& input, bool verbose, std::ostream& out)
    {
      ModuleInput& input_spe = (ModuleInput&)input;

      std::list<Matrix> matrices;
      this->compute_registered_matrices(input_spe.points_begin(), input_spe.points_end(), std::back_inserter(matrices));
      this->compute_bounding_box(matrices.begin(), matrices.end());
      this->compute_rmsf(matrices.begin(), matrices.end());
      // switch(this->m_mode)
      // 	{
      // 	case 'c' :
      // 	  std::list<Matrix> matrices;
      // 	  this->compute_registered_matrices(input_spe.points_begin(), input_spe.points_end(), std::back_inserter(matrices));
      // 	  this->compute_bounding_box(matrices.begin(), matrices.end());
      // 	  this->compute_rmsf(input_spe.points_begin(), input_spe.points_end());

      // 	   break;
      // 	 case 'i' :
      // 	   std::list<Matrix> matrices;
      // 	  this->compute_registered_matrices(input_spe.points_begin(), input_spe.points_end(), std::back_inserter(matrices));
      // 	  this->compute_bounding_box(matrices.begin(), matrices.end());
      // 	  this->compute_rmsf(input_spe.points_begin(), input_spe.points_end());
      // 	  break;
      // 	}
    }

    template <class ModuleInput, class ModuleTraits>
    void
    T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleInput, ModuleTraits>::
    statistics(std::ostream& out)
    {

      if(this->m_mode != 'c' && this->m_mode != 'i')
	return;

      if(this->m_mode == 'c')
	out << "Sampling diversity with cartesian coordinates statistics..." << std::endl;
      else
	out << "Sampling diversity with internal coordinates statistics..." << std::endl;

      typename std::multimap<double, unsigned>::const_iterator median = m_lengths_bb.begin();
      std::advance(median, m_lengths_bb.size() / 2);

      double mean = 0;
      for(typename std::multimap<double, unsigned>::const_iterator it = m_lengths_bb.begin(); it != m_lengths_bb.end(); it++)
	mean += it->first / m_lengths_bb.size();
    
      out << "min length in bounding box: " << m_lengths_bb.begin()->first << std::endl;
      out << "max length in bounding box: " << m_lengths_bb.rbegin()->first << std::endl;
      out << "median length in bounding box: " << median->first << std::endl;
      out << "mean length in bounding box: " << mean << std::endl;

      out<<"RMS fluctuations"<<std::endl;
      // if(this->m_mode == 'i')
      for(unsigned i = 0; i < this->m_rmsf.size(); i++)
	out << i+1 << " " << this->m_rmsf[i] << std::endl;

    }
    template <class ModuleInput, class ModuleTraits>
    void
    T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleInput, ModuleTraits>::report(const std::string& prefix){
    }

    template<class ModuleInput, class ModuleTraits>
    template <class Archive>
    inline void 
    T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleInput,ModuleTraits>:: serialize(Archive& ar, const unsigned BOOST_PFTO int version) 
    {
      std::list<double> bbox; 
      std::list<double> rmsf;
      
      std::copy(m_rmsf.begin(), m_rmsf.end(), std::back_inserter(rmsf));

      std::cout<<"RMSF" << m_rmsf.size() << rmsf.size()<<std::endl;
	             typename std::multimap<double, unsigned>::const_iterator median = m_lengths_bb.begin();
      std::advance(median, m_lengths_bb.size() / 2);

      double mean = 0;
      for(typename std::multimap<double, unsigned>::const_iterator it = m_lengths_bb.begin(); it != m_lengths_bb.end(); it++)
        mean += it->first / m_lengths_bb.size();

      bbox.push_back(m_lengths_bb.begin()->first);
      bbox.push_back(m_lengths_bb.rbegin()->first);
      bbox.push_back(median->first);
      bbox.push_back(mean);

      ar & boost::serialization::make_nvp("bbox", bbox);
      ar & boost::serialization::make_nvp("rmsf", rmsf);

    }

    template <class ModuleInput, class ModuleTraits>
    void
    T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleInput, ModuleTraits>::
    compute_rotated_matrix(int dimension, const Matrix& ref, const Matrix& M, Matrix& res)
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


    template <class ModuleInput, class ModuleTraits>
    void
    T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleInput, ModuleTraits>::
    compute_centered_matrix(const Conformation& p, Matrix& M)
    {
      assert(p.dimension() % 3 == 0);

      std::list<Point_3> points;
      for(unsigned i = 0; i < p.dimension(); i += 3)
	points.push_back(Point_3(p[i], p[i+1], p[i+2]));
  
      Point_3 centroid = CGAL::centroid(points.begin(), points.end());
      for(unsigned i = 0; i < p.dimension(); i++)
	M(i % 3, i / 3) = p[i] - centroid[p.dimension() % 3]; 

    }
    
    template <class ModuleInput, class ModuleTraits>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleInput, ModuleTraits>::
    compute_registered_matrices(InputIterator begin, InputIterator end, OutputIterator out)
    {
      std::list<Matrix> matrices;
      for(InputIterator it = begin; it != end; it++)
	{
	  Matrix M(3, (begin->dimension() / 3));
	  compute_centered_matrix(*it, M);
	  matrices.push_back(M);
	}
    
      for(std::list<Matrix>::const_iterator it = matrices.begin(); it != matrices.end(); it++)
	if(it == matrices.begin())
	  *out = *it;
	else
	  {
	    Matrix M(3, (begin->dimension() / 3));
	    compute_rotated_matrix(3, *matrices.begin(), *it, M);
	    *out = M;
	  }

      return out;
    }

    template <class ModuleInput, class ModuleTraits>
    template <class InputIterator>
    void
    T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleInput, ModuleTraits>::
    compute_bounding_box(InputIterator begin, InputIterator end)
    {
      assert(std::distance(begin, end) > 0);
      unsigned dim = begin->rows()*begin->cols();
    
      std::vector<double> min(dim, 0.);
      std::vector<double> max(dim, 0.);
      for(InputIterator it = begin; it != end; it++)
	for(unsigned j = 0; j < dim; j++)
	  {
	    if(it == begin || (*it)(j % 3, j / 3) < min[j])
	      min[j] = (*it)(j % 3, j / 3);
	    if(it == begin || (*it)(j % 3, j / 3) > max[j])
	      max[j] = (*it)(j % 3, j / 3);
	  }

      for(unsigned i = 0; i < min.size(); i++)
	m_lengths_bb.insert(std::make_pair(max[i] - min[i], i));


    }

    template <class ModuleInput, class ModuleTraits>
    template <class InputIterator>
    void
    T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleInput, ModuleTraits>::
    compute_rmsf(InputIterator begin, InputIterator end, unsigned atom_position)
    {
      assert(atom_position < begin->cols());

      std::vector<Point_3> atoms;
      for(InputIterator it = begin; it != end; it++)
	atoms.push_back(Point_3((*it)(0, atom_position), 
				(*it)(1, atom_position), 
				(*it)(2, atom_position)));

      Point_3 centroid = CGAL::centroid(atoms.begin(), atoms.end());

      FT rmsf = 0;
      for(unsigned i = 0; i < atoms.size(); i++)
	rmsf += (centroid - atoms[i]).squared_length();
      this->m_rmsf.push_back(CGAL::sqrt(rmsf/atoms.size()));
    }


    template <class ModuleInput, class ModuleTraits>
    template <class InputIterator>
    void
    T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleInput, ModuleTraits>::
    compute_rmsf(InputIterator begin, InputIterator end)
    {
      assert(std::distance(begin, end) > 0);
      assert(begin->rows() == 3);

      this->m_rmsf.clear();
      for(unsigned i = 0; i < begin->cols(); i++)
	this->compute_rmsf(begin, end, i);

    }


  }//end namespace Modules

}//end namespace SBL

#endif

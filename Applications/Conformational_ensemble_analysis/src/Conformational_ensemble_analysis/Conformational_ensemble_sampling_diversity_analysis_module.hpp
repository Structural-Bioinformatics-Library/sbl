// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                 Christine Roth <christine.roth@inria.fr>
//                
//

#ifndef _SBL_MODULES_CONFORMATIONAL_ENSEMBLE_SAMPLING_DIVERSITY_ANALYSIS_MODULE_HPP_
#define _SBL_MODULES_CONFORMATIONAL_ENSEMBLE_SAMPLING_DIVERSITY_ANALYSIS_MODULE_HPP_

/**
   \file Conformational_ensemble_sampling_diversity_analysis_module.hpp

   \brief Module for analyzing the diversity of a conformational ensemble.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SBL_GT_POINT_CLOUD_RIGID_REGISTRATION_3_HPP_
#include <SBL/GT/Point_cloud_rigid_registration_3.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template<class ModuleTraits>
    class T_Conformational_ensemble_sampling_diversity_analysis_module;


    /**
       \sbl_add_package_internal_class{Conformational_ensemble_analysis, 

       \class T_Conformational_ensemble_sampling_diversity_analysis_module

       \brief Module for analyzing the diversity of a conformational ensemble

       \details Module for computing the MST of an input NNG

       \tparam ModuleTraits Trais class defining the type Conformation representing a sample point\, the type FT representing the numeric type\, and Point_3 representing a 3D point.
       }

    */
    template<class ModuleTraits>
    class T_Conformational_ensemble_sampling_diversity_analysis_module: public SBL::Modules::Module_base
    {

    public:

      typedef T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleTraits> Self;

      // First, define required types
      typedef SBL::Modules::Module_base                                                  Base;

      typedef typename ModuleTraits::Conformation                                        Conformation;
      
      typedef typename ModuleTraits::Conformation_traits                                 Conformation_traits;

      typedef typename ModuleTraits::FT                                                  FT;

      typedef typename ModuleTraits::Point_3                                             Point_3;

    private:

      typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>                      Matrix;

      //! \name Attributes
      //! @{
  
    private:

      //! Input container of conformations
      std::vector<Conformation>*      m_conformations;

      //! Output map from lengths to bounding box
      std::multimap<double, unsigned> m_lengths_bb;

      //! Output rmsf
      std::vector<FT>                 m_rmsf;

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:

      // Third, re-implement the required functions, which are virtual in the base class

      inline T_Conformational_ensemble_sampling_diversity_analysis_module(void);

      inline T_Conformational_ensemble_sampling_diversity_analysis_module(const Self& other);

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      inline std::vector<Conformation>*& get_conformations(void);

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void) const override;

      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::clone
      inline Self* clone(void)const;

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void) const override;

      //! @}
      //! \name Serialization
      //! @{
    

    public:
  
      template <class Archive>inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version);
      

      //Bounding Box Computations

    private:

      template <class InputIterator>
      inline void compute_bounding_box(InputIterator begin, InputIterator end);

      inline void compute_rotated_matrix(std::size_t dimension, const Matrix& ref, const Matrix& M, Matrix& res);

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

    template <class ModuleTraits>
    T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleTraits>::
    T_Conformational_ensemble_sampling_diversity_analysis_module(void) 
      : Base(),
	m_conformations(NULL)
    {
    }

    template <class ModuleTraits>
    T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleTraits>::
    T_Conformational_ensemble_sampling_diversity_analysis_module(const Self& other) 
      : Base(),
	m_conformations(NULL)
    {
    }


    template <class ModuleTraits>
    std::vector<typename T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleTraits>::Conformation>*&
    T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleTraits>::
    get_conformations(void)
    {
      return this->m_conformations;
    }

    template <class ModuleTraits>
    void
    T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      std::list<Matrix> matrices;
      this->compute_registered_matrices(this->m_conformations->begin(), this->m_conformations->end(), std::back_inserter(matrices));
      this->compute_bounding_box(matrices.begin(), matrices.end());
      this->compute_rmsf(matrices.begin(), matrices.end());
    }

    template <class ModuleTraits>
    bool
    T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleTraits>::
    is_runnable(void)const
    {
      return this->m_conformations != NULL;
    }

    template <class ModuleTraits>
    T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleTraits>*
    T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }

    template <class ModuleTraits>
    std::string
    T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleTraits>::
    get_name(void)const
    {
      return "Conformational_ensemble_analysis";
    }
    template <class ModuleTraits>
    void
    T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      out << "Sampling diversity with cartesian coordinates statistics..." << std::endl;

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
      for(unsigned i = 0; i < this->m_rmsf.size(); i++)
	out << i+1 << " " << this->m_rmsf[i] << std::endl;

    }

    template<class ModuleTraits>
    template <class Archive>
    inline void 
    T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleTraits>:: serialize(Archive& ar, const unsigned BOOST_PFTO int version) 
    {
      std::list<double> bbox_stats; 
      std::list<double> bbox; 
      std::list<double> rmsf;

      if(m_lengths_bb.size() == 0)
	return;
      std::copy(m_rmsf.begin(), m_rmsf.end(), std::back_inserter(rmsf));

      // std::cout<<"RMSF" << m_rmsf.size() << rmsf.size()<<std::endl;
      typename std::multimap<double, unsigned>::const_iterator median = m_lengths_bb.begin();
      std::advance(median, m_lengths_bb.size() / 2);

      double mean = 0;
      double diameter = 0;
      for(typename std::multimap<double, unsigned>::const_iterator it = m_lengths_bb.begin(); it != m_lengths_bb.end(); it++)
	{
	  diameter += it->first*it->first;
	  mean += it->first / m_lengths_bb.size();
	  bbox.push_back(it->first);
	}
      diameter = CGAL::sqrt(diameter);

      double v = m_lengths_bb.begin()->first;
      ar & boost::serialization::make_nvp("bbox_min", v);
      v = m_lengths_bb.rbegin()->first;
      ar & boost::serialization::make_nvp("bbox_max", v);
      v = median->first;
      ar & boost::serialization::make_nvp("bbox_median", v);
      v = mean;
      ar & boost::serialization::make_nvp("bbox_mean", v);
      v = diameter;
      ar & boost::serialization::make_nvp("bbox_diameter", v);
      ar & boost::serialization::make_nvp("bbox", bbox);
      ar & boost::serialization::make_nvp("rmsf", rmsf);

    }

    template <class ModuleTraits>
    void
    T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleTraits>::
    compute_rotated_matrix(std::size_t dimension, const Matrix& ref, const Matrix& M, Matrix& res)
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
      for(std::size_t i = 0; i < dimension; i++)
	for(std::size_t j = 0; j < dimension; j++)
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


    template <class ModuleTraits>
    void
    T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleTraits>::
    compute_centered_matrix(const Conformation& p, Matrix& M)
    {
      assert(Conformation_traits::dimension(p) % 3 == 0);

      std::list<Point_3> points;
      for(std::size_t i = 0; i < Conformation_traits::dimension(p); i += 3)
	points.push_back(Point_3(Conformation_traits::at(p, i), Conformation_traits::at(p, i+1), Conformation_traits::at(p, i+2)));
  
      Point_3 centroid = CGAL::centroid(points.begin(), points.end());
      for(std::size_t i = 0; i < Conformation_traits::dimension(p); i++)
	M(i % 3, i / 3) = Conformation_traits::at(p, i) - centroid[Conformation_traits::dimension(p) % 3]; 
      
    }
    
    template <class ModuleTraits>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleTraits>::
    compute_registered_matrices(InputIterator begin, InputIterator end, OutputIterator out)
    {
      std::list<Matrix> matrices;
      for(InputIterator it = begin; it != end; it++)
	{
	  Matrix M(3, (Conformation_traits::dimension(*begin) / 3));
	  compute_centered_matrix(*it, M);
	  matrices.push_back(M);
	}
    
      for(std::list<Matrix>::const_iterator it = matrices.begin(); it != matrices.end(); it++)
	if(it == matrices.begin())
	  *out = *it;
	else
	  {
	    Matrix M(3, (Conformation_traits::dimension(*begin) / 3));
	    compute_rotated_matrix(3, *matrices.begin(), *it, M);
	    *out = M;
	  }

      return out;
    }

    template <class ModuleTraits>
    template <class InputIterator>
    void
    T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleTraits>::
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

    template <class ModuleTraits>
    template <class InputIterator>
    void
    T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleTraits>::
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


    template <class ModuleTraits>
    template <class InputIterator>
    void
    T_Conformational_ensemble_sampling_diversity_analysis_module<ModuleTraits>::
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

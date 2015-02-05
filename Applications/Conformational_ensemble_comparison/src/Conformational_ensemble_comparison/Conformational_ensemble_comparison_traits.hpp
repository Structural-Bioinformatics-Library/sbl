#ifndef _CONFORMATIONAL_ENSEMBLE_COMPARISON_TRAITS_HPP_
#define _CONFORMATIONAL_ENSEMBLE_COMPARISON_TRAITS_HPP_

#include <SBL/Models/Sample_as_point_d.hpp>

#include <SBL/CSB/Least_RMSD_cartesian.hpp>

//List of classes
template <class Kernel>
class T_Conformational_ensemble_comparison_traits;

template <class Kernel>
class T_Conformational_ensemble_comparison_traits
{

public:

  typedef SBL::Models::T_Sample_as_point_d<typename Kernel::FT>         Conformation;

  typedef SBL::CSB::T_Least_RMSD_cartesian_with_chirality<Conformation> Distance;

};//end class T_Conformational_ensemble_comparison_traits


#endif

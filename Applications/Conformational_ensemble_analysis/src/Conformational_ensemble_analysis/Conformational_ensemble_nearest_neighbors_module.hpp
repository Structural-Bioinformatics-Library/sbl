#ifndef _SBL_MODULES_CONFORMATIONAL_ENSEMBLE_NEAREST_NEIGHBORS_MODULE_HPP_
#define _SBL_MODULES_CONFORMATIONAL_ENSEMBLE_NEAREST_NEIGHBORS_MODULE_HPP_

#include <SBL/Modules/Nearest_neighbors_graph_builder_module.hpp>

#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>

#include <SBL/CADS/ANN_meta.hpp>

#include <SBL/CSB/Least_RMSD_cartesian.hpp>

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template<class ModuleInput, class ModuleTraits>
    class T_Conformational_ensemble_nearest_neighbors_module;

    template<class ModuleInput, class ModuleTraits>
    class T_Conformational_ensemble_nearest_neighbors_module: public SBL::Modules::Module_base
    {

    public:

      // First, define required types
      typedef SBL::Modules::Module_base                              Base;

      typedef typename ModuleTraits::Conformation                    Conformation;

    private:

      struct NNG_builder_traits;

      typedef SBL::Modules::T_Nearest_neighbors_graph_builder_module
      <ModuleInput, NNG_builder_traits>                              NNG_builder_module;

      typedef SBL::CSB::T_Least_RMSD_cartesian<Conformation>         Distance_base;
  
    private:

      NNG_builder_module              m_nng_builder_module;

    public:

      // Third, re-implement the required functions, which are virtual in the base class

      inline T_Conformational_ensemble_nearest_neighbors_module(void);

      inline const boost::program_options::options_description* get_options(void)const;

      inline boost::program_options::options_description* get_options(void);

      inline std::string get_output_prefix(void)const;

      inline bool check_options(std::string& message)const;

      //Reimplement the run method of the base class: the input argument has to be cast to the input type of this module.
      inline void run(SBL::Modules::Module_input& input, bool verbose, std::ostream& out);

      //Reimplement the statistics method of the base class
      inline void statistics(std::ostream& out);

      //Reimplement the statistics method of the base class
      inline void report(const std::string& prefix);

    public:

      inline typename NNG_builder_traits::Nearest_neighbors_graph& get_nearest_neighbors_graph(void);


    };//end T_Conformational_ensemble_nearest_neighbors_module

    //Implementation

    template <class ModuleInput, class ModuleTraits>
    struct T_Conformational_ensemble_nearest_neighbors_module<ModuleInput, ModuleTraits>::
      NNG_builder_traits
    {
      typedef boost::property<boost::edge_weight_t, typename Conformation::Kernel::FT>      Edge_property;

      typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, 
				    Conformation, Edge_property>                            Nearest_neighbors_graph;

      struct Nearest_neighbors_distance
      {
	typedef typename Conformation::Kernel::FT FT;
	typedef Conformation                      Point;
	inline FT operator()(const Conformation& p, const Conformation& q)const
	{
	  return Distance_base()(p, q);
	}
      };//end struct Nearest_neighbors_distance

      template <class DistanceType>
      struct Nearest_neighbors_query : public SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >
      {
	inline Nearest_neighbors_query(DistanceType& dist) : SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >(dist){}
      };//end struct Nearest_neighbors_query 


    }; //end struct NNG_builder_traits

    template <class ModuleInput, class ModuleTraits>
    T_Conformational_ensemble_nearest_neighbors_module<ModuleInput, ModuleTraits>::
    T_Conformational_ensemble_nearest_neighbors_module(void) 
      : Base(),
	m_nng_builder_module()
    {
    }

    template <class ModuleInput, class ModuleTraits>
    const boost::program_options::options_description*
    T_Conformational_ensemble_nearest_neighbors_module<ModuleInput, ModuleTraits>::
    get_options(void)const
    {
      return this->m_nng_builder_module.get_options();
    }

    template <class ModuleInput, class ModuleTraits>
    boost::program_options::options_description*
    T_Conformational_ensemble_nearest_neighbors_module<ModuleInput, ModuleTraits>::
    get_options(void)
    {
      return this->m_nng_builder_module.get_options();
    }

    template <class ModuleInput, class ModuleTraits>
    std::string
    T_Conformational_ensemble_nearest_neighbors_module<ModuleInput, ModuleTraits>::
    get_output_prefix(void)const
    {
      return this->m_nng_builder_module.get_output_prefix();
    }

    template <class ModuleInput, class ModuleTraits>
    bool
    T_Conformational_ensemble_nearest_neighbors_module<ModuleInput, ModuleTraits>::
    check_options(std::string& message)const
    {
      return this->m_nng_builder_module.check_options(message);
    }

    template <class ModuleInput, class ModuleTraits>
    void
    T_Conformational_ensemble_nearest_neighbors_module<ModuleInput, ModuleTraits>::
    run(SBL::Modules::Module_input& input, bool verbose, std::ostream& out)
    {
      this->m_nng_builder_module.run(input, verbose, out);      
    }

    template <class ModuleInput, class ModuleTraits>
    void
    T_Conformational_ensemble_nearest_neighbors_module<ModuleInput, ModuleTraits>::
    statistics(std::ostream& out)
    {
      this->m_nng_builder_module.statistics(out);
    }

    template <class ModuleInput, class ModuleTraits>
    void
    T_Conformational_ensemble_nearest_neighbors_module<ModuleInput, ModuleTraits>::
    report(const std::string& prefix)
    {
      this->m_nng_builder_module.report(prefix);
    }
    template <class ModuleInput, class ModuleTraits>
    typename T_Conformational_ensemble_nearest_neighbors_module<ModuleInput, ModuleTraits>::
    NNG_builder_traits::Nearest_neighbors_graph&
    T_Conformational_ensemble_nearest_neighbors_module<ModuleInput, ModuleTraits>::
    get_nearest_neighbors_graph(void)
    {
      return this->m_nng_builder_module.get_nearest_neighbors_graph();
    }

  }//end namespace Modules

}//end namespace SBL

#endif

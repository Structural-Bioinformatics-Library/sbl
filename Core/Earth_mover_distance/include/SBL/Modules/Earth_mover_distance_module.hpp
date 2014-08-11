#ifndef _EARTH_MOVER_DISTANCE_MODULE_HPP_
#define _EARTH_MOVER_DISTANCE_MODULE_HPP_

/**
   \file Earth_mover_distance_module.hpp

   \brief Application's module instantiating the eartyh mover distance algorithm.

   \author Tom Dreyfus
 */

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _SBL_CADS_EARTH_MOVER_DISTANCE_HPP_
#include <SBL/CADS/Earth_mover_distance.hpp>
#endif

#ifndef _SBL_CADS_EARTH_MOVER_DISTANCE_TRANSPORTATION_PLAN_HPP_
#include <SBL/CADS/Earth_mover_distance_transportation_plan.hpp>
#endif

#ifndef _SBL_CADS_EARTH_MOVER_DISTANCE_CONNECTIVITY_CONSTRAINTS_CHECKER_HPP_
#include <SBL/CADS/Earth_mover_distance_connectivity_constraints_checker.hpp>
#endif

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _BOOST_PROGRESS_HPP_
#define _BOOST_PROGRESS_HPP_
#include <boost/progress.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_LIST_HPP_
#define _BOOST_SERIALIZATION_LIST_HPP_
#include <boost/serialization/list.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleInput, class ModuleTraits> class T_Earth_mover_distance_module;

    /**
       \addPackageComponent{Earth_mover_distance, T_Earth_mover_distance_module,
       AApplication's module instantiating the eartyh mover distance algorithm.,

       \tparam ModuleTraits Traits class for the module (see \refUserManual{Earth_mover_distance} user's manual).

       \tparam ModuleInput ...
       }
    */
    template <class ModuleInput, class ModuleTraits>
    class T_Earth_mover_distance_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Earth_mover_distance_module<ModuleInput, ModuleTraits>            Self;

      typedef SBL::Modules::Module_base                                           Base;

      //! \name Traits Requirements
      //! @{

    public:

      typedef typename ModuleTraits::EMD_graph                                                      EMD_graph;

      typedef typename ModuleTraits::EMD_distance_base                                              EMD_distance_base;

      typedef typename ModuleTraits::EMD_vertex_info_accessor                                       EMD_vertex_info_accessor;
    
      //! @}
      //! \name Internal Types
      //! @{

    private:

      struct Distance_on_Point_dD_for_graph;
      
      typedef boost::graph_traits<EMD_graph>                                                        EMD_graph_traits;

      //! @}
      //! \name Output Types
      //! @{

    public:

      typedef T_Earth_mover_distance<EMD_vertex_info_accessor, Distance_on_Point_dD_for_graph>      EMD_engine;
      
      typedef T_Transportation_plan<EMD_vertex_info_accessor, Distance_on_Point_dD_for_graph>       Transportation_plan;

      typedef T_Earth_mover_distance_with_connectivity_constraints_checker<EMD_graph,
									   Transportation_plan>     Earth_mover_distance_checker;

      //! \name Attributes
      //! @{

    private:

      //! Output diagram
      EMD_engine*                                  m_emd_engine;

      EMD_vertex_info_accessor*                    m_info_source;

      EMD_vertex_info_accessor*                    m_info_target;

      //! @}
      //! \name Constructors
      //! @{
    
    public:
  
      //! Constructs the module.
      inline T_Earth_mover_distance_module(void);
  
      //! Constructs the module.
      inline T_Earth_mover_distance_module(const Self& other);

      //! \cond INTERNAL_PUBLIC_METHODS \brief Destructs the alpha-complex.
      inline ~T_Earth_mover_distance_module(void);
      //! \endcond

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      //! Const access to the diagram.
      inline const EMD_engine& get_emd_engine(void)const;

      //! Access to the diagram.
      inline EMD_engine& get_emd_engine(void);

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      inline std::string get_output_prefix(void)const;

      //! Report high-level statistics on the built alpha-complex.
      inline void statistics(std::ostream& out);

      //! Report the alpha-complex in an output file.
      inline void report(const std::string& prefix);

      inline void run(Module_input& input, bool verbose, std::ostream& out);

      //! @}

    };//end class T_Earth_mover_distance_module
  
    //Implementation


    template <class ModuleInput, class ModuleTraits>
    struct T_Earth_mover_distance_module<ModuleInput, ModuleTraits>::Distance_on_Point_dD_for_graph
    {
  
      typedef double                                                   FT;

      typedef FT                                                       Distance_number_type;

      typedef typename EMD_graph_traits::vertex_descriptor             Point;
  
      EMD_graph& m_g_one;

      EMD_graph& m_g_two;
  
      inline Distance_on_Point_dD_for_graph(EMD_graph& g_one, EMD_graph& g_two) 
	: m_g_one(g_one), 
	  m_g_two(g_two)
      {
      }
  
      inline FT operator()(Point v_one, Point v_two)
      {
	return EMD_distance_base()(this->m_g_one[v_one], this->m_g_one[v_two]);
      }
    };

    template <class ModuleInput, class ModuleTraits>
    T_Earth_mover_distance_module<ModuleInput, ModuleTraits>::
    T_Earth_mover_distance_module(void)
      : Base("Earth Mover Distance"),
	m_emd_engine(NULL),
	m_info_source(NULL),
	m_info_target(NULL)
    {
      //Base::get_options()->add_options()
      // 	("superlevelset-mode", boost::program_options::value<bool>(&this->m_superlevelset_mode)->default_value(false)->implicit_value(true),"Reverse the order of weights over the edges.")
      // 	("mst-filter", boost::program_options::value<bool>(&this->m_mst_filter)->default_value(false)->implicit_value(true),"Filter edges by keeping only the ones remaining in the MST of input edges.")
      // 	("persistence", boost::program_options::value<FT>(&this->m_persistence_threshold),"Filter persistences less than input value.");
    }

    template <class ModuleInput, class ModuleTraits>
    T_Earth_mover_distance_module<ModuleInput, ModuleTraits>::
    T_Earth_mover_distance_module(const Self& other)
      : Base(),
	m_emd_engine(NULL),
	m_info_source(NULL),
	m_info_target(NULL)
    {
    }
  
    //! \cond INTERNAL_PUBLIC_METHODS
    template <class ModuleInput, class ModuleTraits>
    T_Earth_mover_distance_module<ModuleInput, ModuleTraits>::
    ~T_Earth_mover_distance_module(void)
    {
      if(this->m_emd_engine != NULL)
	delete this->m_emd_engine;
      this->m_emd_engine = NULL;

      if(this->m_info_source != NULL)
	delete this->m_info_source;
      this->m_info_source = NULL;

      if(this->m_info_target != NULL)
	delete this->m_info_target;
      this->m_info_target = NULL;
    }
    //! \endcond

    template <class ModuleInput, class ModuleTraits>
    const typename T_Earth_mover_distance_module<ModuleInput, ModuleTraits>::EMD_engine&
    T_Earth_mover_distance_module<ModuleInput, ModuleTraits>::
    get_emd_engine(void)const
    {
      assert(this->m_emd_engine != NULL);
      return *this->m_emd_engine;
    }

    template <class ModuleInput, class ModuleTraits>
    typename T_Earth_mover_distance_module<ModuleInput, ModuleTraits>::EMD_engine&
    T_Earth_mover_distance_module<ModuleInput, ModuleTraits>::
    get_emd_engine(void)
    {
      assert(this->m_emd_engine != NULL);
      return *this->m_emd_engine;
    }

    template <class ModuleInput, class ModuleTraits>
    std::string
    T_Earth_mover_distance_module<ModuleInput, ModuleTraits>::
    get_output_prefix(void)const
    {
      std::string prefix = "";
      return prefix;
    }

    template <class ModuleInput, class ModuleTraits>
    void
    T_Earth_mover_distance_module<ModuleInput, ModuleTraits>::
    run(Module_input& input, bool verbose, std::ostream& out)
    {

      ModuleInput& input_spe = (ModuleInput&)input; 

      if(this->m_emd_engine != NULL)
	delete this->m_emd_engine;
      if(this->m_info_source != NULL)
	delete this->m_info_source;
      if(this->m_info_target != NULL)
	delete this->m_info_target;

      this->m_info_source = new EMD_vertex_info_accessor();
      this->m_info_source->init(&input_spe.get_source_graph());
      this->m_info_target = new EMD_vertex_info_accessor();
      this->m_info_target->init(&input_spe.get_target_graph());

      Distance_on_Point_dD_for_graph dist(input_spe.get_source_graph(), input_spe.get_target_graph());
      this->m_emd_engine = new EMD_engine(*this->m_info_source, *this->m_info_target, dist);

      this->m_emd_engine->dump_LP_into_MPS_file("testing.txt", 0);
      this->m_emd_engine->process_with_lp_solve("testing.txt");

      Transportation_plan& tplan = this->m_emd_engine->get_transportation_plan();
      Earth_mover_distance_checker checker(input_spe.get_source_graph(), input_spe.get_target_graph(), tplan);
    }

    template <class ModuleInput, class ModuleTraits>
    void
    T_Earth_mover_distance_module<ModuleInput, ModuleTraits>::
    statistics(std::ostream& out)
    {
      if(this->m_emd_engine == NULL)
	return;

      this->m_emd_engine->dump_transportation_plan();

    }

    template <class ModuleInput, class ModuleTraits>
    void
    T_Earth_mover_distance_module<ModuleInput, ModuleTraits>::
    report(const std::string& prefix)
    {
      if(this->m_emd_engine == NULL)
	return;

      std::ofstream out((prefix + "_emd_engine.xml").c_str());
      boost::archive::xml_oarchive* poa = new boost::archive::xml_oarchive(out);
      *poa << boost::serialization::make_nvp("engine", *this->m_emd_engine);
      delete poa;
    }

  }//end namespace Modules

}//end namespace SBL

#endif

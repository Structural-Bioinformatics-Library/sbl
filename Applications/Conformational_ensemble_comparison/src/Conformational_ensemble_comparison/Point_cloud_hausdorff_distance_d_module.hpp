#ifndef _SBL_MODULES_POINT_CLOUD_HAUSDORFF_DISTANCE_D_MODULE_HPP_
#define _SBL_MODULES_POINT_CLOUD_HAUSDORFF_DISTANCE_D_MODULE_HPP_


#include <SBL/Modules/Module_base.hpp>

namespace SBL
{
  namespace Modules
  {

    //List of classes
    template<class ModuleInput, class ModuleTraits>
    class T_Point_cloud_hausdorff_distance_d_module;

    template<class ModuleInput, class ModuleTraits>
    class T_Point_cloud_hausdorff_distance_d_module: public SBL::Modules::Module_base
    {

    public:

      typedef SBL::Modules::Module_base                                                Base;

      typedef typename ModuleTraits::Conformation Conformation;

      typedef typename ModuleTraits::Distance     Distance;

    private:

      typedef typename Distance::FT               FT;
      
      //Attributes

    private:
  
      bool                       m_one_sided;
  
      std::vector<FT>            m_distances_from_source;

      std::vector<FT>            m_distances_from_target;

    public:

      inline T_Point_cloud_hausdorff_distance_d_module(void);

      inline ~T_Point_cloud_hausdorff_distance_d_module(void);

      inline std::string get_output_prefix(void)const;

      //Reimplement the run method of the base class: the input argument has to be cast to the input type of this module.
      inline void run(SBL::Modules::Module_input& input, bool verbose, std::ostream& out);

      //Reimplement the statistics method of the base class
      inline void statistics(std::ostream& out);

    private:

    template<class InputIterator1, class InputIterator2>
    inline void compute_Hausdorff(InputIterator1 begin_1, InputIterator1 end_1,
				  InputIterator2 begin_2, InputIterator2 end_2,
				  bool is_first_side);

    };//end T_Point_cloud_hausdorff_distance_d_module

    //Implementation

    template<class ModuleInput, class ModuleTraits>
    T_Point_cloud_hausdorff_distance_d_module<ModuleInput, ModuleTraits>::
    T_Point_cloud_hausdorff_distance_d_module(void)  
      : Base("Hausdorff Distance for Point Clouds"),
	m_one_sided(false)
    {
      Base::get_options()->add_options()
	("one-sided-hausdorff", boost::program_options::value<bool>(&this->m_one_sided), "Compute only the one sided Hausdorff Distance");
    }
  
    template<class ModuleInput, class ModuleTraits>
    T_Point_cloud_hausdorff_distance_d_module<ModuleInput, ModuleTraits>::
    ~T_Point_cloud_hausdorff_distance_d_module(void)
    {
    }
    
    template<class ModuleInput, class ModuleTraits>
    std::string
    T_Point_cloud_hausdorff_distance_d_module<ModuleInput, ModuleTraits>::
    get_output_prefix(void)const
    {
      if(this->m_one_sided)
	return "_one_sided_hausdorff_";
      else
	return "";
    }    
  
    template<class ModuleInput, class ModuleTraits>
    void
    T_Point_cloud_hausdorff_distance_d_module<ModuleInput, ModuleTraits>::
    run(SBL::Modules::Module_input& input, bool verbose, std::ostream& out)
    {
      ModuleInput& input_spe = (ModuleInput&)input;
    
      this->m_distances_from_source.clear();
      if(this->m_one_sided)
	this->m_distances_from_target.clear();
      
      this->compute_Hausdorff(input_spe.source_begin(), input_spe.source_end(), input_spe.target_begin(), input_spe.target_end(), true);
      
      if(!this->m_one_sided)
	this->compute_Hausdorff(input_spe.target_begin(), input_spe.target_end(), input_spe.source_begin(), input_spe.source_end(), false);
    }
  
    template<class ModuleInput, class ModuleTraits>
    void
    T_Point_cloud_hausdorff_distance_d_module<ModuleInput, ModuleTraits>::
    statistics(std::ostream& out)
    {
      out << "Haudorff Distance statistics..." << std::endl;

      out << "-- min / median / max: " << this->m_distances_from_source.front()
	  << " " << this->m_distances_from_source[this->m_distances_from_source.size()/2]
	  << " " << this->m_distances_from_source.back() << std::endl;
      out << "-- one sided Hausdorff distance: " << this->m_distances_from_source.back() << std::endl;

      if(!this->m_one_sided)
	{
	  out << "-- Other side: min / median / max: " << this->m_distances_from_target.front()
	      << " " << this->m_distances_from_target[this->m_distances_from_target.size()/2]
	      << " " << this->m_distances_from_target.back() << std::endl;
	  out << "-- Other side one sided Hausdorff distance: " << this->m_distances_from_target.back() << std::endl;
	  out << "-- Hausdorff distance: " << std::min(this->m_distances_from_source.back(),
						       this->m_distances_from_target.back()) << std::endl;  
	}
	
    }
  
    template<class ModuleInput, class ModuleTraits>
    template<class InputIterator1, class InputIterator2>
    void
    T_Point_cloud_hausdorff_distance_d_module<ModuleInput, ModuleTraits>::
    compute_Hausdorff(InputIterator1 begin_1, InputIterator1 end_1,
		      InputIterator2 begin_2, InputIterator2 end_2,
		      bool is_first_side)
    {
      for(InputIterator1 it1 = begin_1; it1 != end_1; it1++)
	{
	  FT min = 0;
	  for(InputIterator2 it2 = begin_2; it2 != end_2; it2++)
	    {
	      FT dist = Distance()(*it1, *it2);
	      if(it2 == begin_2 || min > dist)
		min = dist;
	    }
	  if(is_first_side)
	    this->m_distances_from_source.push_back(min);
	  else
	    this->m_distances_from_target.push_back(min);
	}
      
      if(is_first_side)
	std::sort(this->m_distances_from_source.begin(),
		  this->m_distances_from_source.end());
      else
	std::sort(this->m_distances_from_target.begin(),
		  this->m_distances_from_target.end());
    }

    
  }//end namespace Modules
  
}//end namespace SBL


#endif

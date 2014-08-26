#ifndef _SPACE_FILLING_MODEL_INNER_APPROXIMATION_MODULE_HPP_
#define _SPACE_FILLING_MODEL_INNER_APPROXIMATION_MODULE_HPP_

/**
   \file Space_filling_model_inner_approximation_module.hpp

   \brief Module for running the construction of the atom shelling trees of the binding patches of two partners forming a complex.

   \author Tom Dreyfus

*/


#define VERSION "0.1047-3.6-Ic-107"

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

//Forest Edit Distance

#ifndef _SBL_CADS_ORDERED_FOREST_EDIT_DISTANCE_HPP_
#include <SBL/CADS/Ordered_forest_edit_distance.hpp>
#endif

//Geometric Cost

#ifndef _SBL_CADS_PRODUCT_GRAPH_TRAITS_HPP_
#include <SBL/CADS/Product_graph_traits.hpp>
#endif

#ifndef _SBL_CADS_PRODUCT_GRAPH_BUILDER_HPP_
#include <SBL/CADS/Product_graph_builder.hpp>
#endif

#ifndef _SBL_CADS_MAXIMAL_CLIQUE_FINDER_HPP_
#include <SBL/CADS/Maximal_clique_finder.hpp>
#endif

//Output

#ifndef _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#include <boost/archive/xml_iarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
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
    template <class Traits> 
    class T_Space_filling_model_inner_approximation_module;


    /**
       \addPackageComponent{Space_filling_model_inner_approximation, T_Space_filling_model_inner_approximation_module,
       Module for running the construction of the atom shelling trees of the binding patches of two input partners,

       } 
    */
    template <class Traits>
    class T_Space_filling_model_inner_approximation_module : public SBL::Modules::Module_base
    {

    public:

      typedef SBL::Modules::T_Space_filling_model_inner_approximation_module<Traits>      Self;

      typedef SBL::Modules::Module_base                                                           Base;

    private:
  
      //Attributes

    private:

      //! Tag checking that the number of connected components in the inner cover has to be at most the one in the input domain.
      bool              m_cc_enforced;

      //! When selected, number of balls to be selected in the inner cover.
      int               m_n_selection;

      //! For the constrained version, set the number of balls to be selected in the inner cover of the constraints.
      int               m_constrained_n_selection;

      //! When selected, ratio of the number of balls to be selected in the inner cover, w.r.t the number of input balls.
      double            m_s_ratio;

      //! When selected, ratio of the volume of the inner cover to reach until we stop to select the balls, w.r.t the volume of the input domain.
      double            m_ratio;

      //Constructors

    public:

      inline T_Space_filling_model_inner_approximation_module(void);

      inline T_Space_filling_model_inner_approximation_module(const Self& other);

      //Accessors

    public:

      //Other methods

    private:

      inline void print_statistics_during_run(std::ostream& out);

      //Requirements

    public:

      inline void run(bool verbose, std::ostream& out);

      inline bool is_runnable(void)const;

      inline void statistics(std::ostream& out);

      inline Self* clone(void)const;

      inline bool check_options(std::string& message)const;

      inline void report(const std::string& prefix);

    };//end struct T_Space_filling_model_inner_approximation_module

    //Implementation

    template<class Traits>
    T_Space_filling_model_inner_approximation_module<Traits>::
    T_Space_filling_model_inner_approximation_module(void)
      : Base("Inner Selection"),
	m_cc_enforced(false),
	m_n_selection(-1),
	m_constrained_n_selection(-1),
	m_s_ratio(-1),
	m_ratio(-1),
    {
      Base::get_options()->add_options()
	("n-inner-balls",boost::program_options::value<int>(&this->m_n_selection),"Select balls for inner selection until the input number of balls are selected")
	("r-inner-balls",boost::program_options::value<double>(&this->m_s_ratio),"Select balls for inner selection until the input ratio of number of balls is reached")
	("v-inner-balls",boost::program_options::value<double>(&this->m_ratio),"Select balls for inner selection until the input ratio of volumes is reached")
	("cc-inner-balls",boost::program_options::value<bool>(&this->m_cc_enforced)->default_value(false)->implicit_value(true),"Enforce the maximal number of connected components of the inner selection to be identical to the input domain")
	("constraint-n-inner-balls",boost::program_options::value<int>(&this->m_constrained_n_selection),"Select balls for inner selection until the input number of balls are selected for the constraints");
    }

    template<class Traits>
    T_Space_filling_model_inner_approximation_module<Traits>::
    T_Space_filling_model_inner_approximation_module(const Self& other)
      : Base(),
	m_cc_enforced(other.m_cc_enforced),
	m_n_selection(other.m_n_selection),
	m_constrained_n_selection(other.m_constrained_n_selection),
	m_s_ratio(other.m_s_ratio),
	m_ratio(other.m_ratio),
    {
    }

    template<class Traits>
    void
    T_Space_filling_model_inner_approximation_module<Traits>::
    print_statistics_during_run(std::ostream& out)
    {

      out << "-- particles, arrangements, selection ratio, volume ratio, ccs: " 
	  << this->m_file_loader.get_ith_data(i).size()
	  << ", " << this->m_greedy_selection->size_of_selection()
	  << "/" << (this->m_greedy_selection->size_of_selection() +
		     this->m_greedy_selection->number_of_remaining_arrangements())
	  << ", " << 
	(double)this->m_greedy_selection->size_of_selection() / 
	(double)this->m_file_loader.get_ith_data(i).size() 
	  <<  ", " << (CGAL::to_double(this->m_greedy_selection->weight_of_selection()) /
		       CGAL::to_double(this->m_volume->volume()))
	  << ", " << this->m_greedy_selection->number_of_connected_components_in_selection() 
	  << std::endl;
    }

    template<class Traits>
    void
    T_Space_filling_model_inner_approximation_module<Traits>::
    run(bool verbose, std::ostream& out)
    {
      Medial_axis_builder builder;
      this->m_medial_axis = new Medial_axis(*this->m_boundary);
      builder(*this->m_medial_axis);


      this->m_greedy_selection = new Greedy_selection(this->m_medial_axis->vertices_begin(), this->m_medial_axis->vertices_end());
     
      if(this->m_constrained_n_selection > 0)
	for(unsigned j = 0; j < this->m_constrained_n_selection &&
	      (*this->m_greedy_selection).number_of_remaining_arrangements() > 0; j++)
	  {
	    this->m_selection.push_back((*this->m_greedy_selection)());
	    if(verbose)
	      this->print_statistics_during_run(out);
	  }
      else if(this->m_n_selection > 0)
	for(unsigned j = 0; j < this->m_n_selection &&
	      (*this->m_greedy_selection).number_of_remaining_arrangements() > 0; j++)
	  {
	    this->m_selection.push_back((*this->m_greedy_selection)());
	    if(verbose)
	      this->print_statistics_during_run(out);
	  }

      else if(this->m_ratio > 0)
	while((*this->m_greedy_selection).weight_of_selection() / this->m_volume->volume() < this->m_ratio)
	  {
	    this->m_selection.push_back((*this->m_greedy_selection)());
	    this->print_statistics_during_run(out);
	  }

      else if(this->m_s_ratio > 0)
	while((double)(*this->m_greedy_selection).size_of_selection() / 
	      (double)(this->m_file_loader.get_ith_data(i).size()) < this->m_s_ratio)
	  {
	    this->m_selection.push_back((*this->m_greedy_selection)());
	    this->print_statistics_during_run(out);
	  }
      
      else 
	while((*this->m_greedy_selection).number_of_remaining_arrangements() > 0)
	  {
	    this->m_selection.push_back((*this->m_greedy_selection)());
	    this->print_statistics_during_run(out);
	  }

      if(this->m_cc_enforced)
	{
	  boost::tuple<unsigned, unsigned, unsigned> Betti = Get_Betti_numbers()(*this->m_alpha_complex);	
	  while((*this->m_greedy_selection).number_of_connected_components_in_selection() > Betti.get<0>())
	    {
	      (*this->m_greedy_selection).decrease_number_of_connected_components(std::back_inserter(this->m_selection));
	      this->print_statistics_during_run(out);
	    }
	}
      
    }

    template<class Traits>
    bool
    T_Space_filling_model_inner_approximation_module<Traits>::
    is_runnable(void)const
    {
    }

    template<class Traits>
    void
    T_Space_filling_model_inner_approximation_module<Traits>::
    statistics(std::ostream& out)
    {
      this->m_dapp.log() << "Computing statistics on the inner selection..."<< std::endl;
      unsigned n = 0;
      for(unsigned i = 0; i < this->m_file_loader.get_number_of_systems(); i++)
	n += this->m_greedy_selection[i]->size_of_selection();
      this->m_dapp.log() << "-- Total size of selection: "  << n << std::endl;
    }

    template<class Traits>
    T_Space_filling_model_inner_approximation_module<Traits>*
    T_Space_filling_model_inner_approximation_module<Traits>::
    clone(void)const
    {
      return new Self(*this);
    }

    template<class Traits>
    bool
    T_Space_filling_model_inner_approximation_module<Traits>::
    check_options(std::string& message)const
    {
    }

    template<class Traits>
    void
    T_Space_filling_model_inner_approximation_module<Traits>::
    report(const std::string& prefix)
    {
      std::string f_name = this->m_dapp.get_output_prefix() + "_covers.vmd";
      std::ofstream out(f_name.c_str());

      Space_filling_model_coarse_graining_writer_vmd::prepare_vmd_input_balls(out);
      Space_filling_model_coarse_graining_writer_vmd::prepare_vmd_simplif_balls(out);
      for(unsigned i = 0; i < this->m_file_loader.get_number_of_systems(); i++)
	this->write_VMD_file(i, out);
      std::vector<typename SpaceFillingModelCoarseGrainingTraits::Input_kernel::Sphere_3> input_spheres;
      for(typename SpaceFillingModelCoarseGrainingTraits::Alpha_complex::Finite_vertices_iterator
	    it = this->m_alpha_complex[i]->finite_vertices_begin();
	  it != this->m_alpha_complex[i]->finite_vertices_end(); it++)
	input_spheres.push_back(typename SpaceFillingModelCoarseGrainingTraits::Alpha_complex::Geom_traits::Sphere_3
				(it->point().point(),
				 it->point().weight()));
      Space_filling_model_coarse_graining_writer_vmd::dump_input_balls(input_spheres.begin(),
								       input_spheres.end(),
								       out, i);

      std::vector<typename SpaceFillingModelCoarseGrainingTraits::Input_kernel::Sphere_3> inner_cover;
      for(unsigned j = 0; j < this->m_selection[i].size(); j++)
	inner_cover.push_back
	  (typename SpaceFillingModelCoarseGrainingTraits::Input_kernel::Sphere_3
	   (typename SpaceFillingModelCoarseGrainingTraits::Input_kernel::Point_3(this->m_selection[i][j]->get_maximal_sphere().center().x(),
										  this->m_selection[i][j]->get_maximal_sphere().center().y(),
										  this->m_selection[i][j]->get_maximal_sphere().center().z()),
	    this->m_selection[i][j]->get_maximal_sphere().squared_radius()));
      Space_filling_model_coarse_graining_writer_vmd::dump_simplif_balls(inner_cover.begin(),
									 inner_cover.end(),
									 out, i);

     
      Space_filling_model_coarse_graining_writer_vmd::dump_medial_axis(*this->m_medial_axis[i], out, i);
    }


  }

}


#endif

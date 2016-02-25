#ifndef _SHELLING_STATS_BY_LABEL_MODULE_HPP_
#define _SHELLING_STATS_BY_LABEL_MODULE_HPP_

/**
   \file Shelling_stats_by_label_module.hpp

   \brief Output the number of particles having a given shelling order for each label.

   \author Simon Marillet
 */

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#ifndef _STL_STRING_
#define _STL_STRING_
#include <string>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_MAP_HPP_
#include <boost/serialization/map.hpp>
#endif


#ifndef _BOOST_SERIALIZATION_VECTOR_HPP_
#include <boost/serialization/vector.hpp>
#endif


namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits> class  T_Shelling_stats_by_label_module;
    /**
       \addModule{, T_Shelling_stats_by_label_module, Module computing
       and reporting the number of particles having a given shelling
       order for each label.,

       Requires the ball shelling forest of the interfaces.
       
       }
    */
    template <class ModuleTraits>
    class  T_Shelling_stats_by_label_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Shelling_stats_by_label_module<ModuleTraits> Self;

      typedef SBL::Modules::Module_base                               Base;

      //! @}
      //! \name Traits Requirements
      //! @{

    public:

      //! \copydoc SBL::GT::T_Union_of_balls_boundary_patch_shelling_3
      typedef typename ModuleTraits::Union_of_balls_boundary_patch_shelling_3 Union_of_balls_boundary_patch_shelling_3;

      //! \copydoc SBL::GT::T_Union_of_balls_boundary_patch_shelling_3::Ball_shelling_forest
      typedef typename Union_of_balls_boundary_patch_shelling_3::Ball_shelling_forest    Ball_shelling_forest;
      
      //! @}
      //! \name Attributes
      //! @{

    private:

      Ball_shelling_forest*                         m_ball_shelling_forest;


      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{


    public:

      //! Constructs the module with default parameters, and no input / output.
      inline T_Shelling_stats_by_label_module(void);


      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Shelling_stats_by_label_module(const Self& other);

      //! \endcond
      
      //! @}
      //! \name Input Accessors
      //! @{
    
    public:
      
      // reference to a pointer to the ball shelling forest
      inline Ball_shelling_forest*& get_ball_shelling_forest(void);
      
    public:
      //! \name Mandatory Requirements
      //! @{

      //! Runs the module following the input options.
      void run(unsigned verbose = 3, std::ostream& out = std::cout);

      //! Checks that al the input options were set
      bool is_runnable(void)const;

      //! Reports high-level statistics on the module.
      void statistics(std::ostream& out);

      //! Clones the object using the copy constructor.
      Self* clone(void)const;

      //! Returns the name of the package.
      std::string get_name(void)const;

      //! @}
      //! \name Optional Requirements
      //! @{
      
    public:

      inline void report(const std::string& prefix);

      //! @}

    };//end class Module_base
    
    // Implementation

    template <class ModuleTraits>
    T_Shelling_stats_by_label_module<ModuleTraits>::
    T_Shelling_stats_by_label_module(void):
      m_ball_shelling_forest(NULL)
    {}

    template <class ModuleTraits>
    T_Shelling_stats_by_label_module<ModuleTraits>::
    T_Shelling_stats_by_label_module(const Self& other):
      m_ball_shelling_forest(other.m_ball_shelling_forest)
    {}

    template <class ModuleTraits>
    typename T_Shelling_stats_by_label_module<ModuleTraits>::Ball_shelling_forest*& 
    T_Shelling_stats_by_label_module<ModuleTraits>::
    get_ball_shelling_forest(void)
    {
      return this->m_ball_shelling_forest; 
    }
    
    template <class ModuleTraits>
    void
    T_Shelling_stats_by_label_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {}

    template <class ModuleTraits>
    bool
    T_Shelling_stats_by_label_module<ModuleTraits>::
    is_runnable(void)const
    {
      // check that we have our initial data
      if (this->m_ball_shelling_forest == NULL)
	return false;
      
      // check that there is at least one shell in the data
      if(this->m_ball_shelling_forest->shells_begin() == this->m_ball_shelling_forest->shells_end())
	return false;
      
      // check that there is at least one cell per shell in the data
      for (typename Ball_shelling_forest::Shells_iterator it = this->m_ball_shelling_forest->shells_begin();
	   it != this->m_ball_shelling_forest->shells_end(); ++it)
	{
	  if(this->m_ball_shelling_forest->cells_begin(*it) == this->m_ball_shelling_forest->cells_end(*it))
	    return false;
	}

      return true;
    }

    template <class ModuleTraits>
    T_Shelling_stats_by_label_module<ModuleTraits>*
    T_Shelling_stats_by_label_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }

    template <class ModuleTraits>
    void
    T_Shelling_stats_by_label_module<ModuleTraits>::
    statistics(std::ostream& out)
    {}

    template <class ModuleTraits>
    std::string
    T_Shelling_stats_by_label_module<ModuleTraits>::
    get_name(void)const
    {
      return ("SBL::Modules::T_Shelling_stats_by_label_module");
    }

    template <class ModuleTraits>
    void
    T_Shelling_stats_by_label_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      std::map<std::string, std::vector<unsigned int> > shelling_order_by_label;
  
      // #1 Report the number of particles per shelling order for each label.

      // for all shells
      for (typename Ball_shelling_forest::Shells_iterator it = this->m_ball_shelling_forest->shells_begin(); 
	   it != this->m_ball_shelling_forest->shells_end(); ++it)
	{
	  // for all cells (here balls i.e. particles) in the current shell
	  for (typename Ball_shelling_forest::Cells_of_shell_iterator jt = this->m_ball_shelling_forest->cells_begin(*it); 
	       jt != this->m_ball_shelling_forest->cells_end(*it); ++jt)
	    // if ((*(*jt))->is_partner())
	    if ((*(*jt))->get_particle().is_partner())
	      {
		// std::string str_label = ModuleTraits::Partner_labels_traits::to_string((*(*jt))->get_partner_label());
		std::string str_label = ModuleTraits::Partner_labels_traits::to_string((*(*jt))->get_particle().get_partner_label());
		unsigned int shelling_order = this->m_ball_shelling_forest->get_shelling_order_of_cell(*jt);
		// For a given label, a vector contains the number of
		// particles with shelling order corresponding to
		// the vector's index.
		while (shelling_order_by_label[str_label].size() <= shelling_order){
		  shelling_order_by_label[str_label].push_back(0);
		}
		shelling_order_by_label[str_label][shelling_order] += 1;
	      }
	}
      // output
      std::stringstream fss;
      fss << prefix << "_shelling_order_by_label.xml";
      std::ofstream ofs(fss.str().c_str());
      assert(ofs.good());
      // scope to close the archive before the file handle
      {
	boost::archive::xml_oarchive oa(ofs);
	oa << boost::serialization::make_nvp("shelling_order_by_label", shelling_order_by_label);
      }
      ofs.close();
    }

  }//end namespace Modules

}//end namespace SBL

#endif

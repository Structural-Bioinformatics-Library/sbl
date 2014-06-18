#ifndef _MOLECULAR_INTERFACE_BUILDER_MODULE_HPP_
#define _MOLECULAR_INTERFACE_BUILDER_MODULE_HPP_

/**
   \file Molecular_interface_builder_module.hpp

   \brief Application's module for building the molecular interfaces defined the labels over a molecular structure.

   \author Tom Dreyfus
 */

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_INTERFACE_BUILDER_HPP_
#include <SBL/CSB/Molecular_interface_builder.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class MolecularInterfaceBuilderModuleTraits> 
    class T_Molecular_interface_builder_module;

    /**
       \addPackageComponent{Molecular_interface_builder, T_Molecular_interface_builder_module,
       Application's module for building the alpha-complex of a molecular model.,

       Builds the alpha-complex of the input 3D balls.

       When using \vorlumeET, the \eql{\alpha}-complex of these
       spheres is computed, as described in the CGAL
       documentation. When using \vorlumeEP, the class
       SBL::CSB::T_Molecular_interface_builder<\refPackage{ParticleTraits}>
       is used instead, allowing to represent each particle without a
       vertex of the \eql{\alpha}-complex. The
       \refPackage{ParticleTraits} concept defines the base data
       structure for representing a particle.

       \tparam MolecularInterfaceBuilderModuleTraits Traits class for the module (see \refUserManual{Molecular_interface_builder} user's manual).

       }
    */
    template <class MolecularInterfaceBuilderModuleTraits>
    class T_Molecular_interface_builder_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits> Self;

      typedef SBL::Modules::Module_base                                               Base;

      struct Molecular_interface_builder_input;

      typedef Molecular_interface_builder_input Module_input;

      //! @}
      //! \name Traits Requirements
      //! @{

    public:

      //! Model of the alpha-complex of a molecular model.
      typedef typename MolecularInterfaceBuilderModuleTraits::Particle_traits             Particle_traits;

      typedef typename MolecularInterfaceBuilderModuleTraits::Molecular_model_classifier  Molecular_model_classifier;

      //! @}
      //! \name Internal Types
      //! @{

    public:

      typedef SBL::CSB::T_Molecular_interface_builder<Particle_traits, Molecular_model_classifier> Molecular_interface_builder;

      typedef typename Molecular_interface_builder::Molecular_structure_classifier                 Molecular_structure_classifier;

      typedef typename Molecular_interface_builder::Bicolor_interface                              Bicolor_interface;

      typedef typename Molecular_interface_builder::Mediated_interface                             Mediated_interface;

      typedef typename Molecular_interface_builder::Tricolor_interface                             Tricolor_interface;

    private:

      typedef typename Molecular_interface_builder::Molecular_structure_traits        Molecular_structure_traits;

      typedef typename Molecular_structure_traits::Partner_labels_forest              Partner_labels_forest;

      typedef typename Molecular_structure_traits::Partner_labels_traits              Partner_labels_traits;

      typedef typename Molecular_structure_traits::Mediator_labels_forest             Mediator_labels_forest;

      typedef typename Molecular_structure_traits::Mediator_labels_traits             Mediator_labels_traits;

      //! \name Attributes
      //! @{

    private:

      //! Output builder
      Molecular_interface_builder* m_interface_builder;

      Partner_labels_forest        m_partners_forest;

      Mediator_labels_forest       m_mediators_forest;

      //! @}
      //! \name Constructors
      //! @{
    
    public:
  
      //! Constructs the module.
      inline T_Molecular_interface_builder_module(void);
  
      //! Constructs the module.
      inline T_Molecular_interface_builder_module(const Self& other);

      //! \cond INTERNAL_PUBLIC_METHODS \brief Destructs the alpha-complex.
      inline ~T_Molecular_interface_builder_module(void);
      //! \endcond

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      //! Const access to the alpha-complex.
      inline const Molecular_interface_builder& get_interface_builder(void)const;

      //! Access to the alpha-complex.
      inline Molecular_interface_builder& get_interface_builder(void);

      //! @}
      //! \name Computing Statistics
      //! @{
    

    private:

      template <class Interface>
      inline void print_interface_particles_statistics(const Interface& interface, std::ostream& out);

      template <class Interface>
      inline void print_interface_area_statistics(const Interface& interface, std::ostream& out);

      template <class Interface>
      inline void print_interface_perimeter_statistics(const Interface& interface, std::ostream& out);

      template <class Interface>
      inline void print_interface_curvature_statistics(const Interface& interface, std::ostream& out);

      //! Print high level statistics on the input bicolor interface.
      inline void print_bicolor_interface_statistics(const Bicolor_interface& bi, std::ostream& out);
      
      //! Print high level statistics on the input mediated interface.
      inline void print_mediated_interface_statistics(const Mediated_interface& mi, std::ostream& out);
      
      //! Print high level statistics on the input tricolor interface.
      inline void print_tricolor_interface_statistics(const Tricolor_interface& ti, std::ostream& out);
      

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      inline std::string get_output_prefix(void)const;

      //! Report high-level statistics on the built alpha-complex.
      inline void statistics(std::ostream& out);

      //! Report the alpha-complex in an output file.
      inline void report(const std::string& prefix);

      inline void run(typename Base::Module_input& input, bool verbose, std::ostream& out);

      //! @}

    };//end class T_Molecular_interface_builder_module
  
    //Implementation

    template <class MolecularInterfaceBuilderModuleTraits>
    struct T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
      Molecular_interface_builder_input : public Base::Module_input
    {

      Molecular_structure_classifier* structure_classifier;

    public:

      inline Molecular_interface_builder_input(void)
	: structure_classifier(NULL)
      {
      }

      inline Molecular_interface_builder_input(const Molecular_interface_builder_input& other)
	: structure_classifier(other.structure_classifier)
      {
      }  

    };//end struct Molecular_interface_builder_input

    template <class MolecularInterfaceBuilderModuleTraits>
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    T_Molecular_interface_builder_module(void)
      : Base("Molecular Interface Builder"),
	m_interface_builder(NULL)
    {
      // this->get_options()->add_options()
      //  	("bsa-intervals",
      //  	 boost::program_options::value<bool>(&this->m_alpha)->default_value(0.), "alpha value for the alpha-complex");
    }

    template <class MolecularInterfaceBuilderModuleTraits>
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    T_Molecular_interface_builder_module(const Self& other)
      : Base(),
	m_interface_builder(NULL)
    {
    }
  
    //! \cond INTERNAL_PUBLIC_METHODS
    template <class MolecularInterfaceBuilderModuleTraits>
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    ~T_Molecular_interface_builder_module(void)
    {
      if(this->m_interface_builder != NULL) 
	delete this->m_interface_builder;
      this->m_interface_builder = NULL;
    }
    //! \endcond

    template <class MolecularInterfaceBuilderModuleTraits>
    const typename T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::Molecular_interface_builder&
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    get_interface_builder(void)const
    {
      assert(this->m_interface_builder != NULL);
      return *this->m_interface_builder;
    }

    template <class MolecularInterfaceBuilderModuleTraits>
    typename T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::Molecular_interface_builder&
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    get_interface_builder(void)
    {
      assert(this->m_interface_builder != NULL);
      return *this->m_interface_builder;
    }
      
    template <class MolecularInterfaceBuilderModuleTraits>
    template <class Interface>
    void
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    print_interface_particles_statistics(const Interface& interface, std::ostream& out)const
    {
      out << "-- number of particles per connected component" << std::endl;
      out << "-- --";
      for(typename Interface::Connected_components_iterator
	    it = interface.connected_components_begin();
	  it !=  interface.connected_components_end(); it++)
	out << " " << it->get_number_of_particles(); 
      out << std::endl << "-- -- Total: " << interface.get_number_of_particles() << std::endl;
    }
      
    template <class MolecularInterfaceBuilderModuleTraits>
    template <class Interface>
    void
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    print_interface_area_statistics(const Interface& interface, std::ostream& out)const
    {
      T_Space_filling_model_interface_toolbox<SpaceFillingModelInterfaceTraits> toolbox;

      double total_area = 0;
      out << "-- number of contacts per connected component with interface area (in squared Angstrom): " << std::endl;
      out << "-- --";
      for(typename Interface::Connected_components_iterator
	    it = interface.connected_components_begin();
	  it !=  interface.connected_components_end(); it++)
	{
	  double area = toolbox.compute_area(*this->m_alpha_complex, it->contacts_begin(), 
					     it->contacts_end(), interface.get_first_partner());
	  total_area += area;
	  out << " (" << it->get_number_of_contacts()
	      << ", " << area << ")";
	}
      out << std::endl << "-- -- Total: (" << interface.get_number_of_contacts() 
	  << ", " << total_area << ")" << std::endl;
      
    }
      
    template <class MolecularInterfaceBuilderModuleTraits>
    template <class Interface>
    void
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    print_interface_area_statistics(const Interface& interface, Partner_label partner, Mediator_label mediator, std::ostream& out)const
    {
      T_Space_filling_model_interface_toolbox<SpaceFillingModelInterfaceTraits> toolbox;

      double total_area = 0;
      out << "-- number of contacts (" 
	  << Partner_label_traits::to_string(partner) 
	  << " side) per connected component with interface area (in squared Angstrom): " << std::endl;
      out << "-- --";
      for(typename Interface::Connected_components_iterator
	    it = interface.connected_components_begin();
	  it !=  interface.connected_components_end(); it++)
	if(it->get_number_of_contacts(partner, mediator) > 0) 
	  {
	    double area = toolbox.compute_area(*this->m_alpha_complex, it->contacts_begin(), 
					       it->contacts_end(), partner);
	    total_area += area;
	    out << " (" << it->get_number_of_contacts(partner, mediator)
		<< ", " << area
		<< ")";
	  }
      out << std::endl << "-- -- Total: (" 
	  << interface.get_number_of_contacts(partner, mediator)
	  << ", " << total_area << ")" << std::endl;      
    }
      
    template <class MolecularInterfaceBuilderModuleTraits>
    template <class Interface>
    void
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    print_interface_area_statistics(const Interface& interface, Mediator_label mediator, std::ostream& out)const
    {
      this->print_interface_area_statistics(interface, interface.get_first_partner(), mediator, out);
      this->print_interface_area_statistics(interface, interface.get_second_partner(), mediator, out);    
    }
      
    template <class MolecularInterfaceBuilderModuleTraits>
    template <class Interface>
    void
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    print_interface_perimeter_statistics(const Interface& interface, std::ostream& out)const
    {
      T_Space_filling_model_interface_toolbox<SpaceFillingModelInterfaceTraits> toolbox;


      double total_perimeter = 0;
      out << "-- size of frontier per connected component with perimeter (in Angstrom): " << std::endl;
      out << "-- --";
      for(typename Interface::Connected_components_iterator
	    it = interface.connected_components_begin(); it !=  interface.connected_components_end(); it++)
	{
	  double perimeter = toolbox.compute_perimeter(*this->m_alpha_complex, it->frontier_begin(), 
						       it->frontier_end());
	  total_perimeter += perimeter;
	  out << " (" << it->get_size_of_frontier()
	      << ", " << perimeter << ")";
	}
      out << std::endl << "-- -- Total: (" << interface.get_size_of_frontier()
	  << ", " << total_perimeter << ")" << std::endl;
    
    }
      
    template <class MolecularInterfaceBuilderModuleTraits>
    template <class Interface>
    void
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    print_interface_curvature_statistics(const Interface& interface, std::ostream& out)const
    {    
      T_Space_filling_model_interface_toolbox<SpaceFillingModelInterfaceTraits> toolbox;

      double mean_signed_curvatures_1 = 0;
      double mean_signed_curvatures_2 = 0;
      out << "-- mean signed curvature per connected component (both sides): " << std::endl;
      out << "-- -- ";
      for(typename SpaceFillingModelInterfaceTraits::Interface::Connected_components_iterator
	    it = interface.connected_components_begin(); it !=  interface.connected_components_end(); it++)
	{
	  double mean_signed_curvature_cc_1 = toolbox.compute_mean_signed_curvature(interface.get_first_partner(), 
										    (*it).not_frontier_begin(), (*it).not_frontier_end(), 
										    *this->m_alpha_complex);
	  double mean_signed_curvature_cc_2 = toolbox.compute_mean_signed_curvature(interface.get_second_partner(), 
										    (*it).not_frontier_begin(), (*it).not_frontier_end(), 
										    *this->m_alpha_complex);
	  mean_signed_curvatures_1 += mean_signed_curvature_cc_1;
	  mean_signed_curvatures_2 += mean_signed_curvature_cc_2;
	  out << " (" << mean_signed_curvature_cc_1 << ", " << mean_signed_curvature_cc_2 << ")";
	}
      out << std::endl << "-- -- Total: (" 
	  << mean_signed_curvatures_1 << ", " << mean_signed_curvatures_2 << ")" << std::endl;    
    }
      
    template <class MolecularInterfaceBuilderModuleTraits>
    void
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    print_bicolor_interface_statistics(const Bicolor_interface& bi, std::ostream& out)const
    {
      out  << std::endl << "Bicolor interface "
	   << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(bi.get_first_partner())
	   << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(bi.get_second_partner())
	   << " statistics:" << std::endl;
      out << "-- number of connected components: "
	  << bi.get_number_of_connected_components() << std::endl;
      
      this->print_interface_particles_statistics(bi, out);
      this->print_interface_area_statistics(bi, out);
      this->print_interface_perimeter_statistics(bi, out);
      this->print_interface_curvature_statistics(bi, out);
    

  }
      
    template <class MolecularInterfaceBuilderModuleTraits>
    void
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    print_mediated_interface_statistics(const Mediated_interface& ti, std::ostream& out)const
    {
      out  << std::endl << "Mediated interface "
	   << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(mi.get_first_partner())
	   << SpaceFillingModelInterfaceTraits::Mediator_label_traits::to_string(mi.get_mediator())
	   << "-"
	   << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(mi.get_second_partner())
	   << SpaceFillingModelInterfaceTraits::Mediator_label_traits::to_string(mi.get_mediator())
	   << " statistics:" << std::endl;
      out << "-- number of connected components: "
			 << mi.get_number_of_connected_components() << std::endl;

      mi.print_interface_particles_statistics(mi, out);
      mi.print_interface_area_statistics(mi, mi.get_mediator(), out);
	      
	  double total_perimeter = 0;
	  out << "-- size of frontier per connected component with perimeter (in Angstrom): " << std::endl;
	  out << "-- --";
	  for(typename SpaceFillingModelInterfaceTraits::Mediated_interface::Connected_components_iterator
		it = mi.connected_components_begin();
	      it !=  mi.connected_components_end(); it++)
	    {
	      double perimeter = toolbox.compute_perimeter(*this->m_alpha_complex, it->frontier_begin(), 
							   it->frontier_end());
	      total_perimeter += perimeter;
	      out << " (" << it->get_size_of_frontier()
				 << ", " << perimeter << ")";
	    }
	  out << std::endl << "-- -- Total: ("
			     << mi.get_size_of_frontier() 
			     << ", " << total_perimeter << ")" << std::endl;
	      
	  double mean_signed_curvatures_1 = 0;
	  double mean_signed_curvatures_2 = 0;
	  out << "-- mean signed curvature per connected component (both sides): " << std::endl;
	  out << "-- -- ";
	  for(typename SpaceFillingModelInterfaceTraits::Mediated_interface::Connected_components_iterator
		it = mi.connected_components_begin(); it !=  mi.connected_components_end(); it++)
	    {
	      double mean_signed_curvature_cc_1 = toolbox.compute_mean_signed_curvature(mi.get_first_partner(), 
											(*it).not_frontier_begin(), (*it).not_frontier_end(), 
											*this->m_alpha_complex);
	      double mean_signed_curvature_cc_2 = toolbox.compute_mean_signed_curvature(mi.get_second_partner(), 
											(*it).not_frontier_begin(), (*it).not_frontier_end(), 
											*this->m_alpha_complex);
	      mean_signed_curvatures_1 += mean_signed_curvature_cc_1;
	      mean_signed_curvatures_2 += mean_signed_curvature_cc_2;
	      out << " (" << mean_signed_curvature_cc_1 << ", " << mean_signed_curvature_cc_2 << ")";
	    }
	  out << std::endl << "-- -- Total: (" 
			     << mean_signed_curvatures_1 << ", " << mean_signed_curvatures_2 << ")" << std::endl;
	      
	  double mean_unsigned_curvatures_1 = 0;
	  double mean_unsigned_curvatures_2 = 0;
	  out << "-- mean unsigned curvature per connected component (both sides): " << std::endl;
	  out << "-- -- ";
	  for(typename SpaceFillingModelInterfaceTraits::Mediated_interface::Connected_components_iterator
		it = mi.connected_components_begin(); it !=  mi.connected_components_end(); it++)
	    {
	      double mean_unsigned_curvature_cc_1 = toolbox.compute_mean_unsigned_curvature(mi.get_first_partner(), 
											    (*it).not_frontier_begin(), (*it).not_frontier_end(), 
											    *this->m_alpha_complex);
	      double mean_unsigned_curvature_cc_2 = toolbox.compute_mean_unsigned_curvature(mi.get_second_partner(), 
											    (*it).not_frontier_begin(), (*it).not_frontier_end(), 
											    *this->m_alpha_complex);
	      mean_unsigned_curvatures_1 += mean_unsigned_curvature_cc_1;
	      mean_unsigned_curvatures_2 += mean_unsigned_curvature_cc_2;
	      out << " (" << mean_unsigned_curvature_cc_1 << ", " << mean_unsigned_curvature_cc_2 << ")";
	    }
	  out << std::endl << "-- -- Total: (" 
			     << mean_unsigned_curvatures_1 << ", " << mean_unsigned_curvatures_2 << ")" << std::endl;
	}
      else
	{
	  out  << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(mi.get_first_partner())
			      << SpaceFillingModelInterfaceTraits::Mediator_label_traits::to_string(mi.get_mediator())
			      << "-"
			      << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(mi.get_second_partner())
			      << SpaceFillingModelInterfaceTraits::Mediator_label_traits::to_string(mi.get_mediator()) 
			      << " #cc / #particles: ";
	  out << mi.get_number_of_connected_components() << " ";

	  this->print_interface_particles_statistics(mi);
	}

    }
      
    template <class MolecularInterfaceBuilderModuleTraits>
    void
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    print_tricolor_interface_statistics(const Tricolor_interface& ti, std::ostream& out)const
    {

    }

    template <class MolecularInterfaceBuilderModuleTraits>
    std::string
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    get_output_prefix(void)const
    {
      return "";
    }

    template <class MolecularInterfaceBuilderModuleTraits>
    void
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    run(typename Base::Module_input& input, bool verbose, std::ostream& out)
    {
      Module_input& input_spe = (Module_input&)input;
      assert(input_spe.structure_classifier != NULL);

      if(this->m_interface_builder != NULL)
	delete this->m_interface_builder;
      this->m_interface_builder = new Molecular_interface_builder(*input_spe.structure_classifier);
    }


    template <class MolecularInterfaceBuilderModuleTraits>
    void
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    statistics(std::ostream& out)
    {
      if(this->m_interface_builder == NULL)
	return;


    }

    template <class MolecularInterfaceBuilderModuleTraits>
    void
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    report(const std::string& prefix)
    {
      //nothing to report for the moment
      assert(false);
    }

  }//end namespace Modules

}//end namespace SBL

#endif

#ifndef _SBL_IO_MOLECULAR_INTERFACE_DATA_STRUCTURES_VMD_DRAW_HPP_
#define _SBL_IO_MOLECULAR_INTERFACE_DATA_STRUCTURES_VMD_DRAW_HPP_

/** \file Molecular_interface_data_structures_VMD_draw.hpp
   \brief Draw a molecular interface on VMD
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: IO\n

   <b>Dependency level</b>: 4\n

   <b>Dependency list</b>:

   \li SBL/GT/Weighted_alpha_complex_extension_3.hpp
 
   <b>External Dependency list</b> : 

   \li CGAL
*/

#ifndef _SBL_CSB_BICOLOR_INTERFACE_DATA_STRUCTURE_HPP_
#include <SBL/CSB/Bicolor_interface_data_structure.hpp>
#endif

#ifndef _SBL_CSB_MEDIATED_INTERFACE_DATA_STRUCTURE_HPP_
#include <SBL/CSB/Mediated_interface_data_structure.hpp>
#endif

#ifndef _SBL_CSB_TRICOLOR_INTERFACE_DATA_STRUCTURE_HPP_
#include <SBL/CSB/Tricolor_interface_data_structure.hpp>
#endif

namespace SBL
{

  namespace IO
  {


    template <class Drawer, class MolecularInterfaceDataStructure>
    struct VMD_draw<Drawer, SBL::CSB::T_Bicolor_interface_data_structure_base<MolecularInterfaceDataStructure> >
    {

      inline VMD_draw(Drawer& drawer, const SBL::CSB::T_Bicolor_interface_data_structure_base<MolecularInterfaceDataStructure>& interface)
      {
	typename SBL::CSB::T_Bicolor_interface_data_structure_base<MolecularInterfaceDataStructure>::Particles_of_label_iterator
	  it = interface.particles_begin(interface.get_first_partner());
	if(it == interface.particles_end(interface.get_first_partner()))
	  return;

	drawer.set_default_representation("vdw");
	drawer.set_default_color("blue");
	drawer.set_graphics_color("blue");
	drawer.delete_first_representation();
	drawer.add_new_representation();

	std::list<typename MolecularInterfaceDataStructure::Molecular_structure_traits::Particle_traits::Particle_base::Base> particles_A;
	for(; it != interface.particles_end(interface.get_first_partner()); it++)
	  particles_A.push_back(**it);
	drawer << std::make_pair(particles_A.begin(), particles_A.end());

	it = interface.particles_begin(interface.get_second_partner());
	if(it == interface.particles_end(interface.get_second_partner()))
	  return;
	
	drawer.set_default_color("red");
	drawer.set_graphics_color("red");
	drawer.add_new_representation();
	std::list<typename MolecularInterfaceDataStructure::Molecular_structure_traits::Particle_traits::Particle_base::Base> particles_B;
	for(; it != interface.particles_end(interface.get_second_partner()); it++)
	  particles_B.push_back(**it);
	drawer << std::make_pair(particles_B.begin(), particles_B.end());

      }

    };


    template <class Drawer, class MolecularInterfaceDataStructure>
    struct VMD_draw<Drawer, SBL::CSB::T_Mediated_interface_data_structure_base<MolecularInterfaceDataStructure> >
    {

      inline VMD_draw(Drawer& drawer, const SBL::CSB::T_Mediated_interface_data_structure_base<MolecularInterfaceDataStructure>& interface)
      {
	typename SBL::CSB::T_Mediated_interface_data_structure_base<MolecularInterfaceDataStructure>::Particles_of_label_iterator
	  it = interface.particles_begin(interface.get_first_partner());
	if(it == interface.particles_end(interface.get_first_partner()))
	  return;
	
	drawer.set_default_representation("vdw");
	drawer.set_default_color("blue");
	drawer.set_graphics_color("blue");
	drawer.delete_first_representation();
	drawer.add_new_representation();
	std::list<typename MolecularInterfaceDataStructure::Molecular_structure_traits::Particle_traits::Particle_base::Base> particles_A;
	for(; it != interface.particles_end(interface.get_first_partner()); it++)
	  particles_A.push_back(**it);
	drawer << std::make_pair(particles_A.begin(), particles_A.end());

	it = interface.particles_begin(interface.get_second_partner());
	if(it == interface.particles_end(interface.get_second_partner()))
	  return;
	
	drawer.set_default_color("red");
	drawer.set_graphics_color("red");
	drawer.add_new_representation();
	std::list<typename MolecularInterfaceDataStructure::Molecular_structure_traits::Particle_traits::Particle_base::Base> particles_B;
	for(; it != interface.particles_end(interface.get_second_partner()); it++)
	  particles_B.push_back(**it);
	drawer << std::make_pair(particles_B.begin(), particles_B.end());

	it = interface.particles_begin(interface.get_mediator());
	if(it == interface.particles_end(interface.get_mediator()))
	  return;
	
	drawer.set_default_color("gray");
	drawer.set_graphics_color("gray");
	drawer.add_new_representation();
	std::list<typename MolecularInterfaceDataStructure::Molecular_structure_traits::Particle_traits::Particle_base::Base> particles_W;
	for(; it != interface.particles_end(interface.get_mediator()); it++)
	  particles_W.push_back(**it);
	drawer << std::make_pair(particles_W.begin(), particles_W.end());
      }

    };


    template <class Drawer, class MolecularInterfaceDataStructure>
    struct VMD_draw<Drawer, SBL::CSB::T_Tricolor_interface_data_structure_base<MolecularInterfaceDataStructure> >
    {

      inline VMD_draw(Drawer& drawer, const SBL::CSB::T_Tricolor_interface_data_structure_base<MolecularInterfaceDataStructure>& interface)
      {
	typename SBL::CSB::T_Tricolor_interface_data_structure_base<MolecularInterfaceDataStructure>::Particles_of_label_iterator
	  it = interface.particles_begin(interface.get_first_partner());
	if(it == interface.particles_end(interface.get_first_partner()))
	  return;
	
	drawer.set_default_representation("vdw");
	drawer.set_default_color("blue");
	drawer.set_graphics_color("blue");
	drawer.delete_first_representation();
	drawer.add_new_representation();
	std::list<typename MolecularInterfaceDataStructure::Molecular_structure_traits::Particle_traits::Particle_base::Base> particles_A;
	for(; it != interface.particles_end(interface.get_first_partner()); it++)
	  particles_A.push_back(**it);
	drawer << std::make_pair(particles_A.begin(), particles_A.end());

	it = interface.particles_begin(interface.get_second_partner());
	if(it == interface.particles_end(interface.get_second_partner()))
	  return;
	
	drawer.set_default_color("red");
	drawer.set_graphics_color("red");
	drawer.add_new_representation();
	std::list<typename MolecularInterfaceDataStructure::Molecular_structure_traits::Particle_traits::Particle_base::Base> particles_B;
	for(; it != interface.particles_end(interface.get_second_partner()); it++)
	  particles_B.push_back(**it);
	drawer << std::make_pair(particles_B.begin(), particles_B.end());

	it = interface.particles_begin(interface.get_mediator());
	if(it == interface.particles_end(interface.get_mediator()))
	  return;
	
	drawer.set_default_color("gray");
	drawer.set_graphics_color("gray");
	drawer.add_new_representation();
	std::list<typename MolecularInterfaceDataStructure::Molecular_structure_traits::Particle_traits::Particle_base::Base> particles_W;
	for(; it != interface.particles_end(interface.get_mediator()); it++)
	  particles_W.push_back(**it);
	drawer << std::make_pair(particles_W.begin(), particles_W.end());	
      }

    };
    
  }//end namespace IO

}//end namespace SBL

#endif


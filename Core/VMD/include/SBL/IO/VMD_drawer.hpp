#ifndef _SBL_IO_VMD_DRAWER_HPP_
#define _SBL_IO_VMD_DRAWER_HPP_

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _SBL_IO_VMD_DRAW_HPP_
#include <SBL/IO/VMD_draw.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    //List of classes
    class VMD_drawer;

    class VMD_drawer
    {

      //Types

    public:

      typedef VMD_drawer Self;

      //Attributes
      
    private:

      std::ostream&  m_out;

      unsigned       m_mol_id;

      std::string    m_mol_name;

      unsigned       m_color_id;

      bool           m_is_transparent;
      
      bool           m_is_visible;
      
      unsigned       m_vertex_resolution;
      
      double         m_vertex_radius;
      
      double         m_edge_radius;

      //Constructors

    public:

      inline VMD_drawer(std::ostream& out = std::cout)
	: m_mol_id(0),
	  m_mol_name("noname"),
	  m_color_id(0),
	  m_is_transparent(false),
	  m_is_visible(true),
	  m_out(out),
	  m_vertex_resolution(20),
	  m_vertex_radius(0.05),
	  m_edge_radius(0.05)
      {
      }

      //Parameters

    public:
      
      inline unsigned get_color_id(void)const
      {
	return this->m_color_id;
      }
      
      inline void set_color_id(unsigned color_id)
      {
	this->m_color_id = color_id;
      }
      
      inline const std::string& get_mol_name(void)const
      {
	return this->m_mol_name;
      }
      
      inline void set_mol_name(const std::string& mol_name)
      {
	this->m_mol_name = mol_name;
      }
      
      inline bool is_transparent(void)const
      {
	return this->m_is_transparent;
      }
      
      inline void set_transparent(bool is_transparent)
      {
	this->m_is_transparent = is_transparent;
      }
      
      inline bool is_visible(void)const
      {
	return this->m_is_visible;
      }
      
      inline void set_visible(bool is_visible)
      {
	this->m_is_visible = is_visible;
      }
      
      inline unsigned get_vertex_resolution(void)const
      {
	return this->m_vertex_resolution;
      }
      
      inline void set_vertex_resolution(unsigned resolution)
      {
	this->m_vertex_resolution = resolution;
      }
      
      inline double get_vertex_radius(void)const
      {
	return this->m_vertex_radius;
      }
      
      inline void set_vertex_radius(double radius)
      {
	this->m_vertex_radius = radius;
      }
      
      inline double get_edge_radius(void)const
      {
	return this->m_edge_radius;
      }
      
      inline void set_edge_radius(double radius)
      {
	this->m_edge_radius = radius;
      }

    public:

      //init a new molecule corresponding to the input pair (object
      //name, object value). The object type should be drawable,
      //meaning that it should be an argument of the method
      //VMD_draw(drawer, object).
      template <class DrawableObject>
      friend inline Self& operator<<(Self& drawer, std::pair<const char*, DrawableObject> object)
      {
	drawer.m_out << "mol new" << std::endl;
	drawer.m_out << "mol delrep 0 top" << std::endl;
	drawer.m_out << "mol rename top { " << object.first << "}" << std::endl;
	drawer.m_out << "set mol" << drawer.m_mol_id << " [molinfo top]" << std::endl;
	drawer.m_out << "set molid(" << drawer.m_mol_id << ") $mol" << drawer.m_mol_id << "" << std::endl;
	drawer.m_out << "graphics $mol" << drawer.m_mol_id << " color " << drawer.m_color_id << std::endl;
	if(drawer.m_is_transparent) 
	  drawer.m_out << "graphics top material Transparent" << std::endl;
	if(!drawer.m_is_visible) 
	  drawer.m_out << "mol off $mol" << drawer.m_mol_id << std::endl;

	drawer.m_mol_id++;

	SBL::IO::VMD_draw<Self, DrawableObject>(drawer, object.second);
	return drawer;
      }

      //same as before, but init and draw a collection of objects gathered in one molecule.
      template <class InputIterator>
      friend inline Self& operator<<(Self& drawer, std::pair<const char*, std::pair<InputIterator, InputIterator> > object)
      {
	drawer.m_out << "mol new" << std::endl;
	drawer.m_out << "mol delrep 0 top" << std::endl;
	drawer.m_out << "mol rename top { " << object.first << "}" << std::endl;
	drawer.m_out << "set mol" << drawer.m_mol_id << " [molinfo top]" << std::endl;
	drawer.m_out << "set molid(" << drawer.m_mol_id << ") $mol" << drawer.m_mol_id << "" << std::endl;
	drawer.m_out << "graphics $mol" << drawer.m_mol_id << " color " << drawer.m_color_id << std::endl;
	if(drawer.m_is_transparent) 
	  drawer.m_out << "graphics top material Transparent" << std::endl;
	if(!drawer.m_is_visible) 
	  drawer.m_out << "mol off $mol" << drawer.m_mol_id << std::endl;

	drawer.m_mol_id++;

	for(InputIterator it = object.second.first; it != object.second.second; it++)
	  SBL::IO::VMD_draw<Self, typename InputIterator::value_type>(drawer, *it);
	return drawer;
      }

    public:

      friend inline Self& operator<<(Self& drawer, const std::string& str)
      {
	drawer.m_out << str;
	return drawer;
      }

      friend inline Self& operator<<(Self& drawer, char c)
      {
	drawer.m_out << c;
	return drawer;
      }

      friend inline Self& operator<<(Self& drawer, int i)
      {
	drawer.m_out << i;
	return drawer;
      }

      friend inline Self& operator<<(Self& drawer, unsigned i)
      {
	drawer.m_out << i;
	return drawer;
      }

      friend inline Self& operator<<(Self& drawer, double d)
      {
	drawer.m_out << d;
	return drawer;
      }

      //todo: the other simple ones

    };//end class VMD_drawer;

  }//end namespace IO

}//end namespace SBL

#endif

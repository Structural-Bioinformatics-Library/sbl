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
    template <class Dummy> class T_VMD_drawer;
    class VMD_drawer;

    template <class Dummy = void>
    class T_VMD_drawer
    {

      //Types

    public:

      typedef T_VMD_drawer<Dummy> Self;

      //Attributes
      
    private:

      std::ostream&   m_out;

      static unsigned s_mol_id;

      std::string    m_mol_name;

      unsigned       m_color_id;

      bool           m_is_transparent;
      
      bool           m_is_visible;
      
      bool           m_is_cloning;
      
      unsigned       m_vertex_resolution;
      
      unsigned       m_circle_resolution;
      
      double         m_vertex_radius;
      
      double         m_edge_radius;
      
      double         m_added_radius;
      
      double         m_infinite_factor;

      //Constructors

    public:

      inline T_VMD_drawer(std::ostream& out = std::cout)
	: m_out(out),
	  m_mol_name("noname"),
	  m_color_id(0),
	  m_is_transparent(false),
	  m_is_visible(true),
	  m_is_cloning(false),
	  m_vertex_resolution(20),
	  m_circle_resolution(20),
	  m_vertex_radius(0.05),
	  m_edge_radius(0.05),
	  m_added_radius(0),
	  m_infinite_factor(1000)
      {
      }

      //Parameters

    public:

      inline unsigned get_color_id(const std::string& color)const
      {
	if(color.compare("blue") == 0)
	  return 0;
	else if(color.compare("red") == 0)
	  return 1;
	else if(color.compare("gray") == 0)
	  return 2;
	else if(color.compare("orange") == 0)
	  return 3;
	else if(color.compare("yellow") == 0)
	  return 4;
	else if(color.compare("tan") == 0)
	  return 5;
	else if(color.compare("silver") == 0)
	  return 6;
	else if(color.compare("green") == 0)
	  return 7;
	else if(color.compare("white") == 0)
	  return 8;
	else if(color.compare("pink") == 0)
	  return 9;
	else if(color.compare("cyan") == 0)
	  return 10;
	else if(color.compare("purple") == 0)
	  return 11;
	else if(color.compare("lime") == 0)
	  return 12;
	else if(color.compare("mauve") == 0)
	  return 13;
	else if(color.compare("ochre") == 0)
	  return 14;
	else if(color.compare("iceblue") == 0)
	  return 15;
	else if(color.compare("black") == 0)
	  return 16;
	else if(color.compare("yellow2") == 0)
	  return 17;
	else if(color.compare("yellow3") == 0)
	  return 18;
	else if(color.compare("green2") == 0)
	  return 19;
	else if(color.compare("green3") == 0)
	  return 20;
	else if(color.compare("cyan2") == 0)
	  return 21;
	else if(color.compare("cyan3") == 0)
	  return 22;
	else if(color.compare("blue2") == 0)
	  return 23;
	else if(color.compare("blue3") == 0)
	  return 24;
	else if(color.compare("violet") == 0)
	  return 25;
	else if(color.compare("violet2") == 0)
	  return 26;
	else if(color.compare("magenta") == 0)
	  return 27;
	else if(color.compare("magenta2") == 0)
	  return 28;
	else if(color.compare("red2") == 0)
	  return 29;
	else if(color.compare("red3") == 0)
	  return 30;
	else if(color.compare("orange2") == 0)
	  return 31;
	else if(color.compare("orange3") == 0)
	  return 32;
	else
	  return 0;
      }
      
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

      inline bool is_cloning(void)const
      {
	return this->m_is_cloning;
      }
      
      inline void set_cloning(bool is_cloning)
      {
	this->m_is_cloning = is_cloning;
      }
      
      inline unsigned get_vertex_resolution(void)const
      {
	return this->m_vertex_resolution;
      }
      
      inline void set_vertex_resolution(unsigned resolution)
      {
	this->m_vertex_resolution = resolution;
      }
      
      inline unsigned get_circle_resolution(void)const
      {
	return this->m_circle_resolution;
      }
      
      inline void set_circle_resolution(unsigned resolution)
      {
	this->m_circle_resolution = resolution;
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
      
      
      inline double get_added_radius(void)const
      {
	return this->m_added_radius;
      }
      
      inline void set_added_radius(double radius)
      {
	this->m_added_radius = radius;
      }

      inline double get_infinite_factor(void)const
      {
	return this->m_infinite_factor;
      }
      
      inline void set_infinite_factor(double factor)
      {
	this->m_infinite_factor = factor;
      }

    public:
      
      inline void add_new_representation(void)
      {
	this->m_out << "mol addrep top" << std::endl;
	this->m_out << "set numr [molinfo top get numreps]\n";
	this->m_out << "set n [expr $numr -1]\n";
	this->m_out << "mol modselect $n top  none" << std::endl;
      }
      
      inline void delete_first_representation(void)
      {
	this->m_out << "mol delrep 0 top" << std::endl;
      }
      
      inline void set_default_representation(const std::string& rep)
      {
	this->m_out << "mol representation " << rep << std::endl;
      }
      
      inline void set_default_color(const std::string& color)
      {
	this->m_out << "mol color \"ColorID " << this->get_color_id(color) << "\"" << std::endl;
      }
      
      inline void set_graphics_color(const std::string& color)
      {
	this->m_out << "graphics top color " << this->get_color_id(color) << std::endl;
      }
      
      inline void set_graphics_transparent(bool is_transparent)
      {
	if(is_transparent)
	  this->m_out << "graphics top material Transparent" << std::endl;
	else
	  this->m_out << "graphics top material Opaque" << std::endl;
      }
      
      inline void set_top_molecule(const std::string& mol_name)
      {
	this->m_out << "for {set id 0} {$id < [molinfo num]} {incr id} "
		    << "{ if {[string compare [molinfo [molinfo index $id] get name] \"\\{" << mol_name << "\\}\"] == 0} "
		    << "{mol top [molinfo index $id]} }" << std::endl;
      }
      
      inline void make_new_molecule(const std::string& mol_name)
      {
	if(this->m_is_cloning) 
	  {
	    this->m_out << "lassign [molinfo top get filename] fname" << std::endl;
	    this->m_out << "mol load pdb $fname" << std::endl;
	  }
	else
	  this->m_out << "mol new" << std::endl;
	
	this->m_out << "set mol" << this->s_mol_id << " [molinfo top]" << std::endl;
	this->m_out << "set molid(" << this->s_mol_id << ") $mol" << this->s_mol_id << "" << std::endl;
	if(this->m_is_transparent) 
	  this->m_out << "graphics top material Transparent" << std::endl;
	if(!this->m_is_visible) 
	  this->m_out << "mol off $mol" << this->s_mol_id << std::endl;
	this->m_out << "mol rename top {" << mol_name << "}" << std::endl;
	this->s_mol_id++;

      }

      template <class DrawableObject>
      friend inline Self& operator<<(Self& drawer, std::pair<const char*, DrawableObject> object)
      {
	drawer.make_new_molecule(object.first);
	SBL::IO::VMD_draw<Self, DrawableObject>(drawer, object.second);
	return drawer;
      }
      
      template <class DrawableObject>
      friend inline Self& operator<<(Self& drawer, const DrawableObject& object)
      {
	SBL::IO::VMD_draw<Self, DrawableObject>(drawer, object);
	return drawer;
      }
      
      template <class InputIterator>
      friend inline Self& operator<<(Self& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
	SBL::IO::VMD_draw<Self, typename InputIterator::value_type>(drawer, range);
	return drawer;
      }

      //same as before, but init and draw a collection of objects gathered in one molecule.
      template <class InputIterator>
      friend inline Self& operator<<(Self& drawer, std::pair<const char*, std::pair<InputIterator, InputIterator> > object)
      {
	drawer.make_new_molecule(object.first);
	SBL::IO::VMD_draw<Self, typename InputIterator::value_type>(drawer, object.second);
	return drawer;
      }

    public:

      friend inline Self& operator<<(Self& drawer, const std::string& str)
      {
	drawer.m_out << str;
	return drawer;
      }

      friend inline Self& operator<<(Self& drawer, const char* str)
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

    };//end class T_VMD_drawer;

    template <class Dummy>
    unsigned T_VMD_drawer<Dummy>::s_mol_id = 0;

    class VMD_drawer : public T_VMD_drawer<>
    {
    public:
      typedef T_VMD_drawer<> Base;
      inline VMD_drawer(std::ostream& out = std::cout)
	: Base(out)
      {
      }
    };//end class VMD_drawer

  }//end namespace IO

}//end namespace SBL

#endif

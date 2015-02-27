// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
// Contact       : sbl-contact@inria.fr
//                
//                
#ifndef _SBL_IO_VMD_DRAWER_HPP_
#define _SBL_IO_VMD_DRAWER_HPP_

/** \file VMD_drawer.hpp
   \brief Drawer writing in VMD file format.
   \details 
   <b>Namespace</b>: IO\n

   <b>Dependency level</b>: 1\n

   <b>Dependency list</b>:

   \li SBL/IO/Molecular_draw.hpp

   <b>External Dependency list</b> : 
*/


#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _SBL_IO_MOLECULAR_DRAW_HPP_
#include <SBL/IO/Molecular_draw.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    //List of classes
    template <class Dummy> class T_VMD_drawer;
    class VMD_drawer;
    
    /**
       \sbl_add_package_internal_class{VMD, 
       class T_VMD_drawer
     
       \brief  Drawer writing in VMD file format.

       \details Constructed with an output stream\, it uses the output
       stream operator for writing in a file the corresponding objects
       in VMD format. For each object passed to the operator\, the
       VMD_draw method or struct should be defined.
       }
    */
    template <class Dummy = void>
    class T_VMD_drawer
    {

      //Types

    public:

      typedef T_VMD_drawer<Dummy> Self;

      //! \name Attributes
      //! @{
      
    private:

      //! Output stream where to write.
      std::ostream&   m_out;

      //! Index of molecules in the VMD file (one per object to draw).
      static unsigned s_mol_id;

      //! Index representing a color in VMD.
      unsigned        m_color_id;

      //! Tag checking that the current object will be drawn with transparency.
      bool            m_is_transparent;
      
      //! Tag checking that the current object will be visible.
      bool            m_is_visible;
      
      //! Tag checking that the current object clones the molecule of the preceding object.
      bool            m_is_cloning;
      
      //! Number of facets on a sphere representing a vertex.
      unsigned        m_vertex_resolution;
      
      //! Number of segments on a circular arc.
      unsigned        m_circle_resolution;
      
      //! Radius of the sphere representing a vertex.
      double          m_vertex_radius;
      
      //! Radius of the cylinder representing an edge.
      double          m_edge_radius;
      
      //! Radius to add to all spheres.
      double          m_added_radius;
      
      //! Multiplicative factor for representing infinite object (e.g a line).
      double          m_infinite_factor;

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:

      //! Constructor initializing the output stream (default is standard output).
      inline T_VMD_drawer(std::ostream& out = std::cout);

      //! @}
      //! \name Parameters
      //! @{

    public:

      //! \brief Returns the index associated to a given color.
      //! \details If the string does not represent a known color, it returns 0 (blue).
      inline unsigned get_color_id(const std::string& color)const;
      
      //! Returns the current color index.
      inline unsigned get_color_id(void)const;
      
      //! Sets the current color index.
      inline void set_color_id(unsigned color_id);
      
      //! Checks that the next object will be drawn using transparent material.
      inline bool is_transparent(void)const;
      
      //! Sets the transparent tag.
      inline void set_transparent(bool is_transparent);
      
      //! Checks that the next object will be visible.
      inline bool is_visible(void)const;
      
      //! Sets the visible tag.
      inline void set_visible(bool is_visible);

      //! Checks that the next object will copy the last molecule if any.
      inline bool is_cloning(void)const;
      
      //! Sets the cloning tag.
      inline void set_cloning(bool is_cloning);
      
      //! Returns the number of facets around a sphere representing a vertex.
      inline unsigned get_vertex_resolution(void)const;
      
      //! Sets the number of facets around a sphere representing a vertex.
      inline void set_vertex_resolution(unsigned resolution);
      
      //! Returns the number of segments around a circular arc.
      inline unsigned get_circle_resolution(void)const;
      
      //! Sets the number of segments around a circular arc.
      inline void set_circle_resolution(unsigned resolution);
      
      //! Returns the radius of a sphere representing a vertex.
      inline double get_vertex_radius(void)const;
      
      //! Sets the radius of a sphere representing a vertex.
      inline void set_vertex_radius(double radius);
      
      //! Returns the radius of a cylinder representing an edge.
      inline double get_edge_radius(void)const;
      
      //! Sets the radius of a cylinder representing an edge.
      inline void set_edge_radius(double radius);    
      
      //! Returns the radius to add to any drawn sphere.
      inline double get_added_radius(void)const;
      
      //! Sets the radius to add to any drawn sphere.
      inline void set_added_radius(double radius);

      //! Sets in the output file the new radii of the input particles
      template <class InputIterator>
      inline void set_added_radius(double radius, InputIterator begin, Inputiterator end);

      //! Returns the multiplicative factor used for representing infinite objects (e.g a line).
      inline double get_infinite_factor(void)const;
      
      //! Sets the multiplicative factor used for representing infinite objects (e.g a line).
      inline void set_infinite_factor(double factor);

      //! @}
      //! \name Drawings
      //! @{

    public:
      
      //! Creates a new representation of the current molecule in VMD.
      inline void add_new_representation(void);

      //! Deletes the first representation of the current molecule in VMD.
      inline void delete_first_representation(void);
      
      //! Sets the mode of the current representation of the current molecule in VMD.
      inline void set_representation(const std::string& rep);
      
      //! Sets the color of the current representation of the current molecule in VMD.
      inline void set_color(const std::string& color);
      
      //! Sets the color of the current representation of the current molecule in VMD.
      inline void set_graphics_color(const std::string& color);
      
      //! Sets the type of material to use (opaque or transparent) for the current molecule in VMD.
      inline void set_graphics_transparent(bool is_transparent);
      
      //! Sets the molecule with the input name as the current molecule in VMD.
      inline void set_top_molecule(const std::string& mol_name);
      
      //! Creates a new molecule in VMD.
      inline void make_new_molecule(const std::string& mol_name);
      
      //! Finalizes the molecule: here it does nothing.
      inline void finalize_molecule(void);

      //! @}
      //! \name Output Stream Operators
      //! @{

    public:

      //! Creates a new molecule and draws the input object with its input name.
      template <class DrawableObject>
      friend inline Self& operator<<(Self& drawer, std::pair<const char*, DrawableObject> object)
      {
	drawer.make_new_molecule(object.first);
	SBL::IO::Molecular_draw<Self, DrawableObject>(drawer, object.second);
	return drawer;
      }
      
      //! Draws into the current molecule the input object.
      template <class DrawableObject>
      friend inline Self& operator<<(Self& drawer, const DrawableObject& object)
      {
	SBL::IO::Molecular_draw<Self, DrawableObject>(drawer, object);
	return drawer;
      }
      
      //! Draws all objects in the input range into the current molecule.
      template <class InputIterator>
      friend inline Self& operator<<(Self& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
	SBL::IO::Molecular_draw<Self, typename InputIterator::value_type>(drawer, range);
	return drawer;
      }

      //! Creates a new molecule with the input name, and draws all objects in the input range into the current molecule.
      template <class InputIterator>
      friend inline Self& operator<<(Self& drawer, std::pair<const char*, std::pair<InputIterator, InputIterator> > object)
      {
	drawer.make_new_molecule(object.first);
	SBL::IO::Molecular_draw<Self, typename InputIterator::value_type>(drawer, object.second);
	return drawer;
      }

      //! Adds a string in the output stream;
      friend inline Self& operator<<(Self& drawer, const std::string& str)
      {
	drawer.m_out << str;
	return drawer;
      }

      //! Adds a string in the output stream;
      friend inline Self& operator<<(Self& drawer, const char* str)
      {
	drawer.m_out << str;
	return drawer;
      }

      //! Adds a caracter in the output stream;
      friend inline Self& operator<<(Self& drawer, char c)
      {
	drawer.m_out << c;
	return drawer;
      }

      //! Adds an integer in the output stream;
      friend inline Self& operator<<(Self& drawer, int i)
      {
	drawer.m_out << i;
	return drawer;
      }

      //! Adds an unsigned integer in the output stream;
      friend inline Self& operator<<(Self& drawer, unsigned i)
      {
	drawer.m_out << i;
	return drawer;
      }

      //! Adds a double number in the output stream;
      friend inline Self& operator<<(Self& drawer, double d)
      {
	drawer.m_out << d;
	return drawer;
      }

      //! @}

    };//end class T_VMD_drawer;

    
    /**
       \sbl_add_package_main_class{VMD, VMD_drawer,
       Drawer writing in VMD file format.,

       \details Constructed with an output stream\, it uses the output
       stream operator for writing in a file the corresponding objects
       in VMD format. For each object passed to the operator\, the
       VMD_draw method or struct should be defined.
       }
    */
    class VMD_drawer : public T_VMD_drawer<>
    {
    public:
      typedef T_VMD_drawer<> Base;
      inline VMD_drawer(std::ostream& out = std::cout)
	: Base(out)
      {
      }
    };//end class VMD_drawer

    //Implementation

    template <class Dummy>
    unsigned T_VMD_drawer<Dummy>::s_mol_id = 0;

    template <class Dummy> 
    T_VMD_drawer<Dummy>:: 
    T_VMD_drawer(std::ostream& out)
      : m_out(out),
	m_color_id(0),
	m_is_transparent(false),
	m_is_visible(true),
	m_is_cloning(false),
	m_vertex_resolution(20),
	m_circle_resolution(20),
	m_vertex_radius(0.05),
	m_edge_radius(0.05),
	m_added_radius(0),
	m_infinite_factor(10)
    {
    }

    template <class Dummy>
    unsigned T_VMD_drawer<Dummy>:: 
    get_color_id(const std::string& color)const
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
      
    template <class Dummy> 
    unsigned T_VMD_drawer<Dummy>:: 
    get_color_id(void)const
    {
      return this->m_color_id;
    }
      
    template <class Dummy> 
    void T_VMD_drawer<Dummy>::
    set_color_id(unsigned color_id)
    {
      this->m_color_id = color_id;
    }
      
    template <class Dummy> 
    bool T_VMD_drawer<Dummy>:: 
    is_transparent(void)const
    {
      return this->m_is_transparent;
    }
      
    template <class Dummy>
    void T_VMD_drawer<Dummy>:: 
    set_transparent(bool is_transparent)
    {
      this->m_is_transparent = is_transparent;
    }
      
    template <class Dummy> 
    bool T_VMD_drawer<Dummy>:: 
    is_visible(void)const
    {
      return this->m_is_visible;
    }
      
    template <class Dummy>
    void T_VMD_drawer<Dummy>:: 
    set_visible(bool is_visible)
    {
      this->m_is_visible = is_visible;
    }

    template <class Dummy> 
    bool T_VMD_drawer<Dummy>:: 
    is_cloning(void)const
    {
      return this->m_is_cloning;
    }
      
    template <class Dummy>
    void T_VMD_drawer<Dummy>:: 
    set_cloning(bool is_cloning)
    {
      this->m_is_cloning = is_cloning;
    }
      
    template <class Dummy> 
    unsigned T_VMD_drawer<Dummy>:: 
    get_vertex_resolution(void)const
    {
      return this->m_vertex_resolution;
    }
      
    template <class Dummy>
    void T_VMD_drawer<Dummy>:: 
    set_vertex_resolution(unsigned resolution)
    {
      this->m_vertex_resolution = resolution;
    }
      
    template <class Dummy> 
    unsigned T_VMD_drawer<Dummy>:: 
    get_circle_resolution(void)const
    {
      return this->m_circle_resolution;
    }
      
    template <class Dummy>
    void T_VMD_drawer<Dummy>:: 
    set_circle_resolution(unsigned resolution)
    {
      this->m_circle_resolution = resolution;
    }
      
    template <class Dummy> 
    double T_VMD_drawer<Dummy>:: 
    get_vertex_radius(void)const
    {
      return this->m_vertex_radius;
    }
      
    template <class Dummy> 
    void T_VMD_drawer<Dummy>:: 
    set_vertex_radius(double radius)
    {
      this->m_vertex_radius = radius;
    }
      
    template <class Dummy> 
    double T_VMD_drawer<Dummy>:: 
    get_edge_radius(void)const
    {
      return this->m_edge_radius;
    }
      
    template <class Dummy>
    void T_VMD_drawer<Dummy>:: 
    set_edge_radius(double radius)
    {
      this->m_edge_radius = radius;
    }
      
      
    template <class Dummy> 
    double T_VMD_drawer<Dummy>:: 
    get_added_radius(void)const
    {
      return this->m_added_radius;
    }
      
    template <class Dummy> 
    void T_VMD_drawer<Dummy>:: 
    set_added_radius(double radius)
    {
      this->m_added_radius = radius;
    }
      
    template <class Dummy> 
    template <class InputIterator>
    void T_VMD_drawer<Dummy>:: 
    set_added_radius(double radius, InputIterator begin, InputIterator end)
    {
      this->m_added_radius = radius;
      drawer << std::make_pair(begin, end);
      drawer << "set numr [molinfo top get numreps]\n";
      drawer << "set n [expr $numr -1]\n";
      drawer << "mol delrep $n top\n";
    }

    template <class Dummy> 
    double T_VMD_drawer<Dummy>:: 
    get_infinite_factor(void)const
    {
      return this->m_infinite_factor;
    }
      
    template <class Dummy> 
    void T_VMD_drawer<Dummy>:: 
    set_infinite_factor(double factor)
    {
      this->m_infinite_factor = factor;
    }
      
    template <class Dummy> 
    void T_VMD_drawer<Dummy>:: 
    add_new_representation(void)
    {
      this->m_out << "mol addrep top" << std::endl;
      this->m_out << "set numr [molinfo top get numreps]\n";
      this->m_out << "set n [expr $numr -1]\n";
      this->m_out << "mol modselect $n top  none" << std::endl;
    }
      
    template <class Dummy> 
    void T_VMD_drawer<Dummy>:: 
    delete_first_representation(void)
    {
      this->m_out << "mol delrep 0 top" << std::endl;
    }
      
    template <class Dummy>
    void T_VMD_drawer<Dummy>:: 
    set_representation(const std::string& rep)
    {
      this->m_out << "mol modstyle 0 top " << rep << std::endl;
    }
      
    template <class Dummy> 
    void T_VMD_drawer<Dummy>::
    set_color(const std::string& color)
    {
      this->m_out << "graphics top color " << this->get_color_id(color) << std::endl;
      this->m_out << "mol modcolor 0 top \"ColorID " << this->get_color_id(color) << "\"" << std::endl;
      // this->m_color_id = this->get_color_id(color);
    }
      
    template <class Dummy> 
    void T_VMD_drawer<Dummy>::
    set_graphics_color(const std::string& color)
    {
      // this->m_out << "graphics top color " << this->get_color_id(color) << std::endl;
      this->m_color_id = this->get_color_id(color);
    }
      
    template <class Dummy> 
    void T_VMD_drawer<Dummy>::
    set_graphics_transparent(bool is_transparent)
    {
      if(is_transparent)
	this->m_out << "graphics top material Transparent" << std::endl;
      else
	this->m_out << "graphics top material Opaque" << std::endl;
    }
      
    template <class Dummy> 
    void T_VMD_drawer<Dummy>::
    set_top_molecule(const std::string& mol_name)
    {
      this->m_out << "for {set id 0} {$id < [molinfo num]} {incr id} "
		  << "{ if {[string compare [molinfo [molinfo index $id] get name] \"\\{" << mol_name << "\\}\"] == 0} "
		  << "{mol top [molinfo index $id]} }" << std::endl;
    }
      
    template <class Dummy> 
    void T_VMD_drawer<Dummy>::
    make_new_molecule(const std::string& mol_name)
    {
      this->s_mol_id++;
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
      this->m_out << "mol modselect 0 top  none" << std::endl;
      this->m_out << "graphics top color " << this->m_color_id << std::endl;

    }
      
    template <class Dummy> 
    void T_VMD_drawer<Dummy>::
    finalize_molecule(void)
    {
    }


  }//end namespace IO

}//end namespace SBL

#endif

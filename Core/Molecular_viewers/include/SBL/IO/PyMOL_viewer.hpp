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
#ifndef _SBL_IO_PYMOL_VIEWER_HPP_
#define _SBL_IO_PYMOL_VIEWER_HPP_

/** \file PyMOL_viewer.hpp
   \brief Viewer writing in PyMOL file format.
   \details 
   <b>Namespace</b>: IO\n

   <b>Dependency level</b>: 1\n

   <b>Dependency list</b>:

   \li SBL/IO/Molecular_view.hpp

   <b>External Dependency list</b> : 
*/


#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _ALGORITHM_
#include <algorithm>
#endif

#ifndef _SBL_IO_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Molecular_view.hpp>
#endif

#ifndef _SBL_IO_CHAIN_SELECTION_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Chain_selection_molecular_view.hpp>
#endif

#ifndef _BOOST_TUPLE_TUPLE_HPP_
#define _BOOST_TUPLE_TUPLE_HPP_
#include <boost/tuple/tuple.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    //List of classes
    template <class Dummy> class T_PyMOL_viewer;
    class PyMOL_viewer;
    
    /**
       \sbl_add_package_internal_class{Molecular_viewers, 
       \class T_PyMOL_viewer
     
       \brief  Viewer writing in PyMOL file format.

       \details Constructed with an output stream\, it uses the output
       stream operator for writing in a file the corresponding objects
       in PyMOL format. For each object passed to the operator\, the
       Molecular_view method or struct should be defined.
       }
    */
    template <class Dummy = void>
    class T_PyMOL_viewer
    {

      //Types

    public:

      typedef T_PyMOL_viewer<Dummy> Self;

      //! \name Attributes
      //! @{
      
    private:

      //! Output stream where to write.
      std::ostream&   m_out;

      //! Index of molecules in the PyMOL file (one per object to view).
      static unsigned s_mol_id;

      //! Default color in PyMOL (blue).
      boost::tuple<double, double, double> m_default_color;

      //! Tag checking that the current object will be viewn with transparency.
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
      
      //! Multiplicative factor for representing infinite object (e.g a line).
      double          m_infinite_factor;

      std::string     m_molecule_name;

      //! Helper method to create safe PyMOL names
      inline std::string make_safe_name(const std::string& name) const
      {
        std::string safe_name = name;
        std::replace(safe_name.begin(), safe_name.end(), ' ', '_');
        std::replace(safe_name.begin(), safe_name.end(), ':', '_');
        std::replace(safe_name.begin(), safe_name.end(), '-', '_');
        return safe_name;
      }

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:

      //! Constructor initializing the output stream (default is standard output).
      inline T_PyMOL_viewer(std::ostream& out = std::cout);

      //! @}
      //! \name Parameters
      //! @{

    public:

      //! \brief Returns the index associated to a given color.
      //! \details If the string does not represent a known color, it returns 0 (blue).
      inline boost::tuple<double, double, double> get_color_rgb(const std::string& color)const;
      
      //! Checks that the next object will be viewn using transparent material.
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

      //! Returns the multiplicative factor used for representing infinite objects (e.g a line).
      inline double get_infinite_factor(void)const;
      
      //! Sets the multiplicative factor used for representing infinite objects (e.g a line).
      inline void set_infinite_factor(double factor);

      //! @}
      //! \name Viewings
      //! @{

    public:
      
      //! Creates a new molecule in PyMOL.
      inline void make_new_molecule(const std::string& mol_name);

      //! Loads a molecule to PyMOL.
      inline void make_add_molecule(const std::string& filename);

      //! Loads a list of molecules to PyMOL with indexed filenames.
      inline void make_add_molecules_with_index(const std::string& prefix, const std::string& extension, unsigned index);

      //! Creates a new representation of the current molecule in PyMOL.
      inline void add_new_representation(void);

      //! Deletes the first representation of the current molecule in PyMOL.
      inline void delete_first_representation(void);
      
      //! Sets the mode of the current representation of the current molecule in PyMOL.
      inline void set_representation(const std::string& rep);
      
      //! Sets the color of the current representation of the current molecule in PyMOL.
      inline void set_color(const std::string& color);
      
      //! Sets the color of the current representation of the current molecule in PyMOL.
      inline void set_color(std::size_t color_id);
            
      //! Gets the color of the current representation of the current molecule in PyMOL.
      inline const boost::tuple<double, double, double>& get_default_color(void)const;
      
      //! Sets the color of geometric object for the current molecule in PyMOL.
      inline void set_graphics_color(const std::string& color);
      
      //! Sets the type of material to use (opaque or transparent) for the current molecule in PyMOL.
      inline void set_graphics_transparent(bool is_transparent);
      
      //! Sets the molecule with the input name as the current molecule in PyMOL.
      inline void set_top_molecule(const std::string& mol_name);
      
      //! Finalizes the molecule: here, it prints the molecule.
      inline void finalize_molecule(void);

      //! @}
      //! \name Output Stream Operators
      //! @{

    public:

      //! Creates a new molecule and views the input object with its input name.
      template <class ViewableObject>
      friend inline Self& operator<<(Self& viewer, std::pair<const char*, ViewableObject> object)
      {
    viewer.m_molecule_name = object.first;
    SBL::IO::Molecular_view<Self, ViewableObject>(viewer, object.second);
    return viewer;
      }
      
      //! Views into the current molecule the input object.
      template <class ViewableObject>
      friend inline Self& operator<<(Self& viewer, const ViewableObject& object)
      {
    SBL::IO::Molecular_view<Self, ViewableObject>(viewer, object);
    return viewer;
      }
      
      //! Views all objects in the input range into the current molecule.
      template <class InputIterator>
      friend inline Self& operator<<(Self& viewer, const std::pair<InputIterator, InputIterator>& range)
      {
    for(InputIterator it = range.first; it != range.second; it++)
      SBL::IO::Molecular_view<Self, typename InputIterator::value_type>(viewer, *it);
    return viewer;
      }

      //! Creates a new molecule with the input name, and views all objects in the input range into the current molecule.
      template <class InputIterator>
      friend inline Self& operator<<(Self& viewer, std::pair<const char*, std::pair<InputIterator, InputIterator> > object)
      {
    viewer.m_molecule_name = object.first;
    for(InputIterator it = object.second.first; it != object.second.second; it++)
      SBL::IO::Molecular_view<Self, typename InputIterator::value_type>(viewer, *it);
    return viewer;
      }

      //! Adds a string in the output stream;
      friend inline Self& operator<<(Self& viewer, const std::string& str)
      {
    viewer.m_out << str;
    return viewer;
      }

      //! Adds a string in the output stream;
      friend inline Self& operator<<(Self& viewer, const char* str)
      {
    viewer.m_out << str;
    return viewer;
      }

      //! Adds a caracter in the output stream;
      friend inline Self& operator<<(Self& viewer, char c)
      {
    viewer.m_out << c;
    return viewer;
      }

      //! Adds an integer in the output stream;
      friend inline Self& operator<<(Self& viewer, int i)
      {
    viewer.m_out << i;
    return viewer;
      }

      //! Adds an unsigned integer in the output stream;
      friend inline Self& operator<<(Self& viewer, unsigned i)
      {
    viewer.m_out << i;
    return viewer;
      }

      //! Adds a double number in the output stream;
      friend inline Self& operator<<(Self& viewer, double d)
      {
    viewer.m_out << d;
    return viewer;
      }

      //! @}

    };//end class T_PyMOL_viewer;

    
    /**
       \sbl_add_package_main_class{Molecular_viewers, PyMOL_viewer,
       Viewer writing in PyMOL file format.,

       \details Constructed with an output stream\, it uses the output
       stream operator for writing in a file the corresponding objects
       in PyMOL format. For each object passed to the operator\, the
       PyMOL_view method or struct should be defined.
       }
    */
    class PyMOL_viewer : public T_PyMOL_viewer<>
    {
    public:
      typedef T_PyMOL_viewer<> Base;
      inline PyMOL_viewer(std::ostream& out = std::cout)
    : Base(out)
      {
      }
    };//end class PyMOL_viewer

    //Implementation

    template <class Dummy>
    unsigned T_PyMOL_viewer<Dummy>::s_mol_id = 0;

    template <class Dummy> 
    T_PyMOL_viewer<Dummy>:: 
    T_PyMOL_viewer(std::ostream& out)
      : m_out(out),
    m_default_color(boost::make_tuple(0,0,1)),
    m_is_transparent(false),
    m_is_visible(true),
    m_is_cloning(false),
    m_vertex_resolution(20),
    m_circle_resolution(20),
    m_vertex_radius(0.05),
    m_edge_radius(0.05),
    m_infinite_factor(10)
    {
      this->m_out << "import pymol" << std::endl;
      this->m_out << "from pymol import cmd" << std::endl;
      this->m_out << "from pymol.cgo import *" << std::endl << std::endl;
      this->m_out << "from pymol.vfont import plain" << std::endl << std::endl;
      this->m_out << "cgolist = []" << std::endl << std::endl;
      
      // ADD THESE LINES for better initial view:
      this->m_out << "# Set up reasonable initial view" << std::endl;
      this->m_out << "cmd.set('auto_zoom', 1)" << std::endl;
      this->m_out << "cmd.set('auto_show_lines', 0)" << std::endl;
    }
      
    template <class Dummy>
    boost::tuple<double, double, double> T_PyMOL_viewer<Dummy>:: 
    get_color_rgb(const std::string& color)const
    {
      if(color.compare("blue") == 0)
    return boost::make_tuple(0., 0., 1.);
      else if(color.compare("red") == 0)
    return boost::make_tuple(1., 0., 0.);
      else if(color.compare("gray") == 0)
    return boost::make_tuple(0.35, 0.35, 0.35);
      else if(color.compare("orange") == 0)
    return boost::make_tuple(1., 0.5, 0.);
      else if(color.compare("yellow") == 0)
    return boost::make_tuple(1., 1., 0.);
      else if(color.compare("tan") == 0)
    return boost::make_tuple(0.5, 0.2, 0.2);
      else if(color.compare("silver") == 0)
    return boost::make_tuple(0.6, 0.6, 0.6);
      else if(color.compare("green") == 0)
    return boost::make_tuple(0., 1., 0.);
      else if(color.compare("white") == 0)
    return boost::make_tuple(1., 1., 1.);
      else if(color.compare("pink") == 0)
    return boost::make_tuple(1., 0.6, 0.6);
      else if(color.compare("cyan") == 0)
    return boost::make_tuple(0.25, 0.75, 0.75);
      else if(color.compare("purple") == 0)
    return boost::make_tuple(0.65, 0., 0.65);
      else if(color.compare("lime") == 0)
    return boost::make_tuple(0.5, 0.9, 0.4);
      else if(color.compare("mauve") == 0)
    return boost::make_tuple(0.9, 0.4, 0.7);
      else if(color.compare("ochre") == 0)
    return boost::make_tuple(0.5, 0.3, 0.);
      else if(color.compare("iceblue") == 0)
    return boost::make_tuple(0.5, 0.5, 0.75);
      else if(color.compare("black") == 0)
    return boost::make_tuple(0., 0., 0.);
      else if(color.compare("yellow2") == 0)
    return boost::make_tuple(0.88, 0.97, 0.02);
      else if(color.compare("yellow3") == 0)
    return boost::make_tuple(0.55, 0.9, 0.02);
      else if(color.compare("green2") == 0)
    return boost::make_tuple(0., 0.9, 0.04);
      else if(color.compare("green3") == 0)
    return boost::make_tuple(0., 0.9, 0.5);
      else if(color.compare("cyan2") == 0)
    return boost::make_tuple(0., 0.88, 1.);
      else if(color.compare("cyan3") == 0)
    return boost::make_tuple(0., 0.76, 1.);
      else if(color.compare("blue2") == 0)
    return boost::make_tuple(0.02, 0.38, 0.67);
      else if(color.compare("blue3") == 0)
    return boost::make_tuple(0.01, 0.04, 0.93);
      else if(color.compare("violet") == 0)
    return boost::make_tuple(0.27, 0., 0.98);
      else if(color.compare("violet2") == 0)
    return boost::make_tuple(0.45, 0., 0.9);
      else if(color.compare("magenta") == 0)
    return boost::make_tuple(0.9, 0., 0.9);
      else if(color.compare("magenta2") == 0)
    return boost::make_tuple(1., 0., 0.66);
      else if(color.compare("red2") == 0)
    return boost::make_tuple(0.98, 0., 0.23);
      else if(color.compare("red3") == 0)
    return boost::make_tuple(0.81, 0., 0.);
      else if(color.compare("orange2") == 0)
    return boost::make_tuple(0.89, 0.35, 0.);
      else if(color.compare("orange3") == 0)
    return boost::make_tuple(0.96, 0.72, 0.);
      else
    return boost::make_tuple(0., 0., 1.);
    }
      
    template <class Dummy> 
    bool T_PyMOL_viewer<Dummy>:: 
    is_transparent(void)const
    {
      return this->m_is_transparent;
    }
      
    template <class Dummy>
    void T_PyMOL_viewer<Dummy>:: 
    set_transparent(bool is_transparent)
    {
      this->m_is_transparent = is_transparent;
    }
      
    template <class Dummy> 
    bool T_PyMOL_viewer<Dummy>:: 
    is_visible(void)const
    {
      return this->m_is_visible;
    }
      
    template <class Dummy>
    void T_PyMOL_viewer<Dummy>:: 
    set_visible(bool is_visible)
    {
      this->m_is_visible = is_visible;
    }

    template <class Dummy> 
    bool T_PyMOL_viewer<Dummy>:: 
    is_cloning(void)const
    {
      return this->m_is_cloning;
    }
      
    template <class Dummy>
    void T_PyMOL_viewer<Dummy>:: 
    set_cloning(bool is_cloning)
    {
      this->m_is_cloning = is_cloning;
    }
      
    template <class Dummy> 
    unsigned T_PyMOL_viewer<Dummy>:: 
    get_vertex_resolution(void)const
    {
      return this->m_vertex_resolution;
    }
      
    template <class Dummy>
    void T_PyMOL_viewer<Dummy>:: 
    set_vertex_resolution(unsigned resolution)
    {
      this->m_vertex_resolution = resolution;
    }
      
    template <class Dummy> 
    unsigned T_PyMOL_viewer<Dummy>:: 
    get_circle_resolution(void)const
    {
      return this->m_circle_resolution;
    }
      
    template <class Dummy>
    void T_PyMOL_viewer<Dummy>:: 
    set_circle_resolution(unsigned resolution)
    {
      this->m_circle_resolution = resolution;
    }
      
    template <class Dummy> 
    double T_PyMOL_viewer<Dummy>:: 
    get_vertex_radius(void)const
    {
      return this->m_vertex_radius;
    }
      
    template <class Dummy> 
    void T_PyMOL_viewer<Dummy>:: 
    set_vertex_radius(double radius)
    {
      this->m_vertex_radius = radius;
    }
      
    template <class Dummy> 
    double T_PyMOL_viewer<Dummy>:: 
    get_edge_radius(void)const
    {
      return this->m_edge_radius;
    }
      
    template <class Dummy>
    void T_PyMOL_viewer<Dummy>:: 
    set_edge_radius(double radius)
    {
      this->m_edge_radius = radius;
    }

    template <class Dummy> 
    double T_PyMOL_viewer<Dummy>:: 
    get_infinite_factor(void)const
    {
      return this->m_infinite_factor;
    }
      
    template <class Dummy> 
    void T_PyMOL_viewer<Dummy>:: 
    set_infinite_factor(double factor)
    {
      this->m_infinite_factor = factor;
    }

    template <class Dummy> 
    void T_PyMOL_viewer<Dummy>::
    make_new_molecule(const std::string& mol_name)
    {
      this->s_mol_id++;
      this->m_molecule_name = mol_name;
      
      if(this->m_is_cloning) 
      {
        // Clone existing molecule (similar to VMD)
        this->m_out << "# Cloning molecule: " << mol_name << std::endl;
      }
      else
      {
        this->m_out << "# New molecule: " << mol_name << std::endl;
      }
      
      // Set default representation and visibility
      if(!this->m_is_visible) 
      {
        this->m_out << "cmd.disable('" << mol_name << "')" << std::endl;
      }
      
      // Set transparency if needed
      if(this->m_is_transparent) 
      {
        this->m_out << "cmd.set('transparency', 0.5, '" << mol_name << "')" << std::endl;
      }
    }

    template <class Dummy> 
    void T_PyMOL_viewer<Dummy>::
    make_add_molecule(const std::string& filename)
    {
      this->m_out << "cmd.load('" << filename << "')" << std::endl;
    }

    template <class Dummy> 
    void T_PyMOL_viewer<Dummy>::
    make_add_molecules_with_index(const std::string& prefix, const std::string& extension, unsigned index)
    {
      this->m_out << "# Loading molecules with index from 1 to " << index << std::endl;
      this->m_out << "for i in range(1, " << index + 1 << "):" << std::endl;
      this->m_out << "    filename = '" << prefix << "' + str(i) + '" << extension << "'" << std::endl;
      this->m_out << "    try:" << std::endl;
      this->m_out << "        cmd.load(filename)" << std::endl;
      this->m_out << "    except:" << std::endl;
      this->m_out << "        pass" << std::endl;
    }
      
    template <class Dummy> 
    void T_PyMOL_viewer<Dummy>:: 
    add_new_representation(void)
    {
    }
      
    template <class Dummy> 
    void T_PyMOL_viewer<Dummy>:: 
    delete_first_representation(void)
    {
    }
      
    template <class Dummy>
    void T_PyMOL_viewer<Dummy>:: 
    set_representation(const std::string& rep)
    {
      // Map common representations to PyMOL equivalents
      if(rep.compare("vdw") == 0)
        this->m_out << "cmd.show(\"spheres\", '" << this->m_molecule_name << "')" << std::endl;
      else if(rep.compare("cartoon") == 0)
        this->m_out << "cmd.show(\"cartoon\", '" << this->m_molecule_name << "')" << std::endl;
      else if(rep.compare("stick") == 0 || rep.compare("sticks") == 0)
        this->m_out << "cmd.show(\"sticks\", '" << this->m_molecule_name << "')" << std::endl;
      else if(rep.compare("ribbon") == 0 || rep.compare("NewRibbons") == 0)  // FIXED: Map NewRibbons to ribbon
        this->m_out << "cmd.show(\"ribbon\", '" << this->m_molecule_name << "')" << std::endl;
      else if(rep.compare("lines") == 0 || rep.compare("wire") == 0)
        this->m_out << "cmd.show(\"lines\", '" << this->m_molecule_name << "')" << std::endl;
      else if(rep.compare("licorice") == 0)
        this->m_out << "cmd.show(\"licorice\", '" << this->m_molecule_name << "')" << std::endl;
      else if(rep.compare("surface") == 0)
        this->m_out << "cmd.show(\"surface\", '" << this->m_molecule_name << "')" << std::endl;
      else if(rep.compare("mesh") == 0)
        this->m_out << "cmd.show(\"mesh\", '" << this->m_molecule_name << "')" << std::endl;
      else if(rep.compare("dots") == 0)
        this->m_out << "cmd.show(\"dots\", '" << this->m_molecule_name << "')" << std::endl;
      else if(rep.compare("spheres") == 0)
        this->m_out << "cmd.show(\"spheres\", '" << this->m_molecule_name << "')" << std::endl;
      else if(rep.compare("nonbonded") == 0 || rep.compare("nb_spheres") == 0)
        this->m_out << "cmd.show(\"nb_spheres\", '" << this->m_molecule_name << "')" << std::endl;
      else
      {
        // Default fallback - use cartoon for unknown representations
        this->m_out << "# Warning: Unknown representation '" << rep << "', using cartoon instead" << std::endl;
        this->m_out << "cmd.show(\"cartoon\", '" << this->m_molecule_name << "')" << std::endl;
      }
    }
      
    template <class Dummy> 
    void T_PyMOL_viewer<Dummy>::
    set_color(const std::string& color)
    {
      // FIXED: Use cmd instead of pymol.cmd and create safe selection names
      std::string safe_name = this->make_safe_name(this->m_molecule_name);
      this->m_out << "cmd.color(\"" << color << "\", '" << safe_name << "')" << std::endl;
      this->m_default_color = this->get_color_rgb(color);
    }
      
    template <class Dummy> 
    void T_PyMOL_viewer<Dummy>::
    set_color(std::size_t color_id)
    {
      std::string color = "";
      switch(color_id % 33)
    {
    case 0 : color = "blue"; break;
    case 1 : color = "red"; break;
    case 2 : color = "gray"; break;
    case 3 : color = "orange"; break;
    case 4 : color = "yellow"; break;
    case 5 : color = "tan"; break;
    case 6 : color = "silver"; break;
    case 7 : color = "green"; break;
    case 8 : color = "white"; break;
    case 9 : color = "pink"; break;
    case 10 : color = "cyan"; break;
    case 11 : color = "purple"; break;
    case 12 : color = "lime"; break;
    case 13 : color = "mauve"; break;
    case 14 : color = "ochre"; break;
    case 15 : color = "iceblue"; break;
    case 16 : color = "black"; break;
    case 17 : color = "yellow2"; break;
    case 18 : color = "yellow3"; break;
    case 19 : color = "green2"; break;
    case 20 : color = "green3"; break;
    case 21 : color = "cyan2"; break;
    case 22 : color = "cyan3"; break;
    case 23 : color = "blue2"; break;
    case 24 : color = "blue3"; break;
    case 25 : color = "violet"; break;
    case 26 : color = "violet2"; break;
    case 27 : color = "magenta"; break;
    case 28 : color = "magenta2"; break;
    case 29 : color = "red2"; break;
    case 30 : color = "red3"; break;
    case 31 : color = "orange2"; break;
    case 32 : color = "orange3"; break;
    }
      // FIXED: Use cmd instead of pymol.cmd and create safe selection names
      std::string safe_name = this->make_safe_name(this->m_molecule_name);
      this->m_out << "cmd.color(\"" << color << "\", '" << safe_name << "')" << std::endl;
      this->m_default_color = this->get_color_rgb(color);
    }

    template <class Dummy> 
    const boost::tuple<double, double, double>& T_PyMOL_viewer<Dummy>::
    get_default_color(void)const
    {
      return this->m_default_color;
    }
      
    template <class Dummy>
    void T_PyMOL_viewer<Dummy>::
    set_graphics_color(const std::string& color)
    {
      this->m_default_color = this->get_color_rgb(color);
    }
      
    template <class Dummy> 
    void T_PyMOL_viewer<Dummy>::
    set_graphics_transparent(bool is_transparent)
    {
    }
      
    template <class Dummy> 
    void T_PyMOL_viewer<Dummy>::
    set_top_molecule(const std::string& mol_name)
    {
    }
      
    template <class Dummy> 
    void T_PyMOL_viewer<Dummy>::
    finalize_molecule(void)
    {
      this->m_out << "if cgolist:" << std::endl;
      this->m_out << "    cmd.load_cgo(cgolist, '" << this->m_molecule_name << "', 1)" << std::endl;
      this->m_out << "    cgolist = []" << std::endl;
      
      // Process any stored text labels
      this->m_out << "if '_all_text_labels' in globals():" << std::endl;
      this->m_out << "    for i, (text, pos) in enumerate(_all_text_labels):" << std::endl;
      this->m_out << "        label_name = '" << this->m_molecule_name << "_label_' + str(i)" << std::endl;
      this->m_out << "        cmd.pseudoatom(label_name, pos=pos)" << std::endl;
      this->m_out << "        cmd.label(label_name, '\"' + text + '\"')" << std::endl;
      this->m_out << "        cmd.hide('spheres', label_name)" << std::endl;
      this->m_out << "        cmd.show('labels', label_name)" << std::endl;
      this->m_out << "        cmd.set('label_size', 14, label_name)" << std::endl;
      this->m_out << "        cmd.set('label_color', 'black', label_name)" << std::endl;
      this->m_out << "    if len(_all_text_labels) > 0:" << std::endl;
      this->m_out << "        group_name = '" << this->m_molecule_name << "_group'" << std::endl;
      this->m_out << "        cmd.group(group_name)" << std::endl;  // Create empty group first
      this->m_out << "        cmd.group(group_name, '" << this->m_molecule_name << "')" << std::endl;  // Add CGO to group
      this->m_out << "        for i in range(len(_all_text_labels)):" << std::endl;
      this->m_out << "            label_name = '" << this->m_molecule_name << "_label_' + str(i)" << std::endl;
      this->m_out << "            cmd.group(group_name, label_name)" << std::endl;  // Add each label to group
      this->m_out << "    _all_text_labels = []" << std::endl;
      
      // Set up optimal view
      this->m_out << std::endl << "# Set up optimal molecular view" << std::endl;
      this->m_out << "cmd.zoom('all', buffer=1.5)" << std::endl;
      this->m_out << "cmd.orient('all')" << std::endl;
      this->m_out << "cmd.center('all')" << std::endl;
      this->m_out << "cmd.set('auto_zoom', 0)" << std::endl;
      this->m_out << "cmd.refresh()" << std::endl;
    }

  }//end namespace IO

}//end namespace SBL

#endif
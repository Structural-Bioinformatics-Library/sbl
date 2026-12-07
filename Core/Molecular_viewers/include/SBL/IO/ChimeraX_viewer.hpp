// Copyright (c) 2008-2026 Inria Sophia Antipolis - Méditerranée (France).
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
//                 Sikao Guo
// Contact       : sbl-contact@inria.fr
//
#ifndef _SBL_IO_CHIMERAX_VIEWER_HPP_
#define _SBL_IO_CHIMERAX_VIEWER_HPP_

/** \file ChimeraX_viewer.hpp
   \brief Viewer writing ChimeraX Python scripts.
   \details
   <b>Namespace</b>: IO\n

   <b>Dependency level</b>: 1\n

   <b>Dependency list</b>:

   \li SBL/IO/Molecular_view.hpp

   <b>External Dependency list</b> :

   The generated file is a Python script for UCSF ChimeraX, opened with
   <tt>open file.py</tt> (ChimeraX runs it with the variable <tt>session</tt> defined).
   Geometric primitives are accumulated as BILD commands in the Python list
   <tt>_sbl_bild</tt> and turned into one ChimeraX model per SBL molecule when
   the molecule is finalized; text labels become 3D labels on invisible markers.
   Atoms viewed into a molecule are recorded as (chain, residue number, insertion code, atom name)
   keys; when the molecule is finalized they are matched against the structures open in ChimeraX,
   named after the molecule (<tt>name frozen</tt>), and become the target of the following
   set_representation / set_color calls (as the VMD viewer does with its atom selections).
*/

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#include <algorithm>
#include <cstdio>
#include <sstream>
#include <string>

#ifndef _SBL_IO_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Molecular_view.hpp>
#endif

#ifndef _BOOST_TUPLE_TUPLE_HPP_
#define _BOOST_TUPLE_TUPLE_HPP_
#include <boost/tuple/tuple.hpp>
#endif

#include <boost/tuple/tuple_comparison.hpp>

namespace SBL
{

  namespace IO
  {

    //List of classes
    template <class Dummy> class T_ChimeraX_viewer;
    class ChimeraX_viewer;

    /**
       \sbl_add_package_internal_class{Molecular_viewers,
       \class T_ChimeraX_viewer

       \brief  Viewer writing ChimeraX Python scripts.

       \details Constructed with an output stream\, it uses the output
       stream operator for writing in a file the corresponding objects
       as a ChimeraX Python script. For each object passed to the operator\, the
       Molecular_view method or struct should be defined.
       }
    */
    template <class Dummy = void>
    class T_ChimeraX_viewer
    {

    public:

      typedef T_ChimeraX_viewer<Dummy> Self;

      //! \name Attributes
      //! @{

    private:

      //! Output stream where to write.
      std::ostream&   m_out;

      //! Index of molecules in the file (one per object to view).
      static unsigned s_mol_id;

      //! Current color for geometric objects (default is blue).
      boost::tuple<double, double, double> m_default_color;

      //! Color of the last .color command written in the BILD buffer (negative: none yet).
      boost::tuple<double, double, double> m_emitted_color;

      //! Transparency of the last .transparency command written in the BILD buffer (negative: none yet).
      double          m_emitted_transparency;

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

      //! Name of the current molecule.
      std::string     m_molecule_name;

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:

      //! Constructor initializing the output stream (default is standard output).
      inline T_ChimeraX_viewer(std::ostream& out = std::cout);

      //! @}
      //! \name Parameters
      //! @{

    public:

      //! \brief Returns the RGB values associated to a given color name.
      //! \details If the string does not represent a known color, it returns blue.
      inline boost::tuple<double, double, double> get_color_rgb(const std::string& color)const;

      //! Returns the color name associated to an index (cycling through 33 colors, as for PyMOL and VMD).
      inline std::string get_color_name(std::size_t color_id)const;

      //! Hexadecimal ChimeraX color (#rrggbb) of a given color name.
      inline std::string get_color_hex(const std::string& color)const;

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

      //! Name of the current molecule.
      inline const std::string& get_molecule_name(void)const;

      //! @}
      //! \name Viewings
      //! @{

    public:

      //! Starts a new molecule (one ChimeraX model holding the geometry that follows).
      inline void make_new_molecule(const std::string& mol_name);

      //! Opens a structure file in ChimeraX; it becomes the current structure.
      inline void make_add_molecule(const std::string& filename);

      //! Opens the structure files prefix1extension, ..., prefix{index}extension.
      inline void make_add_molecules_with_index(const std::string& prefix, const std::string& extension, unsigned index);

      //! No-op (ChimeraX displays several styles at once).
      inline void add_new_representation(void);

      //! No-op (ChimeraX displays several styles at once).
      inline void delete_first_representation(void);

      //! Sets the display style of the current structure.
      inline void set_representation(const std::string& rep);

      //! Colors the current structure, and uses the color for the geometry that follows.
      inline void set_color(const std::string& color);

      //! Colors the current structure, and uses the color for the geometry that follows.
      inline void set_color(std::size_t color_id);

      //! Gets the color used for the geometry.
      inline const boost::tuple<double, double, double>& get_default_color(void)const;

      //! Sets the color of the geometry that follows.
      inline void set_graphics_color(const std::string& color);

      //! Sets the type of material to use (opaque or transparent) for the geometry that follows.
      inline void set_graphics_transparent(bool is_transparent);

      //! No-op (kept for interface compatibility with VMD and PyMOL viewers).
      inline void set_top_molecule(const std::string& mol_name);

      //! Creates the ChimeraX model of the current molecule from the geometry written so far.
      inline void finalize_molecule(void);

      //! @}
      //! \name Primitives (used by the Molecular_view specializations)
      //! @{

    public:

      //! Adds a sphere to the current molecule.
      inline void add_sphere(double x, double y, double z, double r);

      //! Adds a cylinder to the current molecule.
      inline void add_cylinder(double x1, double y1, double z1, double x2, double y2, double z2, double r);

      //! Adds a triangle to the current molecule.
      inline void add_triangle(double x1, double y1, double z1, double x2, double y2, double z2, double x3, double y3, double z3);

      //! Adds a 3D text label to the current molecule.
      inline void add_label(const std::string& text, double x, double y, double z);

      //! Adds an atom (or a whole residue if the atom name is empty) to the atoms of the current molecule.
      template <class ChainId, class ResidueNumber, class InsertionCode>
      inline void add_to_selection(const ChainId& chain, const ResidueNumber& residue_number,
                                   const InsertionCode& insertion_code, const std::string& atom_name = std::string());

      //! Sets the radius of the atoms with a given element and name in the loaded structures (applied when the molecule is flushed).
      inline void set_atom_radius(const std::string& element, const std::string& atom_name, double radius);

      //! Escapes a string so that it can be written inside a single-quoted Python string.
      static inline std::string python_escape(const std::string& str);

    private:

      inline void emit_graphics_state(void);

      //! @}
      //! \name Output Stream Operators
      //! @{

    public:

      //! Creates a new molecule and views the input object with its input name.
      template <class ViewableObject>
      friend inline Self& operator<<(Self& viewer, std::pair<const char*, ViewableObject> object)
      {
        viewer.make_new_molecule(object.first);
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
        viewer.make_new_molecule(object.first);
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

    };//end class T_ChimeraX_viewer;


    /**
       \sbl_add_package_main_class{Molecular_viewers, ChimeraX_viewer,
       Viewer writing ChimeraX Python scripts.,

       \details Constructed with an output stream\, it uses the output
       stream operator for writing in a file the corresponding objects
       as a ChimeraX Python script (open it in ChimeraX with <tt>open file.py</tt>).
       For each object passed to the operator\, the Molecular_view method or struct should be defined.
       }
    */
    class ChimeraX_viewer : public T_ChimeraX_viewer<>
    {
    public:
      typedef T_ChimeraX_viewer<> Base;
      inline ChimeraX_viewer(std::ostream& out = std::cout)
        : Base(out)
      {
      }
    };//end class ChimeraX_viewer

    //Implementation

    template <class Dummy>
    unsigned T_ChimeraX_viewer<Dummy>::s_mol_id = 0;

    template <class Dummy>
    T_ChimeraX_viewer<Dummy>::
    T_ChimeraX_viewer(std::ostream& out)
      : m_out(out),
        m_default_color(boost::make_tuple(0., 0., 1.)),
        m_emitted_color(boost::make_tuple(-1., -1., -1.)),
        m_emitted_transparency(-1.),
        m_is_transparent(false),
        m_is_visible(true),
        m_is_cloning(false),
        m_vertex_resolution(20),
        m_circle_resolution(20),
        m_vertex_radius(0.05),
        m_edge_radius(0.05),
        m_infinite_factor(10),
        m_molecule_name("SBL")
    {
      this->m_out << R"SBLPY(# ChimeraX script written by the Structural Bioinformatics Library (SBL).
# Open it in UCSF ChimeraX with:  open <this_file>.py
# Atom-based groups refer to the structures already open in ChimeraX (or opened by this script).
from chimerax.core.commands import run as _sbl_run

_sbl_bild = []       # BILD commands of the current molecule
_sbl_labels = []     # (text, (x, y, z)) of the current molecule
_sbl_radii = {}      # (element, atom name) -> radius
_sbl_sel = []        # (chain, residue number, insertion code, atom name or None)
_sbl_target = False  # False: nothing, None: structures in _sbl_current, else: an Atoms collection
_sbl_current = ''    # specification of the structures opened last ('' means all)

def _sbl_open(path):
    global _sbl_current, _sbl_target
    models = _sbl_run(session, 'open "%s"' % path, log=False)
    if models:
        _sbl_current = ' '.join('#' + m.id_string for m in models)
        _sbl_target = None
    return models

def _sbl_selected_atoms():
    from chimerax.atomic import all_atoms
    import numpy
    atoms = all_atoms(session)
    keys = set(_sbl_sel)
    if not keys or len(atoms) == 0:
        return atoms.filter(numpy.zeros(len(atoms), bool))
    residues = atoms.residues
    mask = numpy.fromiter(
        (((c.strip(), int(n), i.strip(), a) in keys) or ((c.strip(), int(n), i.strip(), None) in keys)
         for c, n, i, a in zip(residues.chain_ids, residues.numbers, residues.insertion_codes, atoms.names)),
        bool, len(atoms))
    return atoms.filter(mask)

def _sbl_style(rep):
    if _sbl_target is False:
        return
    if _sbl_target is None:
        spec = _sbl_current
        cmds = {'sphere': 'show %s atoms; style %s sphere', 'stick': 'show %s atoms; style %s stick',
                'ball': 'show %s atoms; style %s ball', 'cartoon': 'cartoon %s', 'surface': 'surface %s',
                'mesh': 'surface %s; surface style %s mesh', 'dot': 'surface %s; surface style %s dot'}
        _sbl_run(session, cmds[rep].replace('%s', spec), log=False)
        return
    from chimerax.atomic import Atom
    atoms = _sbl_target
    if len(atoms) == 0:
        return
    if rep in ('sphere', 'stick', 'ball'):
        atoms.displays = True
        atoms.draw_modes = {'sphere': Atom.SPHERE_STYLE, 'stick': Atom.STICK_STYLE, 'ball': Atom.BALL_STYLE}[rep]
    elif rep == 'cartoon':
        atoms.unique_residues.ribbon_displays = True
    else:
        from chimerax.surface import surface
        surfs = surface(session, atoms)
        if rep in ('mesh', 'dot'):
            for srf in surfs:
                srf.display_style = srf.Mesh if rep == 'mesh' else srf.Dot

def _sbl_color(rgb):
    if _sbl_target is False:
        return
    if _sbl_target is None:
        _sbl_run(session, 'color %s rgb(%d,%d,%d)' % ((_sbl_current,) + tuple(int(255 * c + 0.5) for c in rgb)), log=False)
        return
    import numpy
    atoms = _sbl_target
    if len(atoms) == 0:
        return
    rgba = numpy.array([int(255 * c + 0.5) for c in rgb] + [255], numpy.uint8)
    atoms.colors = numpy.tile(rgba, (len(atoms), 1))
    residues = atoms.unique_residues
    residues.ribbon_colors = numpy.tile(rgba, (len(residues), 1))

def _sbl_flush(name, visible=True):
    global _sbl_bild, _sbl_labels, _sbl_radii, _sbl_sel, _sbl_target
    created = []
    if _sbl_radii:
        from chimerax.atomic import all_atoms
        atoms = all_atoms(session)
        for (element, atom_name), radius in _sbl_radii.items():
            mask = (atoms.element_names == element) & (atoms.names == atom_name)
            atoms.filter(mask).radii = radius
        _sbl_radii = {}
    if _sbl_sel:
        _sbl_target = _sbl_selected_atoms()
        _sbl_sel = []
        if len(_sbl_target) > 0:
            import re
            from chimerax.core.commands import register_selector
            from chimerax.core.objects import Objects
            selector = re.sub(r'\W', '_', name)
            if not selector[:1].isalpha():
                selector = 'sbl_' + selector
            register_selector(selector, Objects(atoms=_sbl_target), session.logger, user=True)
            if not visible:
                _sbl_target.displays = False
    if _sbl_bild:
        import io
        from chimerax.bild.bild import read_bild
        models, _ = read_bild(session, io.BytesIO('\n'.join(_sbl_bild).encode('utf-8')), name)
        session.models.add(models)
        created.extend(models)
        _sbl_bild = []
    if _sbl_labels:
        from chimerax.markers import MarkerSet
        from chimerax.label.label3d import label
        from chimerax.core.objects import Objects
        from chimerax.atomic import Atoms
        ms = MarkerSet(session, name + ' labels')
        session.models.add([ms])
        for text, xyz in _sbl_labels:
            m = ms.create_marker(xyz, (0, 0, 0, 255), 0.01)
            label(session, Objects(atoms=Atoms([m])), 'atoms', text=text, color='black')
        created.append(ms)
        _sbl_labels = []
    if not visible:
        for m in created:
            m.display = False
    return created

)SBLPY";
    }

    template <class Dummy>
    boost::tuple<double, double, double> T_ChimeraX_viewer<Dummy>::
    get_color_rgb(const std::string& color)const
    {
      if(color.compare("blue") == 0) return boost::make_tuple(0., 0., 1.);
      else if(color.compare("red") == 0) return boost::make_tuple(1., 0., 0.);
      else if(color.compare("gray") == 0 || color.compare("grey") == 0) return boost::make_tuple(0.35, 0.35, 0.35);
      else if(color.compare("orange") == 0) return boost::make_tuple(1., 0.5, 0.);
      else if(color.compare("yellow") == 0) return boost::make_tuple(1., 1., 0.);
      else if(color.compare("tan") == 0) return boost::make_tuple(0.5, 0.2, 0.2);
      else if(color.compare("silver") == 0) return boost::make_tuple(0.6, 0.6, 0.6);
      else if(color.compare("green") == 0) return boost::make_tuple(0., 1., 0.);
      else if(color.compare("white") == 0) return boost::make_tuple(1., 1., 1.);
      else if(color.compare("pink") == 0) return boost::make_tuple(1., 0.6, 0.6);
      else if(color.compare("cyan") == 0) return boost::make_tuple(0.25, 0.75, 0.75);
      else if(color.compare("purple") == 0) return boost::make_tuple(0.65, 0., 0.65);
      else if(color.compare("lime") == 0) return boost::make_tuple(0.5, 0.9, 0.4);
      else if(color.compare("mauve") == 0) return boost::make_tuple(0.9, 0.4, 0.7);
      else if(color.compare("ochre") == 0) return boost::make_tuple(0.5, 0.3, 0.);
      else if(color.compare("iceblue") == 0) return boost::make_tuple(0.5, 0.5, 0.75);
      else if(color.compare("black") == 0) return boost::make_tuple(0., 0., 0.);
      else if(color.compare("yellow2") == 0) return boost::make_tuple(0.88, 0.97, 0.02);
      else if(color.compare("yellow3") == 0) return boost::make_tuple(0.55, 0.9, 0.02);
      else if(color.compare("green2") == 0) return boost::make_tuple(0., 0.9, 0.04);
      else if(color.compare("green3") == 0) return boost::make_tuple(0., 0.9, 0.5);
      else if(color.compare("cyan2") == 0) return boost::make_tuple(0., 0.88, 1.);
      else if(color.compare("cyan3") == 0) return boost::make_tuple(0., 0.76, 1.);
      else if(color.compare("blue2") == 0) return boost::make_tuple(0.02, 0.38, 0.67);
      else if(color.compare("blue3") == 0) return boost::make_tuple(0.01, 0.04, 0.93);
      else if(color.compare("violet") == 0) return boost::make_tuple(0.27, 0., 0.98);
      else if(color.compare("violet2") == 0) return boost::make_tuple(0.45, 0., 0.9);
      else if(color.compare("magenta") == 0) return boost::make_tuple(0.9, 0., 0.9);
      else if(color.compare("magenta2") == 0) return boost::make_tuple(1., 0., 0.66);
      else if(color.compare("red2") == 0) return boost::make_tuple(0.98, 0., 0.23);
      else if(color.compare("red3") == 0) return boost::make_tuple(0.81, 0., 0.);
      else if(color.compare("orange2") == 0) return boost::make_tuple(0.89, 0.35, 0.);
      else if(color.compare("orange3") == 0) return boost::make_tuple(0.96, 0.72, 0.);
      else return boost::make_tuple(0., 0., 1.);
    }

    template <class Dummy>
    std::string T_ChimeraX_viewer<Dummy>::
    get_color_name(std::size_t color_id)const
    {
      static const char* names[33] = {
        "blue", "red", "gray", "orange", "yellow", "tan", "silver", "green", "white", "pink", "cyan",
        "purple", "lime", "mauve", "ochre", "iceblue", "black", "yellow2", "yellow3", "green2", "green3",
        "cyan2", "cyan3", "blue2", "blue3", "violet", "violet2", "magenta", "magenta2", "red2", "red3",
        "orange2", "orange3"};
      return names[color_id % 33];
    }

    template <class Dummy>
    std::string T_ChimeraX_viewer<Dummy>::
    get_color_hex(const std::string& color)const
    {
      boost::tuple<double, double, double> rgb = this->get_color_rgb(color);
      char buffer[8];
      std::snprintf(buffer, sizeof(buffer), "#%02x%02x%02x",
                    (int)(rgb.template get<0>() * 255. + 0.5),
                    (int)(rgb.template get<1>() * 255. + 0.5),
                    (int)(rgb.template get<2>() * 255. + 0.5));
      return std::string(buffer);
    }

    template <class Dummy>
    bool T_ChimeraX_viewer<Dummy>::is_transparent(void)const { return this->m_is_transparent; }

    template <class Dummy>
    void T_ChimeraX_viewer<Dummy>::set_transparent(bool is_transparent) { this->m_is_transparent = is_transparent; }

    template <class Dummy>
    bool T_ChimeraX_viewer<Dummy>::is_visible(void)const { return this->m_is_visible; }

    template <class Dummy>
    void T_ChimeraX_viewer<Dummy>::set_visible(bool is_visible) { this->m_is_visible = is_visible; }

    template <class Dummy>
    bool T_ChimeraX_viewer<Dummy>::is_cloning(void)const { return this->m_is_cloning; }

    template <class Dummy>
    void T_ChimeraX_viewer<Dummy>::set_cloning(bool is_cloning) { this->m_is_cloning = is_cloning; }

    template <class Dummy>
    unsigned T_ChimeraX_viewer<Dummy>::get_vertex_resolution(void)const { return this->m_vertex_resolution; }

    template <class Dummy>
    void T_ChimeraX_viewer<Dummy>::set_vertex_resolution(unsigned resolution) { this->m_vertex_resolution = resolution; }

    template <class Dummy>
    unsigned T_ChimeraX_viewer<Dummy>::get_circle_resolution(void)const { return this->m_circle_resolution; }

    template <class Dummy>
    void T_ChimeraX_viewer<Dummy>::set_circle_resolution(unsigned resolution) { this->m_circle_resolution = resolution; }

    template <class Dummy>
    double T_ChimeraX_viewer<Dummy>::get_vertex_radius(void)const { return this->m_vertex_radius; }

    template <class Dummy>
    void T_ChimeraX_viewer<Dummy>::set_vertex_radius(double radius) { this->m_vertex_radius = radius; }

    template <class Dummy>
    double T_ChimeraX_viewer<Dummy>::get_edge_radius(void)const { return this->m_edge_radius; }

    template <class Dummy>
    void T_ChimeraX_viewer<Dummy>::set_edge_radius(double radius) { this->m_edge_radius = radius; }

    template <class Dummy>
    double T_ChimeraX_viewer<Dummy>::get_infinite_factor(void)const { return this->m_infinite_factor; }

    template <class Dummy>
    void T_ChimeraX_viewer<Dummy>::set_infinite_factor(double factor) { this->m_infinite_factor = factor; }

    template <class Dummy>
    const std::string& T_ChimeraX_viewer<Dummy>::get_molecule_name(void)const { return this->m_molecule_name; }

    template <class Dummy>
    template <class ChainId, class ResidueNumber, class InsertionCode>
    void T_ChimeraX_viewer<Dummy>::
    add_to_selection(const ChainId& chain, const ResidueNumber& residue_number,
                     const InsertionCode& insertion_code, const std::string& atom_name)
    {
      std::ostringstream chain_str, ins_str;
      chain_str << chain;
      ins_str << insertion_code;
      std::string c = chain_str.str(), ins = ins_str.str();
      c.erase(std::remove(c.begin(), c.end(), ' '), c.end());
      ins.erase(std::remove(ins.begin(), ins.end(), ' '), ins.end());
      this->m_out << "_sbl_sel.append(('" << python_escape(c) << "', " << residue_number << ", '" << python_escape(ins) << "', ";
      if(atom_name.empty())
        this->m_out << "None))\n";
      else
        this->m_out << "'" << python_escape(atom_name) << "'))\n";
    }

    template <class Dummy>
    void T_ChimeraX_viewer<Dummy>::
    set_atom_radius(const std::string& element, const std::string& atom_name, double radius)
    {
      this->m_out << "_sbl_radii[('" << python_escape(element) << "', '" << python_escape(atom_name) << "')] = " << radius << "\n";
    }

    template <class Dummy>
    std::string T_ChimeraX_viewer<Dummy>::
    python_escape(const std::string& str)
    {
      std::string res;
      for(std::size_t i = 0; i < str.size(); i++)
        {
          if(str[i] == '\\' || str[i] == '\'')
            res += '\\';
          if(str[i] == '\n')
            res += "\\n";
          else
            res += str[i];
        }
      return res;
    }

    template <class Dummy>
    void T_ChimeraX_viewer<Dummy>::
    make_new_molecule(const std::string& mol_name)
    {
      // Geometry still pending belongs to the previous molecule.
      this->m_out << "_sbl_flush('" << python_escape(this->m_molecule_name) << "')\n";
      this->s_mol_id++;
      this->m_molecule_name = mol_name;
      this->m_emitted_color = boost::make_tuple(-1., -1., -1.);
      this->m_emitted_transparency = -1.;
      this->m_out << "# New molecule: " << mol_name << "\n";
      this->m_out << "_sbl_target = False\n";
    }

    template <class Dummy>
    void T_ChimeraX_viewer<Dummy>::
    make_add_molecule(const std::string& filename)
    {
      this->m_out << "_sbl_open('" << python_escape(filename) << "')\n";
    }

    template <class Dummy>
    void T_ChimeraX_viewer<Dummy>::
    make_add_molecules_with_index(const std::string& prefix, const std::string& extension, unsigned index)
    {
      this->m_out << "import os as _sbl_os\n";
      this->m_out << "for _sbl_i in range(1, " << index + 1 << "):\n";
      this->m_out << "    _sbl_f = '" << python_escape(prefix) << "' + str(_sbl_i) + '" << python_escape(extension) << "'\n";
      this->m_out << "    if _sbl_os.path.exists(_sbl_f):\n";
      this->m_out << "        _sbl_open(_sbl_f)\n";
    }

    template <class Dummy>
    void T_ChimeraX_viewer<Dummy>::add_new_representation(void) {}

    template <class Dummy>
    void T_ChimeraX_viewer<Dummy>::delete_first_representation(void) {}

    template <class Dummy>
    void T_ChimeraX_viewer<Dummy>::
    set_representation(const std::string& rep)
    {
      std::string style;
      if(rep == "vdw" || rep == "VDW" || rep == "spheres" || rep == "sphere" || rep == "nonbonded" || rep == "nb_spheres")
        style = "sphere";
      else if(rep == "cartoon" || rep == "NewCartoon" || rep == "ribbon" || rep == "NewRibbons")
        style = "cartoon";
      else if(rep == "stick" || rep == "sticks" || rep == "licorice" || rep == "Licorice" || rep == "lines" || rep == "wire" || rep == "Lines")
        style = "stick";
      else if(rep == "surface" || rep == "Surf" || rep == "MSMS" || rep == "QuickSurf")
        style = "surface";
      else if(rep == "mesh")
        style = "mesh";
      else if(rep == "dots" || rep == "Points")
        style = "dot";
      else if(rep == "ball" || rep == "CPK")
        style = "ball";
      else
        {
          this->m_out << "# Unknown representation '" << rep << "': using cartoon\n";
          style = "cartoon";
        }
      this->m_out << "_sbl_style('" << style << "')\n";
    }

    template <class Dummy>
    void T_ChimeraX_viewer<Dummy>::
    set_color(const std::string& color)
    {
      this->m_default_color = this->get_color_rgb(color);
      this->m_out << "_sbl_color((" << this->m_default_color.template get<0>() << ", "
                  << this->m_default_color.template get<1>() << ", " << this->m_default_color.template get<2>() << "))\n";
    }

    template <class Dummy>
    void T_ChimeraX_viewer<Dummy>::
    set_color(std::size_t color_id)
    {
      this->set_color(this->get_color_name(color_id));
    }

    template <class Dummy>
    const boost::tuple<double, double, double>& T_ChimeraX_viewer<Dummy>::
    get_default_color(void)const
    {
      return this->m_default_color;
    }

    template <class Dummy>
    void T_ChimeraX_viewer<Dummy>::
    set_graphics_color(const std::string& color)
    {
      this->m_default_color = this->get_color_rgb(color);
    }

    template <class Dummy>
    void T_ChimeraX_viewer<Dummy>::
    set_graphics_transparent(bool is_transparent)
    {
      this->m_is_transparent = is_transparent;
    }

    template <class Dummy>
    void T_ChimeraX_viewer<Dummy>::set_top_molecule(const std::string&) {}

    template <class Dummy>
    void T_ChimeraX_viewer<Dummy>::
    emit_graphics_state(void)
    {
      if(this->m_emitted_color != this->m_default_color)
        {
          this->m_out << "_sbl_bild.append('.color " << this->m_default_color.template get<0>() << " "
                      << this->m_default_color.template get<1>() << " " << this->m_default_color.template get<2>() << "')\n";
          this->m_emitted_color = this->m_default_color;
        }
      double transparency = this->m_is_transparent ? 0.5 : 0.;
      if(this->m_emitted_transparency != transparency)
        {
          this->m_out << "_sbl_bild.append('.transparency " << transparency << "')\n";
          this->m_emitted_transparency = transparency;
        }
    }

    template <class Dummy>
    void T_ChimeraX_viewer<Dummy>::
    add_sphere(double x, double y, double z, double r)
    {
      this->emit_graphics_state();
      this->m_out << "_sbl_bild.append('.sphere " << x << " " << y << " " << z << " " << r << "')\n";
    }

    template <class Dummy>
    void T_ChimeraX_viewer<Dummy>::
    add_cylinder(double x1, double y1, double z1, double x2, double y2, double z2, double r)
    {
      this->emit_graphics_state();
      this->m_out << "_sbl_bild.append('.cylinder " << x1 << " " << y1 << " " << z1 << " "
                  << x2 << " " << y2 << " " << z2 << " " << r << " open')\n";
    }

    template <class Dummy>
    void T_ChimeraX_viewer<Dummy>::
    add_triangle(double x1, double y1, double z1, double x2, double y2, double z2, double x3, double y3, double z3)
    {
      this->emit_graphics_state();
      this->m_out << "_sbl_bild.append('.polygon " << x1 << " " << y1 << " " << z1 << " "
                  << x2 << " " << y2 << " " << z2 << " " << x3 << " " << y3 << " " << z3 << "')\n";
    }

    template <class Dummy>
    void T_ChimeraX_viewer<Dummy>::
    add_label(const std::string& text, double x, double y, double z)
    {
      this->m_out << "_sbl_labels.append(('" << python_escape(text) << "', (" << x << ", " << y << ", " << z << ")))\n";
    }

    template <class Dummy>
    void T_ChimeraX_viewer<Dummy>::
    finalize_molecule(void)
    {
      this->m_out << "_sbl_flush('" << python_escape(this->m_molecule_name) << "', visible="
                  << (this->m_is_visible ? "True" : "False") << ")\n";
      this->m_emitted_color = boost::make_tuple(-1., -1., -1.);
      this->m_emitted_transparency = -1.;
      this->m_out << "_sbl_run(session, 'view', log=False)\n";
    }

  }//end namespace IO

}//end namespace SBL

#endif

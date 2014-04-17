#ifndef _SPACE_FILLING_MODEL_COARSE_GRAINING_WRITER_VMD_HPP_
#define _SPACE_FILLING_MODEL_COARSE_GRAINING_WRITER_VMD_HPP_

/**
\file Space_filling_model_coarse_graining_writer_vmd.hpp

\brief Writer for visualization state scripts for VMD.

\author Palak Dalal and Tom Dreyfus

 */

#ifndef _STL_STRING_
#define _STL_STRING_
#include <string>
#endif

#ifndef _BOOST_FORMAT_HPP_
#define _BOOST_FORMAT_HPP_
#include <boost/format.hpp>
#endif

#ifndef _CGAL_UTILITY_H_
#define _CGAL_UTILITY_H_
#include <CGAL/utility.h>
#endif



//List of classes
template <class Dummy>  class T_Space_filling_model_coarse_graining_writer_vmd;
class Space_filling_model_coarse_graining_writer_vmd;

/**
   \addPackageInternalComponent{Space_filling_model_coarse_graining_writer_vmd, 

   \class T_Space_filling_model_coarse_graining_writer_vmd

   \brief  Writer for visualization state scripts for VMD.

   }
*/
template <class Dummy = void>
class  T_Space_filling_model_coarse_graining_writer_vmd
{

  //////////////
  //Attributes
  //////////////

protected:

  static int mol_id;

  //////////////
  //////////////
  //UTILS
  //////////////
  //////////////

public:

  template <class OutputStream>
  static OutputStream& prepare_vmd_molecule(std::string mol_name, 
					    std::string vmd_name, 
					    std::string color, 
					    bool mol_off,
					    OutputStream& out){
    out << "mol new\n";
    out << "mol delrep 0 top\n";
    out << "mol rename top {" << mol_name << "}\n";
    out << "set " << vmd_name << " [molinfo top]\n";
    out << "set molid(" << mol_id << ") $" << vmd_name << "\n";
    out << "graphics $" << vmd_name << " color " << color << "\n\n";
    if (mol_off) 
      out << "mol off $" << vmd_name << "\n\n";

    T_Space_filling_model_coarse_graining_writer_vmd<Dummy>::mol_id++;

    return out;
  }

  ///////////////////////////////////////////////////////////////////////

  template <class OutputStream>
  static OutputStream& prepare_vmd_Delaunay_triangulation(OutputStream& out){
  
  
    prepare_vmd_molecule("DTV points", "vmd_bdpts", "5", true, out);
    prepare_vmd_molecule("DTV edges", "vmd_dtvedg", "3", true, out);
    prepare_vmd_molecule("DTV facets", "vmd_dtvfct", "3", true, out);
  
    prepare_vmd_molecule("DTV* vor vert", "vmd_vv", "1", true, out);
    prepare_vmd_molecule("DTV* vor edges", "vmd_ve", "1", true, out);
  
    return out;
  }

  ///////////////////////////////////////////////////////////////////////

  template <class OutputStream>
  static OutputStream& prepare_vmd_medial_axis(OutputStream& out){
  
    prepare_vmd_molecule("MA Singular vertices", "vmd_singpts", "1", true, out);
    prepare_vmd_molecule("MA Singular edges", "vmd_singedg", "2", true, out);
    prepare_vmd_molecule("MA Singular facets", "vmd_singfct", "7", true, out);
    prepare_vmd_molecule("MA Clipped Voronoi faces", "vmd_clp", "15", true, out);
    prepare_vmd_molecule("MA Complete Voronoi faces", "vmd_comvor", "11", true, out);
  
    return out;
  }

  ///////////////////////////////////////////////////////////////////////

  template <class OutputStream>
  static OutputStream& prepare_vmd_crossing_edges(OutputStream& out){
  
    prepare_vmd_molecule("MA crossing edges", "vmd_ce", "10", true, out);
  
    return out;
  }

  ///////////////////////////////////////////////////////////////////////

  template <class OutputStream>
  static OutputStream& prepare_vmd_alpha_shape_edges(OutputStream& out){
  
    prepare_vmd_molecule("MA alpha_shape_edges", "vmd_ase", "20", true, out);
  
    return out;
  }

  ///////////////////////////////////////////////////////////////////////

  template <class OutputStream>
  static OutputStream& prepare_vmd_simplif_balls(OutputStream& out){
    prepare_vmd_molecule("Inner cover", "vmd_sb", "20", false, out);
  
    return out;
  }

  ///////////////////////////////////////////////////////////////////////

  template <class OutputStream>
  static OutputStream& prepare_vmd_outer_cover(OutputStream& out){
    prepare_vmd_molecule("Outer cover", "vmd_oc", "21", false, out);
  
    return out;
  }

  ///////////////////////////////////////////////////////////////////////

  template <class OutputStream>
  static OutputStream& prepare_vmd_dichotomic_cover(OutputStream& out){
    prepare_vmd_molecule("Interpolated cover", "vmd_dc", "22", false, out);
  
    return out;
  }

  ///////////////////////////////////////////////////////////////////////

  template <class OutputStream>
  static OutputStream& prepare_vmd_input_balls(OutputStream& out){
    prepare_vmd_molecule("Solvent Accesible Model ", "vmd_ib", "0", true, out);
    return out;
  }

  ///////////////////////////////////////////////////////////////////////

  template <class OutputStream>
  static OutputStream& prepare_vmd_preselected_balls(OutputStream& out){
    prepare_vmd_molecule("Preselected balls", "vmd_pre", "1", true, out);
    return out;
  }

  ///////////////////////////////////////////////////////////////////////

  template <class InputIterator, class DelaunayTriangulation, class OutputStream>
  static OutputStream& dump_Delaunay_triangulation_vertices
  (InputIterator begin,
   InputIterator end,
   const DelaunayTriangulation& was, OutputStream& out){
    
    out << "mol top $vmd_bdpts\n";
    for(InputIterator it= begin; it != end; it++){
      double x = CGAL::to_double(it->point().x());
      double y = CGAL::to_double(it->point().y());
      double z = CGAL::to_double(it->point().z());
      out << boost::format("graphics top sphere { %f   %f   %f } radius .05 resolution 20\n") 
	% x % y % z;
    }

    return out;
  }

  ///////////////////////////////////////////////////////////////////////

  template <class InputIterator, class DelaunayTriangulation, class OutputStream>
  static OutputStream& dump_Delaunay_triangulation_edges
  (InputIterator begin,
   InputIterator end,
   const DelaunayTriangulation& dt, OutputStream& out){

    typename DelaunayTriangulation::Vertex_handle v1, v2;

    out << "mol top $vmd_dtvedg\n";
    for(InputIterator it= begin; it != end; it++){
      out << "graphics top material Transparent\n";
      v1 = (*it).first->vertex((*it).second);
      v2 = (*it).first->vertex((*it).third);
      double x1 = CGAL::to_double(v1->point().x());
      double x2 = CGAL::to_double(v2->point().x());
      double y1 = CGAL::to_double(v1->point().y());
      double y2 = CGAL::to_double(v2->point().y());
      double z1 = CGAL::to_double(v1->point().z());
      double z2 = CGAL::to_double(v2->point().z());
      out << boost::format("graphics top cylinder {%f %f %f} {%f %f %f}  radius 0.05\n")
	% x1 % y1 % z1 % x2 % y2 % z2;
    }

    return out;
  }
  ///////////////////////////////////////////////////////////////////////

  template <class InputIterator, class DelaunayTriangulation, class OutputStream>
  static OutputStream& dump_Delaunay_triangulation_facets
  (InputIterator begin,
   InputIterator end,
   const DelaunayTriangulation& dt, OutputStream& out){
    
    typename DelaunayTriangulation::Vertex_handle v1, v2, v3;

    out << "mol top $vmd_dtvfct\n";
    for(InputIterator it= begin; it != end; it++){
	out << "graphics top material Transparent\n";
	v1 = (*it).first->vertex(((*it).second + 1) % 4);
	v2 = (*it).first->vertex(((*it).second + 2) % 4);
	v3 = (*it).first->vertex(((*it).second + 3) % 4);
	double x1 = CGAL::to_double(v1->point().x());
	double x2 = CGAL::to_double(v2->point().x());
	double x3 = CGAL::to_double(v3->point().x());
	double y1 = CGAL::to_double(v1->point().y());
	double y2 = CGAL::to_double(v2->point().y());
	double y3 = CGAL::to_double(v3->point().y());
	double z1 = CGAL::to_double(v1->point().z());
	double z2 = CGAL::to_double(v2->point().z());
	double z3 = CGAL::to_double(v3->point().z());
	// out << "graphics top material Transparent\n";
	out << boost::format("graphics top triangle {%f %f %f } {%f %f %f } {%f %f %f }\n")
	  % x1 % y1 % z1 % x2 % y2 % z2 % x3 % y3 % z3;
      }

    return out;
  }

  ///////////////////////////////////////////////////////////////////////

  template <class InputIterator, class DelaunayTriangulation, class OutputStream>
  static OutputStream& dump_Voronoi_vertices
  (InputIterator begin,
   InputIterator end,
   const DelaunayTriangulation& dt, OutputStream& out){

    out << "mol top $vmd_vv\n";
    for(InputIterator it= begin; it != end; it++){
      out << "graphics top material Transparent\n";
      double x = CGAL::to_double(it->circumcenter().x());
      double y = CGAL::to_double(it->circumcenter().y());
      double z = CGAL::to_double(it->circumcenter().z());
      out << boost::format("graphics top sphere { %f   %f   %f } radius .06 resolution 20\n") 
	% x % y % z;
    }

    return out;
  }

  ///////////////////////////////////////////////////////////////////////

  template <class InputIterator, class DelaunayTriangulation, class OutputStream>
  static OutputStream& dump_Voronoi_edges
  (InputIterator begin,
   InputIterator end,
   const DelaunayTriangulation& dt, OutputStream& out){

    
    typename DelaunayTriangulation::Cell_handle c1, c2;
    double x1, x2, y1, y2, z1, z2;
    out << "mol top $vmd_ve\n";
    for(InputIterator it= begin; it != end; it++){
      out << "graphics top material Transparent\n";
      c1 = (*it).first;
      c2 = c1->neighbor((*it).second);
      if(!dt.is_infinite(c1) && !dt.is_infinite(c2)){
	x1 = CGAL::to_double(c1->circumcenter().x());
	x2 = CGAL::to_double(c2->circumcenter().x());
	y1 = CGAL::to_double(c1->circumcenter().y());
	y2 = CGAL::to_double(c2->circumcenter().y());
	z1 = CGAL::to_double(c1->circumcenter().z());
	z2 = CGAL::to_double(c2->circumcenter().z());
      }
      else{
	typename DelaunayTriangulation::Ray 
	  R = CGAL::object_cast
	  <typename DelaunayTriangulation::Ray>
	  (dt.dual(*it));
	x1 = CGAL::to_double(R.source().x());
	y1 = CGAL::to_double(R.source().y());
	z1 = CGAL::to_double(R.source().z());
	x2 = x1 + CGAL::to_double(R.to_vector().x())*1000;
	y2 = y1 + CGAL::to_double(R.to_vector().y())*1000;
	z2 = z1 + CGAL::to_double(R.to_vector().z())*1000;
      }
      out << boost::format("graphics top cylinder {%f %f %f} {%f %f %f}  radius 0.05\n")
	% x1 % y1 % z1 % x2 % y2 % z2;
    }
    

    return out;
  }


  ///////////////////////////////////////////////////////////////////////

  template <class MedialAxis, class OutputStream>
  static OutputStream& dump_medial_axis_singular_vertices
  (const MedialAxis& medial_axis, OutputStream& out){

    out << "mol top $vmd_singpts\n";
    for(typename MedialAxis::Vertex_iterator it = medial_axis.vertices_begin();
	it != medial_axis.vertices_end(); it++)
      if(it->is_singular()){
	out << "graphics top material Transparent\n";
	double x = CGAL::to_double(it->get_maximal_sphere().center().x());
	double y = CGAL::to_double(it->get_maximal_sphere().center().y());
	double z = CGAL::to_double(it->get_maximal_sphere().center().z());
	out << boost::format("graphics top sphere { %f   %f   %f } radius .06 resolution 20\n") 
	  % x % y % z;
      }

    return out;
  }

  ///////////////////////////////////////////////////////////////////////

  template <class MedialAxis, class OutputStream>
  static OutputStream& dump_medial_axis_singular_edges
  (const MedialAxis& medial_axis, OutputStream& out){

    std::set<typename MedialAxis::Halfedge_handle> visited;
    out << "mol top $vmd_singedg\n";
    for(typename MedialAxis::Halfedge_iterator it = medial_axis.halfedges_begin();
	it != medial_axis.halfedges_end(); it++)
      if(it->is_singular() && visited.find(it->opposite()) == visited.end()){
	visited.insert(it->opposite()->opposite());
	out << "graphics top material Transparent\n";
	double x1 = CGAL::to_double(it->vertex()->get_maximal_sphere().center().x());
	double y1 = CGAL::to_double(it->vertex()->get_maximal_sphere().center().y());
	double z1 = CGAL::to_double(it->vertex()->get_maximal_sphere().center().z());
	double x2 = CGAL::to_double(it->opposite()->vertex()->get_maximal_sphere().center().x());
	double y2 = CGAL::to_double(it->opposite()->vertex()->get_maximal_sphere().center().y());
	double z2 = CGAL::to_double(it->opposite()->vertex()->get_maximal_sphere().center().z());
      out << boost::format("graphics top cylinder {%f %f %f} {%f %f %f}  radius 0.05\n")
	% x1 % y1 % z1 % x2 % y2 % z2;
      }

    return out;
  }

  ///////////////////////////////////////////////////////////////////////

  template <class MedialAxis, class OutputStream>
  static OutputStream& dump_medial_axis_singular_triangles
  (const MedialAxis& medial_axis, OutputStream& out){

    out << "mol top $vmd_singfct\n";
    for(typename MedialAxis::Face_iterator it = medial_axis.faces_begin();
	it != medial_axis.faces_end(); it++)
      if(it->is_singular()){
	double x1 = it->get_alpha_complex_facet().first->vertex((it->get_alpha_complex_facet().second + 1) % 4)->point().point().x();
	double y1 = it->get_alpha_complex_facet().first->vertex((it->get_alpha_complex_facet().second + 1) % 4)->point().point().y();
	double z1 = it->get_alpha_complex_facet().first->vertex((it->get_alpha_complex_facet().second + 1) % 4)->point().point().z();
	double x2 = it->get_alpha_complex_facet().first->vertex((it->get_alpha_complex_facet().second + 2) % 4)->point().point().x();
	double y2 = it->get_alpha_complex_facet().first->vertex((it->get_alpha_complex_facet().second + 2) % 4)->point().point().y();
	double z2 = it->get_alpha_complex_facet().first->vertex((it->get_alpha_complex_facet().second + 2) % 4)->point().point().z();
	double x3 = it->get_alpha_complex_facet().first->vertex((it->get_alpha_complex_facet().second + 3) % 4)->point().point().x();
	double y3 = it->get_alpha_complex_facet().first->vertex((it->get_alpha_complex_facet().second + 3) % 4)->point().point().y();
	double z3 = it->get_alpha_complex_facet().first->vertex((it->get_alpha_complex_facet().second + 3) % 4)->point().point().z();
	out << "graphics top material Transparent\n";
      out << boost::format("graphics top triangle {%f %f %f} {%f %f %f} {%f %f %f}\n")
	% x1 % y1 % z1 % x2 % y2 % z2 % x3 % y3 % z3;
      }

    return out;
  }

  ///////////////////////////////////////////////////////////////////////

  template <class MedialAxis, class OutputStream>
  static OutputStream& dump_medial_axis_full_faces
  (const MedialAxis& ma, OutputStream& out){

    out << "mol top $vmd_comvor\n";
    for(unsigned i = 0; i < ma.get_number_of_polygons(); i++)
      if(ma[i].is_full_Voronoi_face()){
	out << "graphics top material Transparent\n";
	for(unsigned j = 0; j < ma[i].size(); j++){
	  double x = CGAL::to_double(ma[i][j].x());
	  double y = CGAL::to_double(ma[i][j].y());
	  double z = CGAL::to_double(ma[i][j].z());
	  out << boost::format("graphics top sphere { %f   %f   %f } radius .06 resolution 20\n") 
	    % x % y % z;
	}
	for(unsigned j = 1; j < ma[i].size(); j++){
	  double x1 = CGAL::to_double(ma[i][j].x());
	  double y1 = CGAL::to_double(ma[i][j].y());
	  double z1 = CGAL::to_double(ma[i][j].z());
	  double x2 = CGAL::to_double(ma[i][j-1].x());
	  double y2 = CGAL::to_double(ma[i][j-1].y());
	  double z2 = CGAL::to_double(ma[i][j-1].z());
	  out << boost::format("graphics top cylinder {%f %f %f} {%f %f %f}  radius 0.05\n")
	    % x1 % y1 % z1 % x2 % y2 % z2;
	}
	for(unsigned j = 2; j < ma[i].size(); j++){
	  double x1 = CGAL::to_double(ma[i][0].x());
	  double y1 = CGAL::to_double(ma[i][0].y());
	  double z1 = CGAL::to_double(ma[i][0].z());
	  double x2 = CGAL::to_double(ma[i][j-1].x());
	  double y2 = CGAL::to_double(ma[i][j-1].y());
	  double z2 = CGAL::to_double(ma[i][j-1].z());
	  double x3 = CGAL::to_double(ma[i][j].x());
	  double y3 = CGAL::to_double(ma[i][j].y());
	  double z3 = CGAL::to_double(ma[i][j].z());
	  out << boost::format("graphics top triangle {%f %f %f } {%f %f %f } {%f %f %f }\n")
	    % x1 % y1 % z1 % x2 % y2 % z2 % x3 % y3 % z3;
	}
      }

    return out;

  }

  ///////////////////////////////////////////////////////////////////////

  template <class MedialAxis, class OutputStream>
  static OutputStream& dump_medial_axis_clipped_faces
  (const MedialAxis& ma, OutputStream& out){

    out << "mol top $vmd_clp\n";
    for(unsigned i = 0; i < ma.get_number_of_polygons(); i++)
      if(ma[i].is_clipped_Voronoi_face()){
	out << "graphics top material Transparent\n";
	for(unsigned j = 0; j < ma[i].size(); j++){
	  double x = CGAL::to_double(ma[i][j].x());
	  double y = CGAL::to_double(ma[i][j].y());
	  double z = CGAL::to_double(ma[i][j].z());
	  out << boost::format("graphics top sphere { %f   %f   %f } radius .06 resolution 20\n") 
	    % x % y % z;
	}
	for(unsigned j = 1; j < ma[i].size(); j++){
	  double x1 = CGAL::to_double(ma[i][j].x());
	  double y1 = CGAL::to_double(ma[i][j].y());
	  double z1 = CGAL::to_double(ma[i][j].z());
	  double x2 = CGAL::to_double(ma[i][j-1].x());
	  double y2 = CGAL::to_double(ma[i][j-1].y());
	  double z2 = CGAL::to_double(ma[i][j-1].z());
	  out << boost::format("graphics top cylinder {%f %f %f} {%f %f %f}  radius 0.05\n")
	    % x1 % y1 % z1 % x2 % y2 % z2;
	}
	for(unsigned j = 2; j < ma[i].size(); j++){
	  double x1 = CGAL::to_double(ma[i][0].x());
	  double y1 = CGAL::to_double(ma[i][0].y());
	  double z1 = CGAL::to_double(ma[i][0].z());
	  double x2 = CGAL::to_double(ma[i][j-1].x());
	  double y2 = CGAL::to_double(ma[i][j-1].y());
	  double z2 = CGAL::to_double(ma[i][j-1].z());
	  double x3 = CGAL::to_double(ma[i][j].x());
	  double y3 = CGAL::to_double(ma[i][j].y());
	  double z3 = CGAL::to_double(ma[i][j].z());
	  out << boost::format("graphics top triangle {%f %f %f } {%f %f %f } {%f %f %f }\n")
	    % x1 % y1 % z1 % x2 % y2 % z2 % x3 % y3 % z3;
	}
      }

    return out;

  }

  ///////////////////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////
  //MAIN FUNCTIONS
  ///////////////////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////

public:

  ///////////////////////////////////////////////////////////////////////

  template <class DelaunayTriangulation, class OutputStream>
  static OutputStream& dump_Delaunay_triangulation(const DelaunayTriangulation& dt, OutputStream& out){

    prepare_vmd_Delaunay_triangulation(out);

    dump_Delaunay_triangulation_vertices
      (dt.finite_vertices_begin(), dt.finite_vertices_end(), dt, out);
    dump_Delaunay_triangulation_edges
      (dt.finite_edges_begin(), dt.finite_edges_end(), dt, out);
    dump_Delaunay_triangulation_facets
      (dt.finite_facets_begin(), dt.finite_facets_end(), dt, out);

    dump_Voronoi_vertices
      (dt.finite_cells_begin(), dt.finite_cells_end(), dt, out);
    if(dt.dimension() == 3)
      dump_Voronoi_edges
	(dt.finite_facets_begin(), dt.finite_facets_end(), dt, out);

    return out;
  }

  ///////////////////////////////////////////////////////////////////////

  template <class MedialAxis, class OutputStream>
  static OutputStream& dump_medial_axis(const MedialAxis& ma, OutputStream& out, int i = -1){

    // prepare_vmd_medial_axis(out);

    // dump_medial_axis_singular_vertices(ma, out);
    // dump_medial_axis_singular_edges(ma, out);
    // dump_medial_axis_singular_triangles(ma, out);
    // dump_medial_axis_clipped_faces(ma, out);
    // dump_medial_axis_full_faces(ma, out);

    return out;
  }

  ///////////////////////////////////////////////////////////////////////

  template <class InputIterator, class DelaunayTriangulation, class OutputStream>
  static OutputStream& dump_crossing_edges
  (InputIterator begin,
   InputIterator end,
   const DelaunayTriangulation& dt,
   OutputStream& out){

    prepare_vmd_crossing_edges(out);
    typename DelaunayTriangulation::Cell_handle c1, c2;
    double x1, x2, y1, y2, z1, z2;
    out << "mol top $vmd_ce\n";
    for(InputIterator it= begin; it != end; it++){
      c1 = (*it).first.first;
      c2 = c1->neighbor((*it).first.second);
      if(!dt.is_infinite(c1) && !dt.is_infinite(c2)){
	x1 = CGAL::to_double(c1->circumcenter().x());
	x2 = CGAL::to_double(c2->circumcenter().x());
	y1 = CGAL::to_double(c1->circumcenter().y());
	y2 = CGAL::to_double(c2->circumcenter().y());
	z1 = CGAL::to_double(c1->circumcenter().z());
	z2 = CGAL::to_double(c2->circumcenter().z());
      }
      else{
	typename DelaunayTriangulation::Ray 
	  R = CGAL::object_cast
	  <typename DelaunayTriangulation::Ray>
	  (dt.dual((*it).first));
	x1 = CGAL::to_double(R.source().x());
	y1 = CGAL::to_double(R.source().y());
	z1 = CGAL::to_double(R.source().z());
	x2 = x1 + CGAL::to_double(R.to_vector().x())*1000;
	y2 = y1 + CGAL::to_double(R.to_vector().y())*1000;
	z2 = z1 + CGAL::to_double(R.to_vector().z())*1000;
      }
      out << boost::format("graphics top cylinder {%f %f %f} {%f %f %f}  radius 0.05\n")
	% x1 % y1 % z1 % x2 % y2 % z2;
    }
    

    return out;
  }

  ///////////////////////////////////////////////////////////////////////

  template <class InputIterator, class DelaunayTriangulation, class OutputStream>
  static OutputStream& dump_alpha_shape_edges
  (InputIterator begin,
   InputIterator end,
   const DelaunayTriangulation& dt,
   OutputStream& out){

    prepare_vmd_alpha_shape_edges(out);
    typename DelaunayTriangulation::Cell_handle c1, c2;
    double x1, x2, y1, y2, z1, z2;
    out << "mol top $vmd_ase\n";
    for(InputIterator it= begin; it != end; it++){
      c1 = (*it).first.first;
      c2 = c1->neighbor((*it).first.second);
      if(!dt.is_infinite(c1) && !dt.is_infinite(c2)){
	x1 = CGAL::to_double(c1->circumcenter().x());
	x2 = CGAL::to_double(c2->circumcenter().x());
	y1 = CGAL::to_double(c1->circumcenter().y());
	y2 = CGAL::to_double(c2->circumcenter().y());
	z1 = CGAL::to_double(c1->circumcenter().z());
	z2 = CGAL::to_double(c2->circumcenter().z());
      }
      else{
	typename DelaunayTriangulation::Ray 
	  R = CGAL::object_cast
	  <typename DelaunayTriangulation::Ray>
	  (dt.dual((*it).first));
	x1 = CGAL::to_double(R.source().x());
	y1 = CGAL::to_double(R.source().y());
	z1 = CGAL::to_double(R.source().z());
	x2 = x1 + CGAL::to_double(R.to_vector().x())*1000;
	y2 = y1 + CGAL::to_double(R.to_vector().y())*1000;
	z2 = z1 + CGAL::to_double(R.to_vector().z())*1000;
      }
      out << boost::format("graphics top cylinder {%f %f %f} {%f %f %f}  radius 0.05\n")
	% x1 % y1 % z1 % x2 % y2 % z2;
    }
    

    return out;
  }

  ///////////////////////////////////////////////////////////////////////

  template <class InputIterator, class OutputStream>
  static OutputStream& dump_simplif_balls
  (InputIterator begin,
   InputIterator end, 
   OutputStream& out,
   int i = -1){

    out << "mol top $vmd_sb\n";
    if(i >= 0)
      out << "graphics top color " << i << "\n\n";
    for(InputIterator it= begin; it != end; it++){
      double x = CGAL::to_double(it->center().x());
      double y = CGAL::to_double(it->center().y());
      double z = CGAL::to_double(it->center().z());
      double r = CGAL::sqrt(CGAL::to_double(it->squared_radius()));
      out << "graphics top material Transparent\n";
      out << boost::format("graphics top sphere { %f   %f   %f } radius %f resolution 20\n")
	  % x % y % z % r;
      }
    
    return out;
  }

  ///////////////////////////////////////////////////////////////////////

  template <class InputIterator, class OutputStream>
  static OutputStream& dump_outer_cover
  (InputIterator begin,
   InputIterator end, 
   OutputStream& out,
   int i = -1){

    out << "mol top $vmd_oc\n";
    if(i >= 0)
      out << "graphics top color " << i << "\n\n";
    for(InputIterator it= begin; it != end; it++){
      double x = CGAL::to_double(it->center().x());
      double y = CGAL::to_double(it->center().y());
      double z = CGAL::to_double(it->center().z());
      double r = CGAL::sqrt(CGAL::to_double(it->squared_radius()));
      out << "graphics top material Transparent\n";
      out << boost::format("graphics top sphere { %f   %f   %f } radius %f resolution 20\n")
	  % x % y % z % r;
      }
    
    return out;
  }

  ///////////////////////////////////////////////////////////////////////

  template <class InputIterator, class OutputStream>
  static OutputStream& dump_dichotomic_cover
  (InputIterator begin,
   InputIterator end, 
   OutputStream& out,
   int i = -1){

    out << "mol top $vmd_dc\n";
    if(i >= 0)
      out << "graphics top color " << i << "\n\n";
    for(InputIterator it= begin; it != end; it++){
      double x = CGAL::to_double(it->center().x());
      double y = CGAL::to_double(it->center().y());
      double z = CGAL::to_double(it->center().z());
      double r = CGAL::sqrt(CGAL::to_double(it->squared_radius()));
      out << "graphics top material Transparent\n";
      out << boost::format("graphics top sphere { %f   %f   %f } radius %f resolution 20\n")
	  % x % y % z % r;
      }
    
    return out;
  }
  ///////////////////////////////////////////////////////////////////////

  ///////////////////////////////////////////////////////////////////////

  template <class InputIterator, class OutputStream>
  static OutputStream& dump_input_balls
    (InputIterator begin,
     InputIterator end, OutputStream& out, int i = -1){
    out << "mol top $vmd_ib\n";
    if(i >= 0)
      out << "graphics top color " << i << "\n\n";
    for(InputIterator it= begin; it != end; it++){
      double x = CGAL::to_double(it->center().x());
      double y = CGAL::to_double(it->center().y());
      double z = CGAL::to_double(it->center().z());
      double w = CGAL::to_double(it->squared_radius());
      out << boost::format("graphics top sphere { %f   %f   %f } radius %f resolution 20\n")
	% x % y % z % CGAL::sqrt(w);
      }

    return out;
  }

  ///////////////////////////////////////////////////////////////////////

  template <class InputIterator, class OutputStream>
  static OutputStream& dump_preselected_balls
    (InputIterator begin,
     InputIterator end, OutputStream& out){
    prepare_vmd_preselected_balls(out);
    out << "mol top $vmd_pre\n";
    for(InputIterator jt= begin; jt != end; jt++)
      for(typename InputIterator::value_type::second_type::const_iterator it= jt->second.begin(); it != jt->second.end(); it++){
      double x = CGAL::to_double(it->center().x());
      double y = CGAL::to_double(it->center().y());
      double z = CGAL::to_double(it->center().z());
      double w = CGAL::to_double(it->squared_radius());
      out << boost::format("graphics top sphere { %f   %f   %f } radius %f resolution 20\n")
	% x % y % z % CGAL::sqrt(w);
      }

    return out;
  }

};//end class Space_filling_model_coarse_graining_writer_vmd

template <class Dummy>
int T_Space_filling_model_coarse_graining_writer_vmd<Dummy>::mol_id = 0;


/**
   \addPackageInternalComponent{Space_filling_model_coarse_graining_writer_vmd, 

   \class Space_filling_model_coarse_graining_writer_vmd

   \brief  Writer for visualization state scripts for VMD.

   }
*/
class Space_filling_model_coarse_graining_writer_vmd : public T_Space_filling_model_coarse_graining_writer_vmd<>
{
};//end class Space_filling_model_coarse_graining_writer_vmd

#endif

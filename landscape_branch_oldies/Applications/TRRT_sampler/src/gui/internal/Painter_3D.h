#ifndef _PAINTER_3D_H_
#define _PAINTER_3D_H_

///////////////////////////////////////////////////////////////////////
//! \file Painter_3D.h
//! 
//! \author Tom Dreyfus
//!
////////////////////////////////////////////////////////////////////////

#include <GL/glu.h>
#include <complex>
#include <vector>

///////////////////////////////////////////////////////////////////////
//! \class Painter_3D
//! \brief Class providing primitives for drawing in 3D
//!
///////////////////////////////////////////////////////////////////////
class Painter_3D{

  //Attributes

protected:

  double _point_size;

  double _line_width;

  int _sphere_stacks;

  int _sphere_slices;

  bool _enable_transparency;

  ///////////////////////////////////////
  //! \name Constructors
  //! @{
  ///////////////////////////////////////

public :

  //! \fn Painter_3D()
  //!
  //! \brief Default constructor
  Painter_3D():
    _point_size(1.), _line_width(1.), 
    _sphere_stacks(40), _sphere_slices(20),
    _enable_transparency(false)
  {}

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

  ///////////////////////////////////////
  //! \name Accessors
  //! @{
  ///////////////////////////////////////

public :

  const double& get_point_size()const {return _point_size;}

  const double& get_line_width()const {return _line_width;}

  int get_sphere_stacks()const {return _sphere_stacks;}

  int get_sphere_slices()const {return _sphere_slices;}

  bool is_transparency_activated()const {return _enable_transparency;}

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

  ///////////////////////////////////////
  //! \name Modifiers
  //! @{
  ///////////////////////////////////////

public :

  void set_point_size(const double& d){_point_size = d;}

  void set_line_width(const double& d){_line_width = d;}

  void set_sphere_stacks(int i){_sphere_stacks = i;}

  void set_sphere_slices(int i){_sphere_slices = i;}

  void set_color(const double&  r, const double&  g, const double&  b, const double& alpha = 1.)const{
    glColor4d(r, g, b, alpha);
  }

  void active_transparency(bool b) {_enable_transparency = b;}

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

  ///////////////////////////////////////
  //! \name Point Drawing
  //! @{
  ///////////////////////////////////////

  
public :

  //! \fn void draw_point(const double& x, const double& y, const double& z, const double& w)const
  //!
  //! \brief Draw a 3D point of coordinates (x, y, z)
  //!
  //! \param x x coordinate
  //!
  //! \param y y coordinate
  void draw_point(const double& x, 
		  const double& y,
		  const double& z)const{  

    glPushMatrix();
    if(is_transparency_activated()){
      glEnable(GL_BLEND);
      glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    }
    glPointSize(_point_size);
    glBegin(GL_POINTS);
    glVertex3d(x, y, z);
    glEnd();
    glPopMatrix();
  }

  //! \fn void draw_point(const Point& point)const
  //!
  //! \brief Draw a 3D point
  //!
  //! \param p The point to be drawn
  //!
  //! \tparam Point representation of a point
  template <class Point>
  void draw_point(const Point& p)const{  
    draw_point(p.x(), p.y(), p.z());
  }
  

  //! \fn void draw_point(InputIterator begin, InputIterator end)const
  //!
  //! \brief Draw all 3D points in the container defined by [beign, end)
  //!
  //! \param begin Starting the container of points
  //!
  //! \param end Ending the container of points
  //!
  //! \tparam InputIterator iterator over a container of points
  template <class InputIterator>
  void draw_points(InputIterator begin,
		   InputIterator end)const{  

    glPushMatrix();
    if(is_transparency_activated()){
      glEnable(GL_BLEND);
      glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    }
    glPointSize(_point_size);
    glBegin(GL_POINTS);
    for(InputIterator it = begin; it != end; it++)
      glVertex3d((*it).x(), (*it).y(), (*it).z());
    glEnd();
    glPopMatrix();
  }

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

  ///////////////////////////////////////
  //! \name Line Drawing
  //! @{
  ///////////////////////////////////////

public :

  void draw_segment(const double& x1, 
		    const double& y1,
		    const double& z1,
		    const double& x2, 
		    const double& y2,
		    const double& z2)const{  

    glPushMatrix();
    if(is_transparency_activated()){
      glEnable(GL_BLEND);
      glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    }
    glLineWidth(_line_width);
    glBegin(GL_LINES);
    glVertex3d(x1, y1, z1);
    glVertex3d(x2, y2, z2);
    glEnd();
    glPopMatrix();

  }
  template <class Point>
  void draw_segment(const Point& p, 
		    const Point& q)const{  
    draw_segment(p.x(), p.y(), p.z(),
		 q.x(), q.y(), q.z());
  }

  template <class Segment>
  void draw_segment(const Segment& S)const{  
    draw_segment(S[0], S[1]);
  }

  template <class InputIterator>
  void draw_segments(InputIterator begin,
		     InputIterator end)const{  

    glPushMatrix();
    if(is_transparency_activated()){
      glEnable(GL_BLEND);
      glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    }
    glLineWidth(_line_width);
    glBegin(GL_LINES);
    for(InputIterator it = begin; it != end; it++){
      glVertex3d((*it)[0].x(),
		 (*it)[0].y(),
		 (*it)[0].z());
      glVertex3d((*it)[1].x(),
		 (*it)[1].y(),
		 (*it)[1].z());
    }
    glEnd();
    glPopMatrix();

  }

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

  ///////////////////////////////////////
  //! \name Triangle Drawing
  //! @{
  ///////////////////////////////////////

public :

  void draw_triangle(const double& x1, 
		     const double& y1,
		     const double& z1,
		     const double& x2, 
		     const double& y2,
		     const double& z2,
		     const double& x3, 
		     const double& y3,
		     const double& z3)const{  

    glPushMatrix();
    if(is_transparency_activated()){
      glEnable(GL_BLEND);
      glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    }
    glBegin(GL_TRIANGLES);
    glVertex3d(x1, y1, z1);
    glVertex3d(x2, y2, z2);
    glVertex3d(x3, y3, z3);
    glEnd();
    glPopMatrix();

  }
  template <class Point>
  void draw_triangle(const Point& p, 
		     const Point& q,
		     const Point& r)const{  
    draw_triangle(p.x(), p.y(), p.z(),
		  q.x(), q.y(), q.z(),
		  r.x(), r.y(), r.z());
  }

  template <class Triangle>
  void draw_triangle(const Triangle& T)const{  
    draw_triangle(T[0], T[1], T[2]);
  }

  template <class InputIterator>
  void draw_triangles(InputIterator begin,
		      InputIterator end)const{  

    glPushMatrix();
    if(is_transparency_activated()){
      glEnable(GL_BLEND);
      glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    }
    glBegin(GL_TRIANGLES);
    for(InputIterator it = begin; it != end; it++){
      glVertex3d((*it)[0].x(),
		 (*it)[0].y(),
		 (*it)[0].z());
      glVertex3d((*it)[1].x(),
		 (*it)[1].y(),
		 (*it)[1].z());
      glVertex3d((*it)[2].x(),
		 (*it)[2].y(),
		 (*it)[2].z());
    }
    glEnd();
    glPopMatrix();

  }

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

  ///////////////////////////////////////
  //! \name Polygon Drawing
  //! @{
  ///////////////////////////////////////

public :

  template <class Point>
  void draw_quad(const Point& p, 
		 const Point& q,
		 const Point& r,
		 const Point& s)const{  

    GLUquadricObj *qobj;
    qobj = gluNewQuadric();
    glPushMatrix();

    if(is_transparency_activated()){
      glEnable(GL_BLEND);
      glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    }

    glBegin(GL_QUADS);

    glVertex3f(q.x(), q.y(), q.z());// Top Right Of The Quad (Top)
    glVertex3f(r.x(), r.y(), r.z());// Top Left Of The Quad (Top)
    glVertex3f(s.x(), s.y(), s.z());// Bottom Left Of The Quad (Top)
    glVertex3f(p.x(), p.y(), p.z());// Bottom Right Of The Quad (Top)

    glEnd();
    glPopMatrix();
    gluDeleteQuadric(qobj);
  }

  template <class Face, class HalfEdge>
    void draw_face(const Face& F, const HalfEdge& begin)const{  

    GLUquadricObj *qobj;
    qobj = gluNewQuadric();
    if(is_transparency_activated()){
      glEnable(GL_BLEND);
      glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    }

    glTranslatef(begin->vertex()->point().x(), 
		 begin->vertex()->point().y(),
		 begin->vertex()->point().z());
    glBegin(GL_POLYGON);

    HalfEdge it = begin;
    do{
      glVertex3f(it->vertex()->point().x(),
		 it->vertex()->point().y(),
		 it->vertex()->point().z());
      it = it->next();
    }while(it != begin);

    glEnd();
    glPopMatrix();
    gluDeleteQuadric(qobj);
  }

  template <class Face>
    void draw_face(const Face& F)const{  
    draw_face(F, F.halfedge());
  }

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////


  ///////////////////////////////////////
  //! \name Polyhedra Drawing
  //! @{
  ///////////////////////////////////////

public :


  //the polyhedron is defined by two opposite faces (p1, q1, r1, s1)
  //and (p2, q2, r2, s2)
  template <class Point>
    void draw_six_face_polyhedron(const Point& p1, 
				  const Point& q1,
				  const Point& r1,
				  const Point& s1,
				  const Point& p2, 
				  const Point& q2,
				  const Point& r2,
				  const Point& s2)const{  
    
    draw_quad(p1, q1, r1, s1);
    draw_quad(p2, q2, r2, s2);

    draw_quad(p1, p2, q2, q1);
    draw_quad(r1, r2, s2, s1);

    draw_quad(p1, p2, s2, s1);
    draw_quad(q1, q2, r2, r1);
  }

  template <class InputIterator>
    void draw_polyhedron(InputIterator begin, InputIterator end)const{  
    for(InputIterator it = begin; it != end; it++)
      draw_face(*it);
  }

  template <class Polyhedron>
    void draw_polyhedron(const Polyhedron& P)const{  
    
    draw_polyhedron(P.facets_begin(), P.facets_end());
  }

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////


  ///////////////////////////////////////
  //! \name Composed Object Drawing
  //! @{
  ///////////////////////////////////////

public :

  //! \fn void draw_sphere(const Sphere& S, int slices = 20, int stacks = 10)const
  //!
  //! \brief Draw a 3D sphere
  //!
  //! \param S The sphere to be drawn
  //!
  //! \param slices Specifies the number of subdivisions around the z axis (similar to lines of longitude).
  //!
  //! \param stacks Specifies the number of subdivisions along the z axis  (similar to lines of latitude).
                
  //!
  //! \tparam Sphere representation of a sphere
  template <class Sphere>
  void draw_sphere(const Sphere& S)const{
    double x = S.center().x();
    double y = S.center().y();
    double z = S.center().z();
    double r = std::sqrt(S.squared_radius());
    
    GLUquadricObj *qobj;
    qobj = gluNewQuadric();
    glPushMatrix();
    if(is_transparency_activated()){
      glEnable(GL_BLEND);
      glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    }
    glTranslated(x,y,z);
    gluSphere(qobj, r, _sphere_slices, _sphere_stacks);
    glPopMatrix();
    gluDeleteQuadric(qobj);
  }


  void draw_ellipsoid(const double& x,
		      const double& y,
		      const double& z,
		      const double& a0,
		      const double& a1,
		      const double& a2,
		      const double& b0,
		      const double& b1,
		      const double& b2,
		      const double& c0,
		      const double& c1,
		      const double& c2)const{

    double mat[16] = {a0, a1, a2, 0.,
		      b0, b1, b2, 0.,
		      c0, c1, c2, 0.,
		      x , y , z , 1.};
    GLUquadricObj *qobj;
    qobj = gluNewQuadric();
    glPushMatrix();
    if(is_transparency_activated()){
      glEnable(GL_BLEND);
      glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    }
    glMultMatrixd(mat);
    gluSphere(qobj, 1., _sphere_slices, _sphere_stacks);
    glPopMatrix();
    gluDeleteQuadric(qobj);
  }

  template <class Point, class Vector>
  void draw_ellipsoid(const Point&  p,
		      const Vector& a, 
		      const Vector& b,
		      const Vector& c)const{
    draw_ellipsoid(p.x(), p.y(), p.z(),
		   a.x(), a.y(), a.z(),
		   b.x(), b.y(), b.z(),
		   c.x(), c.y(), c.z());
  }


  /* template <class Point, class Vector, class FT>  */
  /* void draw_cube(const Point& start, */
  /* 		 const Vector& dir, */
  /* 		 const FT& edge_length)const{ */
  /*   //dir: direction of Top edge of Top Quad */
  /*   glPushMatrix(); */
  /*   glRotate(); */
  /*   draw_cube(start, edge_length); */
  /*   glPopMatrix(); */
  /* } */

  template <class Point, class FT> 
  void draw_cube(const Point& start,
		 const FT& edge_length)const{
    draw_cube(start.x(), start.y(), start.z(), edge_length);
  }

  template <class FT>
  void draw_cube(const FT& x, const FT& y, const FT& z,
		 const FT& edge_length)const{
    GLUquadricObj *qobj;
    qobj = gluNewQuadric();
    glPushMatrix();

    if(is_transparency_activated()){
      glEnable(GL_BLEND);
      glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    }

    glTranslatef(x, y, z);
    glBegin(GL_QUADS);

    glVertex3f( edge_length, edge_length,-edge_length);// Top Right Of The Quad (Top)
    glVertex3f(-edge_length, edge_length,-edge_length);// Top Left Of The Quad (Top)
    glVertex3f(-edge_length, edge_length, edge_length);// Bottom Left Of The Quad (Top)
    glVertex3f( edge_length, edge_length, edge_length);// Bottom Right Of The Quad (Top)
    
    glVertex3f( edge_length,-edge_length, edge_length);// Top Right Of The Quad (Bottom)
    glVertex3f(-edge_length,-edge_length, edge_length);// Top Left Of The Quad (Bottom)
    glVertex3f(-edge_length,-edge_length,-edge_length);// Bottom Left Of The Quad (Bottom)
    glVertex3f( edge_length,-edge_length,-edge_length);// Bottom Right Of The Quad (Bottom)
    
    glVertex3f( edge_length, edge_length, edge_length);// Top Right Of The Quad (Front)
    glVertex3f(-edge_length, edge_length, edge_length);// Top Left Of The Quad (Front)
    glVertex3f(-edge_length,-edge_length, edge_length);// Bottom Left Of The Quad (Front)
    glVertex3f( edge_length,-edge_length, edge_length);// Bottom Right Of The Quad (Front)
    
    glVertex3f( edge_length,-edge_length,-edge_length);// Bottom Left Of The Quad (Back)
    glVertex3f(-edge_length,-edge_length,-edge_length);// Bottom Right Of The Quad (Back)
    glVertex3f(-edge_length, edge_length,-edge_length);// Top Right Of The Quad (Back)
    glVertex3f( edge_length, edge_length,-edge_length);// Top Left Of The Quad (Back)
    
    glVertex3f(-edge_length, edge_length, edge_length);// Top Right Of The Quad (Left)
    glVertex3f(-edge_length, edge_length,-edge_length);// Top Left Of The Quad (Left)
    glVertex3f(-edge_length,-edge_length,-edge_length);// Bottom Left Of The Quad (Left)
    glVertex3f(-edge_length,-edge_length, edge_length);// Bottom Right Of The Quad (Left)
    
    glVertex3f( edge_length, edge_length,-edge_length);// Top Right Of The Quad (Right)
    glVertex3f( edge_length, edge_length, edge_length);// Top Left Of The Quad (Right)
    glVertex3f( edge_length,-edge_length, edge_length);// Bottom Left Of The Quad (Right)
    glVertex3f( edge_length,-edge_length,-edge_length);// Bottom Right Of The Quad (Right)
    glEnd();
    glPopMatrix();
    gluDeleteQuadric(qobj);

  }

  ////////////////////////////////////////
  //! @}
  ////////////////////////////////////////

};



#endif

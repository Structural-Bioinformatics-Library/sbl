#ifndef _SBL_IO_VMD_DRAWER_HPP_
#define _SBL_IO_VMD_DRAWER_HPP_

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
      
      unsigned       m_vertex_resolution;
      
      double         m_edge_radius;

      //Constructors

    public:

      inline VMD_drawer(std::ostream& out = std::cout)
	: m_out(out),
	  m_vertex_resolution(20),
	  m_edge_radius(0.05)
      {
      }

      //Parameters

    public:
      
      inline void set_vertex_resolution(unsigned resolution)
      {
	this->m_vertex_resolution = resolution;
      }
      
      inline void set_edge_radius(double radius)
      {
	this->m_edge_radius = radius;
      }

      //Drawing

    public:

      template <class DrawableObject>
      friend inline Self& operator<<(Self& drawer, const DrawableObject& object)
      {
	this->m_out << object;
	return *this;
      }


    };//end class VMD_drawer;



  }//end namespace IO

}//end namespace SBL


#endif

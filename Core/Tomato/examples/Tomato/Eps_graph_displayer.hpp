#ifndef _EPS_GRAPH_DISPLAYER_HPP_
#define _EPS_GRAPH_DISPLAYER_HPP_

#include<iostream>

//how to select colors // how to select labels ???

template <class GraphEmbedder>
class T_Eps_graph_displayer
{

  //Attributes

private:

  GraphEmbedder&       m_embedder;

  std::ostream*        m_out;

  //Constructors

public:

  template <class InputIterator>
  inline T_Eps_graph_displayer(GraphEmbedder& embedder,
			       InputIterator begin, InputIterator end,
			       std::ostream& out = std::cout)
    : m_embedder(embedder),
      m_out(&out)
  {
    this->initialize(begin, end);
  }

  inline ~T_Eps_graph_displayer(void)
  {
    this->finalize();
  }

  //Functors

public:

  template <class Vertex>
  inline void operator()(Vertex v)const
  {		
    double x = this->m_embedder(v).first;
    double y = this->m_embedder(v).second;
    double h = 1;

    float rcolor[]={1., 0.5, 0.0, 0.28, 0.5, 0., 1., 0.9, 1., 0.3};
    float gcolor[]={1., 0.0, 0.0, 0.72, 0.5, 1., 1., 0.5, 0., 0.3};
    float bcolor[]={1., 0.5, 1.0, 0.72, 0.1, 0., 0., 0.,  0., 0.3};
		
    int c = 9;
		
    //colorbox of the node
    *this->m_out << "newpath"<<std::endl;
    *this->m_out << x - h/2 << " " << y - h/2 << " moveto"<<std::endl;
    *this->m_out << "0 " << h << " rlineto"<<std::endl;
    *this->m_out << h << " 0 rlineto"<<std::endl;
    *this->m_out << "0 " << -h << " rlineto"<<std::endl;
    *this->m_out << -h << " 0 rlineto"<<std::endl;
    *this->m_out <<"closepath"<<std::endl;
    *this->m_out <<"gsave"<<std::endl;
    *this->m_out << rcolor[c] << " " << gcolor[c] << " " << bcolor[c] << " setrgbcolor"<<std::endl;
    *this->m_out <<"fill"<<std::endl;
    *this->m_out <<"grestore"<<std::endl;
    *this->m_out <<"0 0 0 setrgbcolor"<<std::endl;
    *this->m_out <<"1 setlinewidth"<<std::endl;
    *this->m_out <<"stroke"<<std::endl;

    //associated data (outside the node)
    *this->m_out <<"0 0 0 setrgbcolor"<<std::endl;
    *this->m_out <<"/Helvetica findfont"<<std::endl;
    *this->m_out <<"12 scalefont"<<std::endl;
    *this->m_out <<"setfont"<<std::endl;
    *this->m_out <<"newpath"<<std::endl;
    *this->m_out <<(x+25)<<" "<<(y+5)<<" moveto"<<std::endl;
    //*this->m_out <<"("<<n<< ") show"<<std::endl;
    *this->m_out <<"0.5 setlinewidth"<<std::endl;
    *this->m_out <<"0.1 setgray"<<std::endl;
    *this->m_out <<"stroke"<<std::endl;
    *this->m_out <<"fill"<<std::endl;
  }

  template <class Vertex>
  inline void operator()(Vertex u, Vertex v)const
  {
    *this->m_out <<"newpath"<<std::endl;
    *this->m_out  << this->m_embedder(u).first << " " << this->m_embedder(u).second << " moveto" << std::endl;
    *this->m_out  << this->m_embedder(v).first << " " << this->m_embedder(v).second << " lineto"<<std::endl;
    *this->m_out <<"0 0 0 setrgbcolor"<<std::endl;
    *this->m_out <<"1 setlinewidth"<<std::endl;
    *this->m_out <<"stroke"<<std::endl;
  }

private:   

  template <class InputIterator>
  inline void get_bounding_box(InputIterator begin, InputIterator end,
			       double& x_min, double& x_max, double& y_min, double& y_max)const
  {
    assert(begin != end);
    x_min = this->m_embedder(*begin).first; 
    x_max = this->m_embedder(*begin).first;
    y_min = this->m_embedder(*begin).second; 
    y_max = this->m_embedder(*begin).second;

    for(InputIterator it = begin; it != end; it++)
      {
	if(this->m_embedder(*it).first < x_min)
	  x_min = this->m_embedder(*it).first;
	if(this->m_embedder(*it).first > x_max)
	  x_max = this->m_embedder(*it).first;
	if(this->m_embedder(*it).second < y_min)
	  y_min = this->m_embedder(*it).second;
	if(this->m_embedder(*it).second > y_max)
	  y_max = this->m_embedder(*it).second;
      }

    assert(x_max > x_min);
    assert(y_max > y_min);
  }

  template <class InputIterator>
  inline void initialize(InputIterator begin, InputIterator end)
  {
    double x_min, x_max, y_min, y_max;
    this->get_bounding_box(begin, end, x_min, x_max, y_min, y_max);
    this->m_embedder.set_x_dilatation(500/(x_max - x_min));
    this->m_embedder.set_x_shift(-x_min*this->m_embedder.get_x_dilatation() + 50);
    this->m_embedder.set_y_dilatation(500/(y_max - y_min));
    this->m_embedder.set_y_shift(-y_min*this->m_embedder.get_y_dilatation() + 50);

    *this->m_out << "%%PS-Adobe-3.0 EPSF-3.0" << std::endl;
    *this->m_out << "%%Creator: someone or something" << std::endl;
    *this->m_out << "%%BoundingBox: 0 0 600 600" << std::endl;
    *this->m_out << "%%LanguageLevel: 2" << std::endl;
    *this->m_out << "%%Pages: 1" << std::endl;
    *this->m_out << "%%DocumentData: Clean7Bit" << std::endl;
  }

  inline void finalize(void)
  {
  }
  
};

#endif


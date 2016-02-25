#ifndef _EPS_DENDOGRAM_DISPLAYER_HPP_
#define _EPS_DENDOGRAM_DISPLAYER_HPP_

#include<iostream>

//how to select colors // how to select labels ???

template <class DendogramEmbedder>
class T_Eps_dendogram_displayer
{

  //Attributes

private:

  DendogramEmbedder&   m_embedder;

  std::ostream*        m_out;

  //Constructors

public:

  inline T_Eps_dendogram_displayer(DendogramEmbedder& embedder,
				   std::ostream& out = std::cout)
    : m_embedder(embedder),
      m_out(&out)
  {
    this->initialize(embedder.coordinates_begin(), embedder.coordinates_end());
  }

  inline ~T_Eps_dendogram_displayer(void)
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
  inline void operator()(Vertex u, double infinite_y_coordinate)const
  {
    *this->m_out <<"newpath"<<std::endl;

    *this->m_out  << this->m_embedder(u).first << " " << this->m_embedder(u).second << " moveto" << std::endl;
    *this->m_out  << this->m_embedder(u).first << " " << infinite_y_coordinate << " lineto"<<std::endl;

    *this->m_out <<"0 0 0 setrgbcolor"<<std::endl;
    *this->m_out <<"1 setlinewidth"<<std::endl;
    *this->m_out <<"stroke"<<std::endl;
  }

  template <class Vertex>
  inline void operator()(Vertex u, Vertex v, Vertex w)const
  {
    *this->m_out <<"newpath"<<std::endl;
    if(this->m_embedder(u).second > this->m_embedder(w).second)
      std::swap(u, w);

    *this->m_out  << this->m_embedder(w).first << " " << this->m_embedder(w).second << " moveto" << std::endl;
    *this->m_out  << this->m_embedder(w).first << " " << this->m_embedder(v).second << " lineto"<<std::endl;
    *this->m_out  << this->m_embedder(u).first << " " << this->m_embedder(v).second << " lineto"<<std::endl;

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
    x_min = (*begin).second.first; 
    x_max = (*begin).second.first;
    y_min = (*begin).second.second; 
    y_max = (*begin).second.second;

    for(InputIterator it = begin; it != end; it++)
      {
	if((*it).second.first < x_min)
	  x_min = (*it).second.first;
	if((*it).second.first > x_max)
	  x_max = (*it).second.first;
	if((*it).second.second < y_min)
	  y_min = (*it).second.second;
	if((*it).second.second > y_max)
	  y_max = (*it).second.second;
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

    //draw y axis
    double new_y_min = y_min*this->m_embedder.get_y_dilatation() + this->m_embedder.get_y_shift();
    double new_y_max = y_max*this->m_embedder.get_y_dilatation() + this->m_embedder.get_y_shift();
    *this->m_out <<"newpath"<<std::endl;
    *this->m_out  << 1 << " " << new_y_min << " moveto" << std::endl;
    *this->m_out  << 1 << " " << new_y_max << " lineto"<<std::endl;
    *this->m_out <<"0 0 0 setrgbcolor"<<std::endl;
    *this->m_out <<"1 setlinewidth"<<std::endl;
    *this->m_out <<"stroke"<<std::endl;
    for(double value = new_y_min; value <= new_y_max; value += (new_y_max - new_y_min)/10)
      {
	double energy = floor((value - this->m_embedder.get_y_shift())/this->m_embedder.get_y_dilatation());
	
	*this->m_out <<"newpath"<<std::endl;
	*this->m_out << 0 << " " << energy*this->m_embedder.get_y_dilatation() + this->m_embedder.get_y_shift() << " moveto" << std::endl;
	*this->m_out << 2 << " " << energy*this->m_embedder.get_y_dilatation() + this->m_embedder.get_y_shift() << " lineto"<<std::endl;
	*this->m_out << "0 0 0 setrgbcolor" <<std::endl;
	*this->m_out << "1 setlinewidth" << std::endl;
	*this->m_out << "/Helvetica findfont" << std::endl;
	*this->m_out << "12 scalefont" << std::endl;
	*this->m_out << "setfont" << std::endl;;
	*this->m_out << "(" << energy << ") show" << std::endl;
	*this->m_out << "stroke" << std::endl;
      }
  }

  inline void finalize(void)
  {
  }
  
};

#endif


#ifndef _DISCONNECTIVITY_FOREST_DRAWER_EPS_HPP_
#define _DISCONNECTIVITY_FOREST_DRAWER_EPS_HPP_

#include<iostream>

//how to select colors // how to select labels ???

namespace SBL
{

  namespace IO
  {

    template <class DisconnectivityForestTraits, class GraphEmbedder>
    class T_Disconnectivity_forest_drawer_eps
    {

      typedef typename DisconnectivityForestTraits::Graph Forest;

      //Attributes

    private:

      GraphEmbedder&       m_embedder;

      std::ostream*        m_out;

      bool                 m_is_straight_edge;

      //Constructors

    public:

      inline T_Disconnectivity_forest_drawer_eps(GraphEmbedder& embedder,
					       std::ostream& out = std::cout)
	: m_embedder(embedder),
	  m_out(&out),
	  m_is_straight_edge(true)
      {
	this->initialize(this->m_embedder.coordinates_begin(), this->m_embedder.coordinates_end());
      }

      inline ~T_Disconnectivity_forest_drawer_eps(void)
      {
	this->finalize();
      }

      //Settings

    public:

      inline void set_straight_edges(bool b)
      {
	this->m_is_straight_edge = b;
      }

      //Functors

    public:

      template <class Vertex>
      inline void operator()(Vertex v)const
      {		
	double x = this->m_embedder(v).first;
	double y = this->m_embedder(v).second;
	double h = 0.1;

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
	*this->m_out <<"0.1 setlinewidth"<<std::endl;
	*this->m_out <<"stroke"<<std::endl;

	//associated data (outside the node)
	*this->m_out <<"0 0 0 setrgbcolor"<<std::endl;
	*this->m_out <<"/Helvetica findfont"<<std::endl;
	*this->m_out <<"12 scalefont"<<std::endl;
	*this->m_out <<"setfont"<<std::endl;
	*this->m_out <<"newpath"<<std::endl;
	*this->m_out <<(x+25)<<" "<<(y+5)<<" moveto"<<std::endl;
	//*this->m_out <<"("<<n<< ") show"<<std::endl;
	*this->m_out <<"0.1 setlinewidth"<<std::endl;
	*this->m_out <<"0.1 setgray"<<std::endl;
	*this->m_out <<"stroke"<<std::endl;
	*this->m_out <<"fill"<<std::endl;
      }

      template <class Vertex>
      inline void operator()(Vertex u, Vertex v, Forest& G)const
      {
	// height = this->m_embedder.get_y_dilatation()*height + this->m_embedder.get_y_shift();
	*this->m_out <<"newpath"<<std::endl;
	*this->m_out  << this->m_embedder(u).first << " " << this->m_embedder(u).second << " moveto" << std::endl;

	// if(this->m_is_straight_edge)
	//   {
	    // *this->m_out  << (this->m_embedder(v).first + this->m_embedder(u).first)/2 << " " << height << " lineto"<<std::endl;
	    // *this->m_out  << this->m_embedder(v).first << " " << this->m_embedder(v).second << " lineto"<<std::endl;
	//   }
	// else
	//   {
	//     *this->m_out  << this->m_embedder(u).first << " " << height << " lineto"<<std::endl;
	//     *this->m_out  << this->m_embedder(v).first << " " << height << " lineto"<<std::endl;
	//     *this->m_out  << this->m_embedder(v).first << " " << this->m_embedder(v).second << " lineto"<<std::endl;
	//   }
	
	double x, y;
	this->get_bounding_box_of_subtrees_on_side_of_v(u, v, G, x, y);
	*this->m_out  << (x + this->m_embedder(v).first) / 2 << " " << (y + this->m_embedder(u).second) / 2 << " lineto"<<std::endl;
	

	*this->m_out  << this->m_embedder(v).first << " " << this->m_embedder(v).second << " lineto"<<std::endl;
	*this->m_out <<"0 0 0 setrgbcolor"<<std::endl;
	*this->m_out <<"0.4 setlinewidth"<<std::endl;
	*this->m_out <<"stroke"<<std::endl;
      }

    private:   

      template <class Vertex>
      inline bool get_bounding_box_of_subtrees_on_side_of_v(Vertex root, Vertex v, Forest& G, double& x, double& y)const
      {
	x = this->m_embedder(v).first; 
	y = this->m_embedder(v).second;

	std::stack<Vertex> vertices;
	vertices.push(root);

	bool is_at_left_of_root = (this->m_embedder(root).first > this->m_embedder(v).first);
	bool is_at_bottom_of_root = (this->m_embedder(root).second > this->m_embedder(v).second);
	bool is_init = true;

	while(!vertices.empty())
	  {
	    Vertex u = vertices.top();
	    vertices.pop();
	    std::vector<Vertex> incident_vertices;
	    std::copy(boost::adjacent_vertices(u, G).first, boost::adjacent_vertices(u, G).second, std::back_inserter(incident_vertices));
	    for(unsigned i = 0; i < incident_vertices.size(); i++)
	      {
		if(incident_vertices[i] != v)
		  vertices.push(incident_vertices[i]);

		if(is_at_left_of_root == (this->m_embedder(v).first > this->m_embedder(incident_vertices[i]).first)  &&
		   is_at_left_of_root == (this->m_embedder(incident_vertices[i]).first > x))
		  x = this->m_embedder(incident_vertices[i]).first;
		if(is_at_bottom_of_root == (this->m_embedder(root).second > this->m_embedder(incident_vertices[i]).second) && 
		   is_at_bottom_of_root == (this->m_embedder(incident_vertices[i]).second > y))
		  y = this->m_embedder(incident_vertices[i]).second;
	      }
	  }

	return is_init;
      }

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
      }

      template <class InputIterator>
      inline void initialize(InputIterator begin, InputIterator end)
      {
	*this->m_out << "%%PS-Adobe-3.0 EPSF-3.0" << std::endl;
	*this->m_out << "%%Creator: someone or something" << std::endl;
	*this->m_out << "%%BoundingBox: 0 0 600 600" << std::endl;
	*this->m_out << "%%LanguageLevel: 2" << std::endl;
	*this->m_out << "%%Pages: 1" << std::endl;
	*this->m_out << "%%DocumentData: Clean7Bit" << std::endl;

	double x_min, x_max, y_min, y_max;
	this->get_bounding_box(begin, end, x_min, x_max, y_min, y_max);

	if(x_max == x_min)
	  return;

	this->m_embedder.set_x_dilatation(500/(x_max - x_min));
	this->m_embedder.set_x_shift(-x_min*this->m_embedder.get_x_dilatation() + 50);
	this->m_embedder.set_y_dilatation(500/(y_max - y_min));
	this->m_embedder.set_y_shift(-y_min*this->m_embedder.get_y_dilatation() + 50);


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
	    *this->m_out << "16 scalefont" << std::endl;
	    *this->m_out << "setfont" << std::endl;;
	    *this->m_out << "(" << energy << ") show" << std::endl;
	    *this->m_out << "stroke" << std::endl;
	  }
      }

      inline void finalize(void)
      {
      }
  
    };

  }

}

#endif


#ifndef _DISCONNECTIVITY_FOREST_DRAWER_EPS_WITH_INFO_HPP_
#define _DISCONNECTIVITY_FOREST_DRAWER_EPS_WITH_INFO_HPP_

#include<iostream>

#include<cassert>

#include<stack>

#include<vector>

#include<boost/graph/adjacency_list.hpp>

//how to select colors // how to select labels ???

namespace SBL
{

  namespace IO
  {

    template <class Forest, class GraphEmbedder>
    class T_Disconnectivity_forest_drawer_eps_with_info
    {

      //Attributes

    private:

      GraphEmbedder&       m_embedder;

      std::ostream*        m_out;

      bool                 m_is_straight_edge;

      double               m_edge_width;

      double               m_info_y;

      double               m_width;
      
      //Constructors

    public:

      inline T_Disconnectivity_forest_drawer_eps_with_info(GraphEmbedder& embedder,
					       std::ostream& out = std::cout)
	: m_embedder(embedder),
	  m_out(&out),
	  m_is_straight_edge(true),
	  m_edge_width(0.1)
      {
	this->initialize(this->m_embedder.coordinates_begin(), this->m_embedder.coordinates_end());
      }

      inline ~T_Disconnectivity_forest_drawer_eps_with_info(void)
      {
	this->finalize();
      }

      //Settings

    public:

      inline void set_straight_edges(bool b)
      {
	this->m_is_straight_edge = b;
      }

      inline void set_edge_width(double w)
      {
	assert(w > 0);
	this->m_edge_width = w;
      }

    private:
      void bwr_interpolate(double p,float & r,float & g, float & b)const{
        float rcolor[]={1., .9, 0.};
        float gcolor[]={0., .9, 0.};
        float bcolor[]={0., .9, 1.};
        
        int i;
        if(p<0.5){
          p*=2.;
          i=0;
        }else{
          p=1.-(p-0.5)*2.;
          i=2;
        }

        r=p*rcolor[1] + (1-p)*rcolor[i];
        g=p*gcolor[1] + (1-p)*gcolor[i];
        b=p*bcolor[1] + (1-p)*bcolor[i];
        
      }
      
      //Functors
      
    public:

      template <class BincolorSizeListMap>
      void getSizeAndP(BincolorSizeListMap & bincolSizeListMap,typename BincolorSizeListMap::key_type idx,
                      double & size, double & p)const{
        typedef typename BincolorSizeListMap::mapped_type BSL;
        typedef typename BincolorSizeListMap::key_type index_T;
        
        typedef typename BSL::IndexList_T IndexList;
        //typedef typename BSL::BinColor_T BinColor;
        //typedef typename BSL::InfoSize_T InfoSize;

        BSL bsl= bincolSizeListMap[idx];
        size=bsl.size;
        p=bsl.bincolor;
        
        //iterate over gathered vertices
        //add all the bin colors and normalize
        //add all the contributions and normalize
        for(typename IndexList::iterator it=bsl.indexlist.begin();it!=bsl.indexlist.end();it++){
          BSL bsl2=bincolSizeListMap[*it];
          p+=bsl2.bincolor;
          size+=bsl2.size;
        }
        p/=(double)bsl.indexlist.size()+1.; //+1 because of v itself
        size/=(double)bsl.indexlist.size()+1.; //+1 because of v itself
      }
        
      
      
      // here I draw the rectangle associated to the corresponfing vertex
      // x : m_embedder(v) returns (x,y)
      // y : around the hardcoded 600
      // width: get_delta_x
      // height: should represent total divergence (mass and divergence per point) or just mass?
      // these infos are in the map passed as parameter
      // this map is indexed by vertex index not vertex id
      // idx: index of v
      template <class Vertex, class BincolorSizeListMap>
      inline void operator()(Vertex v ,BincolorSizeListMap & bincolSizeListMap, 
                             typename BincolorSizeListMap::key_type idx, double maxSize)const
      {		
   
        
        double p;
        double size;
        
        getSizeAndP(bincolSizeListMap,idx,size,p);

        
        //get the interpolated color from 
        float r,g,b;
        bwr_interpolate(p,r,g,b);
        

        
        double width = std::min(this->m_embedder.get_delta_x(),10.0 );
        double x = this->m_embedder(v).first - width/2.;
        double y = m_info_y;

        double h=500. * size/maxSize ;
        
        double xr=x+width;
        double yu=y+h;
        
	//int c = 9;
		
	//colorbox of the node
	*this->m_out << "newpath"<<std::endl;
	*this->m_out << x << " " << y << " moveto"<<std::endl;
	*this->m_out << x << " " << yu << " lineto"<<std::endl;
	*this->m_out << xr << " "   << yu << " lineto"<<std::endl;
        *this->m_out << xr << " "   << y << " lineto"<<std::endl;
	*this->m_out <<"closepath"<<std::endl;
	*this->m_out <<"gsave"<<std::endl;
	*this->m_out << r << " " << g << " " << b << " setrgbcolor"<<std::endl;
	*this->m_out <<"fill"<<std::endl;
	*this->m_out <<"grestore"<<std::endl;
	//*this->m_out <<"0 0 0 setrgbcolor"<<std::endl;
        *this->m_out << r << " " << g << " " << b << " setrgbcolor"<<std::endl;
	*this->m_out <<"0 setlinewidth"<<std::endl;
	*this->m_out <<"stroke"<<std::endl;

        
        y = this->m_embedder(v).second;
        yu = y+width;
        
        //colorbox of the node
        *this->m_out << "newpath"<<std::endl;
        *this->m_out << x << " " << y << " moveto"<<std::endl;
        *this->m_out << x << " " << yu << " lineto"<<std::endl;
        *this->m_out << xr << " "   << yu << " lineto"<<std::endl;
        *this->m_out << xr << " "   << y << " lineto"<<std::endl;
        *this->m_out <<"closepath"<<std::endl;
        *this->m_out <<"gsave"<<std::endl;
        //*this->m_out << r << " " << g << " " << b << " setrgbcolor"<<std::endl;
         *this->m_out <<"0 0 0 setrgbcolor"<<std::endl;
       *this->m_out <<"fill"<<std::endl;
        *this->m_out <<"grestore"<<std::endl;
        *this->m_out <<"0 0 0 setrgbcolor"<<std::endl;
        //*this->m_out << r << " " << g << " " << b << " setrgbcolor"<<std::endl;
        *this->m_out <<"0 setlinewidth"<<std::endl;
        *this->m_out <<"stroke"<<std::endl;

        y = m_info_y-1.;
        double yb = this->m_embedder(v).second+width+1;
        x = x + width/2.;
        //colorbox of the node
        *this->m_out << "newpath"<<std::endl;
        *this->m_out << x << " " << y << " moveto"<<std::endl;
        *this->m_out << x << " " << yb << " lineto"<<std::endl;
        //*this->m_out <<"closepath"<<std::endl;
        *this->m_out <<"gsave"<<std::endl;
        //*this->m_out << r << " " << g << " " << b << " setrgbcolor"<<std::endl;
        // *this->m_out <<"0 0 0 setrgbcolor"<<std::endl;
        //*this->m_out <<"fill"<<std::endl;
        *this->m_out <<"grestore"<<std::endl;
        *this->m_out <<"0.2 0.5 0.2 setrgbcolor"<<std::endl;
        //*this->m_out << r << " " << g << " " << b << " setrgbcolor"<<std::endl;
        *this->m_out << this->m_edge_width <<" setlinewidth"<<std::endl;
        *this->m_out << "[20 10] 10 setdash"<<std::endl;
        *this->m_out <<"stroke"<<std::endl;
        
        
        
      }

      template <class Vertex>
      inline void operator()(Vertex u, Vertex v, Forest& G)const
      {
	*this->m_out <<"newpath"<<std::endl;
	*this->m_out  << this->m_embedder(u).first << " " << this->m_embedder(u).second << " moveto" << std::endl;
	double x, y;
	this->get_bounding_box_of_subtrees_on_side_of_v(u, v, G, x, y);
	*this->m_out << (x + this->m_embedder(v).first) / 2 << " " << (y + this->m_embedder(u).second) / 2 << " lineto"<<std::endl;
	*this->m_out << this->m_embedder(v).first << " " << this->m_embedder(v).second << " lineto"<<std::endl;
	*this->m_out << "0 0 0 setrgbcolor"<<std::endl;
	*this->m_out << this->m_edge_width << " setlinewidth"<<std::endl;
	*this->m_out << "stroke"<<std::endl;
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
//	*this->m_out << "%%BoundingBox: 0 0 600 600" << std::endl;
        m_width = 600;
        m_info_y = 600;
        *this->m_out << "%%BoundingBox: 0 0 "<< m_width <<" "<< m_info_y + 600<< std::endl;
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


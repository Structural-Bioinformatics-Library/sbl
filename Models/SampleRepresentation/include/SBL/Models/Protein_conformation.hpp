#ifndef _PROTEIN_CONFORMATION_HPP_
#define _PROTEIN_CONFORMATION_HPP_


template <class LinearKernelD> class T_Protein_conformation: public typename LinearKernelD::Point_d{
  
public:
  
  typedef T_Protein_conformation<LinearKernelD>           Protein_conformation;
  
  // geometric types
  typedef LinearKernelD                            Linear_kernel_d;
  typedef typename LinearKernelD::FT               FT;
  typedef typename LinearKernelD::Point_d          Point_d;
  typedef typename LinearKernelD::Vector_d         Vector_d;  

protected:


  //!Time stamp in the simulation
  unsigned m_time;

  //!Index of the frame in the simulation
  long m_frame_index;

public:
  T_Protein_conformation(){}
  T_Protein_conformation(const Point_d& p) : conf(p){}
  

  
  ///returns the cartesian coordinates of a conformation
  double cartesian(unsigned int i)const {return conf.cartesian(i);}
  ///
  template <typename Point>
  void point_3n(std::list<Point>&  struct_3n){
    struct_3n.clear();
    Point atom;
    for( unsigned int i=0;i<this->dimension();i+=3){
      // atom(conf.cartesian(i),conf.cartesian(i+1),conf.cartesian(i+2));
      struct_3n.push_back(Point(conf.cartesian(i),conf.cartesian(i+1),conf.cartesian(i+2)));
    }
  }

  

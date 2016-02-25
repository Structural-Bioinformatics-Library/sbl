#ifndef _PERSISTENCE_TOOLBOX_HPP_
#define _PERSISTENCE_TOOLBOX_HPP_

#include <boost/format.hpp>
#include <assert.h>
#include <fstream> 

class Persistence_diagram_DS{
public:
  typedef typename std::pair<double, double>                                   Interval;
  typedef std::list< Interval >                                                Intervals; 



  struct Compare_intervals_wrt_persistence{
 
  public:
    bool operator()(const Interval i1 , const Interval i2){
      double p1 = i1.second -i1.first;
      double p2 = i2.second -i2.first;
      assert(p1!=p2);
      return p1>p2;
    }
  };
protected:

  Intervals& m_ps_intervals;
public: 

  Persistence_diagram_DS( Intervals& ps_intervals) : 
  m_ps_intervals(ps_intervals){
  }

  
public: 

  void push_back(const Interval& interval)
  {
    this->m_ps_intervals.push_back(interval);
  }

  void compute_persistence_diagram(const std::string& prefix){

    std::string output_file;
    dump_ps_intervals(prefix, output_file);
    plot_ps_intervals(prefix, output_file);
}
  void dump_ps_intervals(const std::string& prefix, std::string& filename){
    
    filename  = prefix + ".intervals";
    std::ofstream fp(filename.c_str(), std::ios::out);

    assert(m_ps_intervals.begin() != m_ps_intervals.end());
    Intervals::iterator ib = m_ps_intervals.begin(), ie = m_ps_intervals.end();
    for(; ib  != ie; ib++){

      boost::format fm("%.3f %.3f\n");
      fm % (*ib).first % (*ib).second;
      fp << fm.str();
    }

    fp.close();
  }
  void plot_ps_intervals(const std::string& prefix, const std::string& filename){

    std::string filename_plot = prefix + ".plot";
    std::ofstream fp_plot(filename_plot.c_str());
    fp_plot <<"set term postscript eps 18 \n set output '"<< prefix
				  <<"_PD.eps'\n plot x, \""<<filename<<"\" using 1:2 with points title \"Persistence intervals\"";
    fp_plot.close();
    boost::format cmd("gnuplot < %s");
    cmd % filename_plot;
    system(cmd.str().c_str());
  }
  void sort_intervals()
  {
    m_ps_intervals.sort(Compare_intervals_wrt_persistence());
  } 
  double compute_pers_delta(unsigned nb_of_clusters){
    sort_intervals();
    Intervals::iterator ib = m_ps_intervals.begin();
    advance(ib, nb_of_clusters-1);
    double pers_delta =  (*ib).second-(*ib).first;
    return pers_delta;
  }
  double bottleneck_distance(){
    //from files
    return 0;
}
	
};
#endif

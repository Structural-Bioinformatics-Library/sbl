#ifndef _APPLICATION_MANAGER_VISU_H_
#define _APPLICATION_MANAGER_VISU_H_

#include <QWidget>
#include <QString>

#include "Instantiations_opt_visu.hpp"

//Here, the application manager visu has to inherit from application
//manager blind
class Application_manager_visu : public QWidget, public saMSDiag_manager{
  
  typedef saMSDiag_traits::Energy_landscape_graph Energy_landscape_graph;
  typedef saMSDiag_traits::Morse_decomposition_algo::MD_DS Morse_decomposition_data_structure;
  typedef saMSDiag_traits::Morse_complex          Morse_complex;
  typedef saMSDiag_traits::Morse_sample           Morse_sample;
  typedef std::vector<Morse_sample*>              Morse_sample_ptr_vector;

  //for .moc generation objects for slot and signals. This is required
  //by the automoc compilator
  Q_OBJECT

  //Constructors

  public:

  Application_manager_visu(QWidget* parent): QWidget(parent),
					     saMSDiag_manager(){}

  //methods

public:


  void parse_command_line(int argc, char*argv[]){
    //overload the parser of application manager blind. Should be:
    saMSDiag_manager::parse_command_line(argc, argv);
  }

  void run_application(){
    saMSDiag_manager::run_application();
    emit(sendEnergyLandscapeGraph(this->m_el_graph));
    emit(sendComputedCP(this->m_morse_complex));
    emit(sendRealCP(this->m_real_critical_points));
    emit(sendMDDS(&this->m_morse_decomposition->get_md_ds()));
    emit(sendNumberOfSamples(this->m_el_graph.size()));
  }

signals:

  void sendEnergyLandscapeGraph(const Energy_landscape_graph&);
  void sendMDDS(Morse_decomposition_data_structure*);
  void sendRealCP(const Morse_sample_ptr_vector&);
  void sendComputedCP(const Morse_complex&);
  void sendNumberOfSamples(int);

};


#endif

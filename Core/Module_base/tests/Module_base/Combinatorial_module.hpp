// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                
//                
#include <SBL/Modules/Module_base.hpp>

// In the sequel, we provide a module computing the combinatorial of two integers
template <class Dummy = void>
class T_Combinatorial_module : public SBL::Modules::Module_base
{
public:

  //First, define the input and output types
  
  static int         s_number_1;   //Input type: natural number  
  
  static int         s_number_2;   //Input type: natural number  

  unsigned    m_combinatorial;//Output type: for the factorial

  //Second, define the command line options of the module

  T_Combinatorial_module(void)
    : SBL::Modules::Module_base(), m_combinatorial(1)
  {
  }

  T_Combinatorial_module(const T_Combinatorial_module<Dummy>& other)
  {
  }

  boost::program_options::options_description add_options(void)const
  {
    boost::program_options::options_description options("Combinatorial Options");
    options.add_options()
      ("upper", boost::program_options::value<int>(&T_Combinatorial_module<Dummy>::s_number_1), "Input upper number")
      ("lower", boost::program_options::value<int>(&T_Combinatorial_module<Dummy>::s_number_2), "Input lower number");
    return options;
  }

  // Third, re-implement the required functions, which are virtual in the base class

  void run(unsigned verbose, std::ostream& out)
  {
    int f1 = 1;
    for(int i = 1; i <= T_Combinatorial_module<Dummy>::s_number_1; i++)
      f1 *= i;
    int f2 = 1;
    for(int i = 1; i <= T_Combinatorial_module<Dummy>::s_number_2; i++)
      f2 *= i;
    int f3 = 1;
    for(int i = 1; i <= (T_Combinatorial_module<Dummy>::s_number_1 - T_Combinatorial_module<Dummy>::s_number_2); i++)
      f3 *= i;

    this->m_combinatorial = f1 / (f2*f3);
  }

  bool is_runnable(void)const
  {
    return T_Combinatorial_module<Dummy>::s_number_1 > 0 && T_Combinatorial_module<Dummy>::s_number_2 >= 0 && T_Combinatorial_module<Dummy>::s_number_1 > T_Combinatorial_module<Dummy>::s_number_2;
  }

  void statistics(std::ostream& out)
  {
    out << "Combinatorial of " << T_Combinatorial_module<Dummy>::s_number_1 << " over " << T_Combinatorial_module<Dummy>::s_number_2 << " is: " << this->m_combinatorial << std::endl;
  }

  T_Combinatorial_module<Dummy>* clone(void)const
  {
    return new T_Combinatorial_module<Dummy>(*this);
  }

  std::string get_name(void)const
  {
    return "T_Combinatorial_module";
  }

};//end Combinatorial_module


template <class Dummy>
int T_Combinatorial_module<Dummy>::s_number_1 = -1;

template <class Dummy>
int T_Combinatorial_module<Dummy>::s_number_2 = -1;


class Combinatorial_module : public T_Combinatorial_module<> {};

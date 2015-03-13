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

// In the sequel, we provide a module computing the factorial of an integer
template <class Dummy = void>
class T_Factorial_module : public SBL::Modules::Module_base
{
public:

  //First, define the input and output types
  
  static int  s_number;   //Input type: natural number  

  int         m_number;

  unsigned    m_factorial;//Output type: for the factorial

  //Second, define the command line options of the module

  T_Factorial_module(void)
    : SBL::Modules::Module_base(), m_factorial(1), m_number(-1)
  {
    SBL::Modules::Module_base::get_options()->add_options()
      ("number,n", boost::program_options::value<int>(&T_Factorial_module<Dummy>::s_number), "Input number whose factorial is computed");
  }

  T_Factorial_module(const T_Factorial_module<Dummy>& other)
    : m_number(other.m_number)
  {
  }

  boost::program_options::options_description add_options(void)const
  {
    boost::program_options::options_description options("Factorial Options");
    options.add_options()
      ("number,n", boost::program_options::value<int>(&T_Factorial_module<Dummy>::s_number), "Input number whose factorial is computed");
    return options;
  }

  // Third, re-implement the required functions, which are virtual in the base class
  void run(bool verbose, std::ostream& out)
  {
    if(m_number < 0)
      m_number =  T_Factorial_module<Dummy>::s_number;
    this->m_factorial = 1;
    for(int i = 1; i <= m_number; i++)
      this->m_factorial *= i;
  }

  bool is_runnable(void)const
  {
    return T_Factorial_module<Dummy>::s_number >= 0;
  }

  void statistics(std::ostream& out)
  {
    out << "Factorial of " << m_number << " is: " << this->m_factorial << std::endl;
  }

  T_Factorial_module<Dummy>* clone(void)const
  {
    return new T_Factorial_module<Dummy>(*this);
  }

  std::string get_name(void)const
  {
    return "T_Factorial_module";
  }

};//end Factorial_module

template <class Dummy>
int T_Factorial_module<Dummy>::s_number = -1;

class Factorial_module : public T_Factorial_module<>{};

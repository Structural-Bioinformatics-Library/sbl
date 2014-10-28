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
class Factorial_module : public SBL::Modules::Module_base
{
public:

  //First, define the input and output types
  
  int         m_number;   //Input type: natural number  

  unsigned    m_factorial;//Output type: for the factorial

  //Second, define the command line options of the module

  Factorial_module(void)
    : SBL::Modules::Module_base("Factorial Options"), m_number(-1), m_factorial(1)
  {
    SBL::Modules::Module_base::get_options()->add_options()
      ("number,n", boost::program_options::value<int>(&this->m_number), "Input number whose factorial is computed");
  }

  Factorial_module(const Factorial_module& other)
    : m_number(other.m_number)
  {
  }

  // Third, re-implement the required functions, which are virtual in the base class
  void run(bool verbose, std::ostream& out)
  {
    this->m_factorial = 1;
    for(int i = 1; i <= this->m_number; i++)
      this->m_factorial *= i;
  }

  bool is_runnable(void)const
  {
    return this->m_number >= 0;
  }

  void statistics(std::ostream& out)
  {
    out << "Factorial of " << this->m_number << " is: " << this->m_factorial << std::endl;
  }

  Factorial_module* clone(void)const
  {
    return new Factorial_module(*this);
  }

  std::string get_name(void)const
  {
    return "Factorial_module";
  }

};//end Factorial_module

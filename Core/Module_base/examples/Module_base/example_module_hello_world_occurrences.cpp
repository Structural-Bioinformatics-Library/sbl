#include <SBL/Modules/Module_base.hpp>
#include <cctype>
#include <map>

class Hello_world_module : public SBL::Modules::Module_base
{
public:
  std::string* m_sentence;
  Hello_world_module():SBL::Modules::Module_base(),m_sentence(NULL){}
  bool is_runnable()const{return this->m_sentence != NULL;}
  void run(unsigned verbose, std::ostream& out)
  {
    if(verbose)
      out << *this->m_sentence << std::endl;
  }
};

class Occurrences_module : public SBL::Modules::Module_base
{
public:
  std::string* m_sentence;
  std::map<char, unsigned> m_occurrences;
  Occurrences_module():SBL::Modules::Module_base(),m_sentence(NULL){}
  bool is_runnable()const{return this->m_sentence != NULL;}
  void run(unsigned verbose, std::ostream& out)
  {
    for(unsigned i = 0; i < str.size(); i++)
      if(this->m_occurrences.find(tolower(str[i])) == this->m_occurrences.end())
	this->m_occurrences[tolower(str[i])] = 1;
      else
	this->m_occurrences[tolower(str[i])]++;
  }
  void statistics(std::ostream& out)
  {
    std::cout << "-- Occurrences :" << std::endl;
    for(std::map<char, unsigned>::const_iterator it = this->m_occurrences.begin(); it != this->m_occurrences.end(); it++)
      std::cout << (*it).first << " : "  << (*it).second << std::endl;
  }
};

class Workflow : public SBL::Modules::Module_based_workflow
{
  static void set_sentence(Hello_world_module* out, Occurrences_module* in)
  {in->m_sentence = out->m_sentence;}
public:
  Workflow(): SBL::Modules::Module_based_workflow("example_workflow_hello_world_occurrences")
  {
    SBL::Modules::Module_based_workflow::Vertex u = this->register_module<Hello_world_module>("Hello World");
    SBL::Modules::Module_based_workflow::Vertex v = this->register_module<Occurrences_module>("Occurrences");
    this->set_start_module(u);
    this->make_module_flow(u, v, &set_sentence, "sentence");
    this->get_module(u)->m_sentence = "Hello World";
  }
};

int main(int argc, char *argv[])
{
  Hello_world_module module;
  module.run(1, std::cout);
  return 0;
}

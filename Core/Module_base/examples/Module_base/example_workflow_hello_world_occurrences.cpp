#include <SBL/Modules/Module_based_workflow.hpp>
#include <cctype>

class Hello_world_module : public SBL::Modules::Module_base
{
public:
  static std::string sentence;
  void run(unsigned verbose, std::ostream& out)
  {if(verbose) out << sentence << std::endl;}
  boost::program_options::options_description add_options(void)const 
  {
    boost::program_options::options_description options("Hello World");
    options.add_options()("sentence", boost::program_options::value<std::string>(&sentence), "Input sentence");
    return options;
  }
};
std::string Hello_world_module::sentence = "";

class Occurrences_module : public SBL::Modules::Module_base
{  
public:
  std::string              sentence;
  std::map<char, unsigned> occurrences;
  void run(unsigned verbose, std::ostream& out)
  {
    for(unsigned i = 0; i < sentence.size(); i++)
      if(occurrences.find(tolower(sentence[i])) == occurrences.end())
	occurrences[tolower(sentence[i])] = 1;
      else
	occurrences[tolower(sentence[i])]++;
  }
  void statistics(std::ostream& out)
  {
    out << "-- Occurrences :" << std::endl;
    for(std::map<char, unsigned>::const_iterator it = occurrences.begin(); it != occurrences.end(); it++)
      out << (*it).first << " : "  << (*it).second << std::endl;
  }
};

class Workflow : public SBL::Modules::Module_based_workflow
{  
  //Method connecting the two modules : it sets the sentence from
  //Hello_world_module as the sentence of Occurences_module.
  static void set_sentence(Hello_world_module* in, Occurrences_module* out)
  {
    out->sentence = in->sentence;
  }
  
public:
  
  //Constructor building the workflow by registering the modules and connecting them.
  Workflow(): SBL::Modules::Module_based_workflow("example_workflow_hello_world_occurrences")
  {
    SBL::Modules::Module_based_workflow::Vertex u = this->register_module<Hello_world_module>("Hello World Module");
    SBL::Modules::Module_based_workflow::Vertex v = this->register_module<Occurrences_module>("Occurrences Module");
    this->set_start_module(u);
    this->make_module_flow(u, v, &set_sentence, "sentence");
  }
};

int main(int argc, char *argv[])
{
  Workflow workflow;
  workflow.parse_command_line(argc, argv);
  workflow.start();
  return 0;
}

#include <SBL/Modules/Module_based_workflow.hpp>
#include <SBL/Modules/Modules_collection.hpp>
#include <cctype>

class Sentences_loader : public SBL::IO::Loader_base
{
public:
  static std::vector<std::string> sentences;
  boost::program_options::options_description add_options(void)const 
  {
    boost::program_options::options_description options("Sentences Loader");
    options.add_options()("sentences", boost::program_options::value<std::vector<std::string> >(&sentences), "Input sentences");
    return options;
  }
};
std::vector<std::string> Sentences_loader::sentences;

class Hello_world_module : public SBL::Modules::Module_base
{
public:
  std::string sentence;
  void run(unsigned verbose, std::ostream& out)
  {if(verbose) out << sentence << std::endl;}
};
  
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

class Set_sentence
{
public:
  void operator()(Hello_world_module& hw, const std::string& sentence)
  {
    hw.sentence = sentence;
    hw.set_module_instance_name(sentence);
  }
  void operator()(Occurrences_module& occ, const Hello_world_module* hw)
  {
    occ.sentence = hw->sentence;
    occ.set_module_instance_name(hw->sentence);
  }
};

class Workflow : public SBL::Modules::Module_based_workflow
{
  typedef SBL::Modules::T_Modules_collection<Hello_world_module, Set_sentence>  Hello_world_modules_collection;
  typedef SBL::Modules::T_Modules_collection<Occurrences_module, Set_sentence>  Occurrences_modules_collection;
  Sentences_loader loader;
  SBL::Modules::Module_based_workflow::Vertex u;
  
  //Method connecting the two modules : it sets the sentence from
  //Hello_world_module as the sentence of Occurences_module.
  static void set_sentences(Hello_world_modules_collection* out, Occurrences_modules_collection* in)
  {in->set_individual_inputs(out->modules_begin(), out->modules_end());}
  
public:
  
  //Constructor building the workflow by registering the modules and connecting them.
  Workflow(): SBL::Modules::Module_based_workflow("example_workflow_hello_world_occurrences")
  {
    this->register_loader(loader, "Sentences Loader");
    u = this->register_module<Hello_world_modules_collection>("Hello World Collection");
    SBL::Modules::Module_based_workflow::Vertex v = this->register_module<Occurrences_modules_collection>("Occurrences Collection");
    this->set_start_module(u);
    this->make_module_flow(u, v, &set_sentences, "sentences");
  }

  void initialize()
  {
    ((Hello_world_modules_collection&)this->get_module(u)).set_individual_inputs
      (loader.sentences.begin(), loader.sentences.end());
  }
};

int main(int argc, char *argv[])
{
  Workflow workflow;
  workflow.parse_command_line(argc, argv);
  workflow.load();
  workflow.initialize();  
  workflow.start();
  return 0;
}

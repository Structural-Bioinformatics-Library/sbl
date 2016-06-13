#include <SBL/Modules/Module_based_workflow.hpp>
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
  bool check_options(std::string& message)const 
  {
    if(sentences.size() != 2)
      {
	message = "Error : you should provide exactly 2 sentences";
	return false;
      }
    return true;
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

class Workflow : public SBL::Modules::Module_based_workflow
{
  Sentences_loader loader;
  SBL::Modules::Module_based_workflow::Vertex u;
  SBL::Modules::Module_based_workflow::Vertex v;
  
  //Method connecting the two modules : it sets the sentence from
  //Hello_world_module as the sentence of Occurences_module.
  static void set_sentence(Hello_world_module* out, Occurrences_module* in)
  {in->sentence = out->sentence;}
  
public:
  
  //Constructor building the workflow by registering the modules and connecting them.
  Workflow(): SBL::Modules::Module_based_workflow("example_workflow_hello_world_occurrences")
  {
    this->register_loader(loader, "Sentences Loader");
    u = this->register_module<Hello_world_module>("Hello World Module 1");
    v = this->register_module<Hello_world_module>("Hello World Module 2");
    SBL::Modules::Module_based_workflow::Vertex w = this->register_module<Occurrences_module>("Occurrences Module");
    this->set_start_module(u);
    this->set_start_module(v);
    this->make_module_flow(u, w, &set_sentence, "sentence");
    this->make_module_flow(v, w, &set_sentence, "sentence");
  }

  void initialize()
  {
    ((Hello_world_module&)this->get_module(u)).sentence = loader.sentences[0];
    ((Hello_world_module&)this->get_module(v)).sentence = loader.sentences[1];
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

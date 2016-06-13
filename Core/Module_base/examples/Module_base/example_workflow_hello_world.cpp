#include <SBL/Modules/Module_based_workflow.hpp>

class Hello_world_module : public SBL::Modules::Module_base
{
public:
  void run(unsigned verbose, std::ostream& out)
  {
    if(verbose)
      out << "Hello World !" << std::endl;
  }
};

class Workflow : public SBL::Modules::Module_based_workflow
{
public:
  Workflow(): SBL::Modules::Module_based_workflow("example_workflow_hello_world")
  {
    SBL::Modules::Module_based_workflow::Vertex v = this->register_module<Hello_world_module>("Hello World");
    this->set_start_module(v);
  }
};

int main(int argc, char *argv[])
{
  Workflow workflow;
  workflow.parse_command_line(argc, argv);
  workflow.start();
  return 0;
}

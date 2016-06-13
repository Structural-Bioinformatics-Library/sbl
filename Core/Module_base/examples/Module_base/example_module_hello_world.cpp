#include <SBL/Modules/Module_base.hpp>

class Hello_world_module : public SBL::Modules::Module_base
{
public:
  void run(unsigned verbose, std::ostream& out)
  {
    if(verbose)
      out << "Hello World !" << std::endl;
  }
};

int main(int argc, char *argv[])
{
  Hello_world_module module;
  module.run(1, std::cout);
  return 0;
}

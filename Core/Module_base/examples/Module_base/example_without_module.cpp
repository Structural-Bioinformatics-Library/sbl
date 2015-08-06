#include <iostream>
#include <cstdlib>

int main(int argc, char *argv[])
{
  unsigned n = atoi(argv[1]);
  unsigned fact = 1;
  for(unsigned i = 2; i <= n; i++)
    fact *= i;
  std::cout << fact << std::endl;
  return 0;
}

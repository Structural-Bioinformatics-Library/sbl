#include <iostream>
#include <cctype>
#include <map>

int main(int argc, char *argv[])
{
  std::string str = argv[1];
  
  std::cout << "-- Input string :" << std::endl;
  std::cout << str << std::endl;
  
  std::map<char, unsigned> occurrences;
  for(unsigned i = 0; i < str.size(); i++)
    if(occurrences.find(tolower(str[i])) == occurrences.end())
      occurrences[tolower(str[i])] = 1;
    else
      occurrences[tolower(str[i])]++;
  
  std::cout << "-- Occurrences :" << std::endl;
  for(std::map<char, unsigned>::const_iterator it = occurrences.begin(); it != occurrences.end(); it++)
    std::cout << (*it).first << " : "  << (*it).second << std::endl;
  
  return 0;
}

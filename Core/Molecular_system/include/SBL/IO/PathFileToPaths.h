#pragma once

/** \file FilePathFileToPaths.h
    \brief Reads a file containing paths and store them into a vector
    \details
    <b>Namespace</b>: IO\n
    <b>Dependency level</b>: 0\n
    <b>Dependency list</b>: None\n
    <b>External Dependency list</b> : None\n
*/

#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace SBL {
  namespace IO {
    std::vector<std::string> path_file_to_paths(const std::string& file) {
      std::ifstream input_file(file);
      std::stringstream buffer;
      buffer << input_file.rdbuf();
      std::string file_contents = buffer.str();
      std::vector<std::string> lines;
      std::istringstream iss(file_contents);
      for (std::string line; std::getline(iss, line); ) {
        lines.push_back(line);
      }
      return lines;
    }
  } // namespace IO
} // namespace SBL

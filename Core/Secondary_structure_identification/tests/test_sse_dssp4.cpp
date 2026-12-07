// Tests of the built-in DSSP 4.5.5 (SSE_DSSP4) and of sbl-sse-dssp.exe:
//  1. sbl-sse-dssp.exe, on five PDB files, writes the DSSP file mkdssp 4.5.5 writes (kept in tests/data),
//     but for what the built-in DSSP does not have: the date, the PDB header lines, the accessible
//     surface, the ACC column and the SS-bridge letters of cysteines;
//  2. letter conversions of SSE_DSSP;
//  3. bad input is reported.

#include <SBL/CSB/SSE_DSSP4.hpp>

#include <cctype>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

using namespace SBL::CSB;

static int failures = 0;

static void check(bool condition, const std::string& what)
{
  if (!condition) {
    ++failures;
    std::cerr << "FAILED: " << what << std::endl;
  }
}

// The lines of a legacy DSSP file that sbl-sse-dssp.exe and mkdssp have in common.
static std::vector<std::string> comparable_lines(const std::string& file)
{
  std::vector<std::string> lines;
  std::ifstream in(file);
  bool table = false;
  std::string line;
  for (unsigned n = 0; std::getline(in, line); ++n) {
    if (table) {
      if (line.size() > 38) {
        line[13] = static_cast<char>(std::toupper(static_cast<unsigned char>(line[13]))); // SS-bridge letter of a cysteine
        line.replace(34, 4, "    ");                                                       // ACC
      }
    } else if (n == 0 || line.compare(0, 6, "HEADER") == 0 || line.compare(0, 6, "COMPND") == 0 ||
               line.compare(0, 6, "SOURCE") == 0 || line.compare(0, 6, "AUTHOR") == 0 ||
               line.find("ACCESSIBLE SURFACE") != std::string::npos)
      continue;
    if (line.find("  #  RESIDUE") == 0)
      table = true;
    lines.push_back(line);
  }
  return lines;
}

// `tolerated`: the number of lines that may differ (see main).
static void test_against_mkdssp(const std::string& program, const std::string& pdb, const std::string& options,
                                const std::string& reference, unsigned tolerated)
{
  const std::string name = reference.substr(reference.find_last_of('/') + 1);
  const std::string output = "test_sse_dssp4_" + name;
  const std::string command = "\"" + program + "\" -f \"" + pdb + "\" " + options + " -o \"" + output + "\" 2> \"" + output + ".log\"";
  check(std::system(command.c_str()) == 0, command);

  const std::vector<std::string> got = comparable_lines(output), expected = comparable_lines(reference);
  check(!expected.empty(), "read " + reference);
  check(got.size() == expected.size(), name + ": " + std::to_string(got.size()) + " lines, " +
                                           std::to_string(expected.size()) + " in mkdssp");
  unsigned differences = 0;
  for (std::size_t i = 0; i < got.size() && i < expected.size(); ++i)
    if (got[i] != expected[i] && ++differences <= 5)
      std::cerr << "  mkdssp:       " << expected[i] << "\n  sbl-sse-dssp: " << got[i] << std::endl;
  check(differences <= tolerated, name + ": " + std::to_string(differences) + " lines differ, " +
                                      std::to_string(tolerated) + " tolerated");
  std::cout << name << ": " << got.size() << " lines, " << differences << " differ (" << tolerated << " tolerated)" << std::endl;
}

static void test_letters()
{
  const std::string letters = "GHIPBEST";
  for (char letter : letters)
    check(sse_dssp_letter(sse_dssp_from_letter(letter)) == letter, std::string("letter ") + letter);
  check(sse_dssp_from_letter('-') == SSE_DSSP_C && sse_dssp_letter(SSE_DSSP_C) == '-', "no structure is '-'");
  check(sse_dssp_from_letter(' ') == SSE_DSSP_C && sse_dssp_from_letter(0) == SSE_DSSP_C, "blank is no structure");
}

static void test_bad_input()
{
  SSE_DSSP4 dssp;
  dssp.min_pp_stretch = 4;
  std::vector<DSSP4_annotation> annotations;
  std::string error;
  check(!dssp.compute(std::vector<DSSP4_residue>(1), annotations, error) && !error.empty(), "PPII stretch 4 refused");
  dssp.min_pp_stretch = 3;
  check(dssp.compute({}, annotations, error) && annotations.empty(), "no residue, no annotation");
}

int main(int argc, char* argv[])
{
  if (argc < 4) {
    std::cerr << "Usage: " << argv[0] << " <sbl-sse-dssp.exe> <pdb_dir> <reference_dir>" << std::endl;
    return 1;
  }
  const std::string program = argv[1], pdb_dir = argv[2], reference_dir = argv[3];
  check(bool(std::ifstream(program)), program + " is not built: build sbl-sse-dssp.exe first");

  struct Case { const char *pdb, *options, *reference; unsigned tolerated; };
  const Case cases[] = {
      {"1qx8_A_9_48_40aa-full_chain.pdb", "", "1qx8_A_9_48.dssp", 0}, // alpha helix
      {"7qig_A_175_205_31aa-full_chain.pdb", "", "7qig_A.dssp", 0},   // strands
      {"4abm_C_38_82_45aa-full_chain.pdb", "", "4abm_C.dssp", 0},     // kinked helix
      // Alternate locations A and B: mkdssp keeps the last record of an atom, here B, but for the CA of
      // Arg 166, which has a third one, C: the lines of residues 164 to 167 differ.
      {"2rbt-X.pdb", "--alternate B", "2rbt-X.dssp", 4},
      {"4ge2-A.pdb", "", "4ge2-A.dssp", 0}, // two chains, gaps
  };
  if (failures == 0)
    for (const Case& c : cases)
      test_against_mkdssp(program, pdb_dir + c.pdb, c.options, reference_dir + c.reference, c.tolerated);
  test_letters();
  test_bad_input();

  if (failures > 0) {
    std::cerr << failures << " check(s) failed" << std::endl;
    return 1;
  }
  std::cout << "All SSE_DSSP4 tests passed" << std::endl;
  return 0;
}

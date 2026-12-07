#!/usr/bin/env python3
"""Check the CMakeLists.txt of the src/ directories of the SBL packages against the common rule.

The rule for <Top>/<Package>/src/<Package>/CMakeLists.txt (Top = Core, Applications or Models):

    cmake_minimum_required(VERSION 3.16)        # first line, same version as the root CMakeLists.txt
    project(<Package>)                           # the exact name of the package

    set(SBL_USE_LIBS     ...)                    # every library the programs and headers use (Eigen included)
    set(SBL_USE_OPT_LIBS ...)                    # only for optional programs
    find_package(SBL)

    if(SBL_FOUND)
      include(${SBL_USE_FILE})
      if(NOT SBL_MISSING_DEPENDENCIES)
        create_sbl_application(sbl-xxx)          # one call per program (.cpp with a main) of the directory
      endif()
    endif()

Not allowed: CMAKE_CXX_STANDARD, own compile or linker flags, direct find_package, include/link_directories,
add_executable, target_link_libraries, commented-out code.

Usage:
    sbl-check-cmakelists.py                       # Core, Applications and Models of the working tree
    sbl-check-cmakelists.py Applications          # one top directory
    sbl-check-cmakelists.py --ref origin/develop  # a branch or commit instead of the working tree
    sbl-check-cmakelists.py --all                 # also print the files that follow the rule
Run from the root of the SBL repository. Exit code 1 if a file does not follow the rule.
"""

import argparse
import os
import re
import subprocess
import sys

REQUIRED_CMAKE_VERSION = "3.16"


class Source:
    """Reads files from the working tree, or from a git ref."""

    def __init__(self, ref):
        self.ref = ref

    def _git(self, *args):
        return subprocess.run(["git", *args], capture_output=True, text=True, check=True).stdout

    def list_files(self, top):
        if self.ref:
            return self._git("ls-tree", "-r", "--name-only", self.ref, top).split("\n")
        return [os.path.join(d, f) for d, _, files in os.walk(top) for f in files]

    def read(self, path):
        if self.ref:
            return self._git("show", f"{self.ref}:{path}")
        with open(path, errors="replace") as f:
            return f.read()


def check(src, path):
    """Return the list of the deviations from the rule of one src/CMakeLists.txt."""
    package = path.split("/")[1]
    directory = path.rsplit("/", 1)[0]
    lines = src.read(path).splitlines()
    code_lines = [line.split("#")[0].rstrip() for line in lines]
    code = "\n".join(code_lines)
    statements = [line.strip() for line in code_lines if line.strip()]
    problems = []

    # cmake_minimum_required and project
    m = re.search(r"cmake_minimum_required\s*\(\s*VERSION\s*([0-9.]+)", code, re.I)
    if not m:
        problems.append("no cmake_minimum_required")
    else:
        if m.group(1) != REQUIRED_CMAKE_VERSION:
            problems.append(f"cmake_minimum_required {m.group(1)} (not {REQUIRED_CMAKE_VERSION})")
        if not statements[0].lower().startswith("cmake_minimum_required"):
            problems.append("cmake_minimum_required is not the first line")
    p = re.search(r"^\s*project\s*\(\s*([A-Za-z0-9_+-]+)", code, re.I | re.M)
    if not p:
        problems.append("no project()")
    elif p.group(1) != package:
        problems.append(f"project({p.group(1)}) instead of project({package})")

    # SBL mechanism
    use_libs = re.search(r"set\s*\(\s*SBL_USE_LIBS", code)
    find_sbl = re.search(r"find_package\s*\(\s*SBL\s*\)", code)
    if not use_libs:
        problems.append("no SBL_USE_LIBS")
    if not find_sbl:
        problems.append("no find_package(SBL)")
    if use_libs and find_sbl and find_sbl.start() < use_libs.start():
        problems.append("find_package(SBL) before SBL_USE_LIBS")
    if "SBL_MISSING_DEPENDENCIES" not in code:
        problems.append("no SBL_MISSING_DEPENDENCIES guard")

    # Forbidden commands
    forbidden = [
        (r"CMAKE_CXX_STANDARD", "sets CMAKE_CXX_STANDARD"),
        (r"CMAKE_CXX_FLAGS|add_compile_options|add_definitions", "own compile flags or definitions"),
        (r"CMAKE_EXE_LINKER_FLAGS", "own linker flags"),
        (r"find_package\s*\(\s*(?!SBL\s*\))", "direct find_package"),
        (r"include_directories|link_directories", "include_directories or link_directories"),
        (r"add_executable", "add_executable"),
        (r"target_link_libraries", "target_link_libraries"),
    ]
    for pattern, message in forbidden:
        if re.search(pattern, code, re.I):
            problems.append(message)
    commented = [line for line in lines if re.match(
        r"\s*#\s*(create_sbl|add_|set\s*\(|target_|find_package|include_directories|link_directories)", line, re.I)]
    if commented:
        problems.append(f"{len(commented)} commented-out code line(s)")

    # Programs: one create_sbl_* per .cpp with a main()
    created = set(re.findall(r"create_sbl_(?:application|program|visual_program)\s*\(\s*([A-Za-z0-9_.+-]+)", code))
    in_dir = [f for f in src.list_files(directory) if f.rsplit("/", 1)[0] == directory]
    cpps = {f.rsplit("/", 1)[1][:-4]: f for f in in_dir if f.endswith(".cpp")}
    mains = {name for name, f in cpps.items() if re.search(r"\bint\s+main\s*\(", src.read(f))}
    if mains - created:
        problems.append("not built: " + ", ".join(sorted(mains - created)))
    if created - set(cpps):
        problems.append("target without .cpp: " + ", ".join(sorted(created - set(cpps))))

    # Eigen included by the sources of the directory but not declared
    declared = " ".join(re.findall(r"set\s*\(\s*SBL_USE(?:_OPT)?_LIBS([^)]*)\)", code))
    sources = "".join(src.read(f) for f in in_dir if re.search(r"\.(cpp|hpp|h)$", f))
    if re.search(r"#\s*include\s*<(eigen3/)?Eigen/", sources) and "Eigen" not in declared.split():
        problems.append("includes Eigen but does not declare it")

    return problems


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("tops", nargs="*", default=["Core", "Applications", "Models"],
                        help="top directories to check (default: Core Applications Models)")
    parser.add_argument("--ref", help="git branch or commit to check instead of the working tree")
    parser.add_argument("--all", action="store_true", help="also print the files that follow the rule")
    args = parser.parse_args()

    src = Source(args.ref)
    n_files = n_bad = 0
    for top in args.tops:
        files = sorted(f for f in src.list_files(top) if re.match(rf"{top}/[^/]+/src/[^/]+/CMakeLists\.txt$", f))
        for path in files:
            n_files += 1
            problems = check(src, path)
            if problems:
                n_bad += 1
                print(f"FIX  {path}\n       " + "\n       ".join(problems))
            elif args.all:
                print(f"OK   {path}")
    print(f"\n{n_files} file(s) checked, {n_bad} to fix")
    return 1 if n_bad else 0


if __name__ == "__main__":
    sys.exit(main())

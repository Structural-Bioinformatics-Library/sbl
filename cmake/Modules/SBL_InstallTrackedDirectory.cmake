# sbl_install_tracked_directory(<source dir> <destination> <component>)
#
# Same as install(DIRECTORY <source dir> DESTINATION <destination> COMPONENT <component>),
# but, in a git checkout, files that are not tracked by git (untracked or ignored:
# local results of runs, caches...) are not installed. For instance, the demos of
# a package keep their reference results (tracked) but not the results produced
# by running the demos locally.
#
# The untracked paths are listed at configure time with
# `git ls-files --others --directory` (re-run cmake after adding or removing files).
# Outside a git checkout (e.g. a source archive), or when git is not found, or when
# SBL_INSTALL_DEMOS_TRACKED_ONLY is OFF, the whole directory is installed.

option(SBL_INSTALL_DEMOS_TRACKED_ONLY
       "Install only the git-tracked files of the demos (skip local results and caches)" ON)

find_package(Git QUIET)

function(sbl_install_tracked_directory src dest component)
  set(excludes)
  if(SBL_INSTALL_DEMOS_TRACKED_ONLY AND GIT_FOUND AND IS_DIRECTORY "${src}")
    execute_process(
      COMMAND "${GIT_EXECUTABLE}" -C "${src}" rev-parse --is-inside-work-tree
      RESULT_VARIABLE in_git OUTPUT_QUIET ERROR_QUIET)
    if(in_git EQUAL 0)
      # Paths relative to src; whole untracked directories are reported once (trailing /).
      execute_process(
        COMMAND "${GIT_EXECUTABLE}" -c core.quotePath=false -C "${src}" ls-files --others --directory -- .
        OUTPUT_VARIABLE others RESULT_VARIABLE ls_result ERROR_QUIET)
      if(ls_result EQUAL 0 AND NOT "${others}" STREQUAL "")
        string(REPLACE "\n" ";" others "${others}")
        foreach(rel IN LISTS others)
          if("${rel}" STREQUAL "")
            continue()
          endif()
          if("${rel}" STREQUAL "./")
            # the whole directory is untracked
            set(rel "")
          endif()
          set(path "${src}/${rel}")
          set(is_dir FALSE)
          if("${rel}" STREQUAL "" OR "${rel}" MATCHES "/$")
            set(is_dir TRUE)
            string(REGEX REPLACE "/+$" "" path "${path}")
          endif()
          # Escape the regex special characters of the path
          string(REGEX REPLACE "([][+.*()^$?|\\\\{}])" "\\\\\\1" escaped "${path}")
          if(is_dir)
            list(APPEND excludes REGEX "^${escaped}(/.*)?$" EXCLUDE)  # directory itself and its content
          else()
            list(APPEND excludes REGEX "^${escaped}$" EXCLUDE)        # single file
          endif()
        endforeach()
        list(LENGTH excludes n_excludes)
        math(EXPR n_skipped "${n_excludes} / 3")
        message(STATUS "SBL: ${n_skipped} untracked path(s) of ${src} will not be installed")
      endif()
    endif()
  endif()
  install(DIRECTORY "${src}" DESTINATION "${dest}" COMPONENT "${component}" ${excludes})
endfunction()

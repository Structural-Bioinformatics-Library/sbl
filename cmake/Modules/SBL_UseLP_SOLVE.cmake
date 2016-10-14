message(STATUS "Looking for LP Solve executable...")


set(LP_SOLVE $ENV{LP_SOLVE})
if(LP_SOLVE)
  set(LP_SOLVE_FOUND "ON")
  message(STATUS "LP_SOLVE found: ${LP_SOLVE}")
else()
  message(STATUS "This program requires LP_SOLVE, and will not be compiled.")
  set(SBL_WITH_LP_SOLVE OFF)
endif()

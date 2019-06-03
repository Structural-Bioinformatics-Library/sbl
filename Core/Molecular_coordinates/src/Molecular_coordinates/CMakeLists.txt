cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost)
set(SBL_USE_OPT_LIBS Gromacs)
find_package(SBL)

if(SBL_FOUND)
  
  include(${SBL_USE_FILE})  
  
  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-coordinates-file-converter)
	create_sbl_application(sbl-angular-correlations-analyzer) 
	create_sbl_application(sbl-local-pca-average-dimention-versus-radius) 
  endif()
endif()


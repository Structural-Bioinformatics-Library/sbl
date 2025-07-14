project(PALSE)

# Install the Python modules in $SBL_DIR_INSTALL/python/SBL
#install(
#    FILES python/SBL/PALSE.py
#    DESTINATION "python/SBL"
#)

# The following is more generic: collect all files
# file(GLOB PY_FILES
#     "python/SBL/*.py"
# )

# install(
#     FILES ${PY_FILES}
#     DESTINATION "python/SBL"
# )

find_package(SBL)
if ( SBL_FOUND )
  include(${SBL_USE_FILE})
  sbl_copy_python_modules("./python/SBL" "python/SBL")
endif()


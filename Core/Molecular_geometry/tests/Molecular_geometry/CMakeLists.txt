set(SBL_USE_LIBS CGAL MPFR GMP Boost Eigen cifpp)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})
  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(test_Molecular_system_loader)
    create_sbl_application(test_Conformation_loader)
  endif()

endif()

configure_file("./data/ala5.pdb" "./data/ala5.pdb" COPYONLY)


configure_file("./data/1vfb.cif" "./data/1vfb.cif" COPYONLY)
configure_file("./data/1vfb.cif.gz" "./data/1vfb.cif.gz" COPYONLY)
configure_file("./data/1vfb.pdb" "./data/1vfb.pdb" COPYONLY)
configure_file("./data/1vfb.pdb.gz" "./data/1vfb.pdb.gz" COPYONLY)

configure_file("./data/6a5j.cif" "./data/6a5j.cif" COPYONLY)
configure_file("./data/1zir.cif.gz" "./data/1zir.cif.gz" COPYONLY)

configure_file("./data/conformation_6a5j.txt" "./data/conformation_6a5j.txt" COPYONLY)

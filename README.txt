################################################
#Fastest way to use the SBL within VMD or PyMOL#
################################################

#1) Creating a build directory and move on:
mkdir build; cd build

#2) Installing VMD plugins
cmake .. -DSBL_VMD_PLUGINS=</path/to/VMD/lib/directory>

#or Installing PyMOL plugins (no root permission)
cmake .. -DSBL_PYMOL_PLUGINS=ON

#3) Downloading static Linux 64 bits programs from sbl.inria.fr (root permissions required)
cmake .. -DSBL_DOWNLOAD_PROGRAMS_LINUX=ON

#or Downloading into non-standard location (no root permission)
cmake .. -DSBL_DOWNLOAD_PROGRAMS_LINUX=</path/to/bin/dir>

####################################
#Quick Install the SBL using CMake:#
####################################

#1) Creating a build directory and move on:
mkdir build; cd build

#2) Preparing the Makefile using cmake:
cmake ..

#3) Compiling if necessary, and installing:
make; make install

#########################
#Main Settings for CMake#
#########################

#Installing in a given root directory:
cmake .. -DCMAKE_INSTALL_PREFIX=</path/to/root/directory>

#Compiling and installing all the applications:
cmake .. -DSBL_APPLICATIONS=ON

#Compiling in Debug mode:
cmake .. -DCMAKE_BUILD_TYPE=Debug

#Compiling the applications in STATIC mode:
cmake .. -DBUILD_STATIC_SBL=ON


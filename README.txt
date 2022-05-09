################################################
#Fastest way to use the SBL within VMD or PyMOL#
################################################

#1) Creating a build directory and move on:
mkdir build; cd build

#2) Configuring for downloading static Linux 64 bits programs from sbl.inria.fr (root permissions required) and installing VMD plugins
cmake .. -DSBL_DOWNLOAD_PROGRAMS_LINUX=ON; -DSBL_VMD_PLUGINS=ON

#or installing PyMOL plugins
cmake .. -DSBL_DOWNLOAD_PROGRAMS_LINUX=ON; -DSBL_PYMOL_PLUGINS=ON

#or downloading and installing into non-standard location
cmake .. -DSBL_DOWNLOAD_PROGRAMS_LINUX=ON -DSBL_VMD_PLUGINS=ON -DCMAKE_INSTALL_PREFIX=</path/to/root/directory> 

#3) Executing the tasks:
make; make install

####################################
#Quick Install the SBL using CMake:#
#NB: no compilation; mode: generic library
####################################

#1) Creating a build directory and move on:
mkdir build; cd build

#2) Preparing the Makefile using cmake:
cmake ..

#3) Compiling if necessary, and installing (moves the doc and the header files around):
make; make install

#########################
#Main Settings for CMake#
#########################

#Installing in a given root directory:
cmake .. -DCMAKE_INSTALL_PREFIX=</path/to/root/directory>

#Compiling and installing all the applications:
cmake .. -DSBL_APPLICATIONS=ON

#Compiling and installing some applications (Core / SFM / CA / DM):
cmake .. -DSBL_APPLICATIONS=Core

#Compiling the tests:
cmake .. -DSBL_TESTS=ON

#Compiling the examples:
cmake .. -DSBL_EXAMPLES=ON

#Compiling in Debug mode:
cmake .. -DCMAKE_BUILD_TYPE=Debug

#Compiling the applications in STATIC mode:
cmake .. -DBUILD_STATIC_SBL=ON

#Opt

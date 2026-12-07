
####################################
#Quick Install the SBL using CMake:#
#NB: no compilation; mode: generic library
####################################

#1) Creating a build directory and move on:
mkdir build; cd build

#2) Preparing the Makefile using cmake -- see below for more options:
cmake .. -DSBL_APPLICATIONS=ON -DCMAKE_INSTALL_PREFIX=/path/to/my/install/directory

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

<<<<<<< HEAD
#Compiling the applications in STATIC mode:
cmake .. -DBUILD_STATIC_SBL=ON

##
=======
>>>>>>> origin/develop

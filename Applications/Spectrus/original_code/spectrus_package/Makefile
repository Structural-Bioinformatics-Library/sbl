ifndef SLEPC_DIR
$(error SLEPC_DIR is not set)
endif
ifndef PETSC_DIR
$(error PETSC_DIR is not set)
endif
ifndef PETSC_ARCH
PETSC_ARCH=
endif
ifndef SLEPC_ARCH
SLEPC_ARCH=$(PETSC_ARCH)
endif

ifndef MPICXX
MPICXX=mpic++
endif

ifndef CXX
CXX=c++
endif

ifndef CC
CC=gcc
endif

ifndef BOOST_LIB_PATH 
BOOST_LIB_PATH = /usr/lib
endif 

export CXX
export CC
export MPICXX
export PETSC_DIR
export PETSC_ARCH
export SLEPC_DIR
export SLEPC_ARCH

SUBDIRS = src/betagm_lowmem_slepc src/ENMmodes2traj src/merge_pdb_and_domain_index_files src/spectrus/src

all: $(SUBDIRS)
$(SUBDIRS): 
	$(MAKE) -C $@

clean:
	for dir in $(SUBDIRS); do \
	  $(MAKE) -C $$dir clean; \
	done

.PHONY: all $(SUBDIRS)

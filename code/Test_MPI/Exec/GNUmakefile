# AMREX_HOME defines the directory in which we will find all the AMReX code.
AMREX_HOME ?= $(AMREX_INSTALL_DIR)


DEBUG        = FALSE
USE_MPI      = TRUE
USE_OMP      = FALSE
COMP         = gnu
DIM          = 3

USE_PARTICLES = TRUE

include $(AMREX_HOME)/Tools/GNUMake/Make.defs

include ../Source/Make.package
VPATH_LOCATIONS  += ../Source
INCLUDE_LOCATIONS += ../Source

include ../Source/particles/Make.package
VPATH_LOCATIONS  += ../Source/particles
INCLUDE_LOCATIONS += ../Source/particles

include ../Source/poisson/Make.package
VPATH_LOCATIONS  += ../Source/poisson
INCLUDE_LOCATIONS += ../Source/poisson


include $(AMREX_HOME)/Src/Base/Make.package
include $(AMREX_HOME)/Src/Particle/Make.package
include $(AMREX_HOME)/Src/LinearSolvers/Make.package


include $(AMREX_HOME)/Tools/GNUMake/Make.rules

CXXFLAGS = -g3 -pthread

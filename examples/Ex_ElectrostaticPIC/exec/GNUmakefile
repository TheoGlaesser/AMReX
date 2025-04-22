AMREX_HOME ?= $(AMREX_INSTALL_DIR)

DEBUG	= TRUE
DEBUG	= FALSE

DIM	= 2

COMP    = gcc

TINY_PROFILE  = TRUE
USE_PARTICLES = TRUE

PRECISION     = DOUBLE

USE_MPI       = TRUE
USE_OMP       = FALSE
USE_ACC       = FALSE
USE_CUDA      = FALSE

Blocs   := .

include $(AMREX_HOME)/Tools/GNUMake/Make.defs

include ../src/Make.package
INCLUDE_LOCATIONS +=../src
VPATH_LOCATIONS   += ../src

include ../src/diagnostics/Make.package
INCLUDE_LOCATIONS += ../src/diagnostics
VPATH_LOCATIONS   += ../src/diagnostics

include ../src/field_solver/Make.package
INCLUDE_LOCATIONS += ../src/field_solver
VPATH_LOCATIONS   += ../src/field_solver

include ../src/particles/Make.package
INCLUDE_LOCATIONS += ../src/particles
VPATH_LOCATIONS   += ../src/particles

Pdirs             := Base Boundary Particle AmrCore LinearSolvers/MLMG
Ppack             += $(foreach dir, $(Pdirs), $(AMREX_HOME)/Src/$(dir)/Make.package)

include $(Ppack)

all: $(executable)
	@echo SUCCESS

include $(AMREX_HOME)/Tools/GNUMake/Make.rules

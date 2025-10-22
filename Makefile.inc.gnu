# Configuration file for jorek
# model directory
MODEL = model600
 
# Fortran compiler
FC     = mpif90
CC     = mpicc
CXX    = mpicxx
 
FFLAGS_OMP       = -fopenmp -foffload=disable -foffload-options='-lgfortran -lm'
FFLAGS           = -w -fallow-argument-mismatch -fdefault-real-8 -fdefault-double-8 -DFUNNELED

FFLAGS          := $(FFLAGS) -O2 -march=native # -funroll-loops -ffast-math

FLAGS := $(FLAGS) -foffload=disable -foffload-options='-lgfortran -lm'

# --- DEBUGGING
#   --- Debug symbols for debuggers
#DEBUGFLAGS  = -g -p
#DEBUGFLAGS += -warn all,nounused -check all,noarg_temp_created -debug all -debug-parameters -fstack-security-check -traceback
 
FFLAGS_FIXEDFORM := $(FFLAGS) $(DEBUGFLAGS) $(FFLAGS_OMP)
FFLAGS_NOBOUNDS  := $(FFLAGS)               $(FFLAGS_OMP)
FFLAGS           := $(FFLAGS) $(DEBUGFLAGS) $(FFLAGS_OMP)
 
#FFLAGS_NO_OMP    = $(FFLAGS) $(DEBUGFLAGS)
 
# Solvers dependencies
USE_STRUMPACK = 1
USE_HIPS   = 0
USE_PASTIX = 0
USE_PASTIX_MURGE = 0
USE_PASTIX6 = 0
USE_MUMPS = 0
USE_WSMP   = 0
USE_FFTW = 1
USE_HDF5 = 1
USE_BOOST = 0
USE_STD_BESSELK = 1
USE_TASKLOOP = 0


USE_GPU = 0
USE_CUFFT = 0
USE_ROCFFT = 0

#DEFINES += -DSAVEMATRIX
DEFINES += -DUSE_ADVANCED_TIMING

LIBDIR = /pitagora/home/userexternal/prac0000/libs/gnu

LIBLAPACK   = -L$(NETLIB_SCALAPACK_LIB) -lscalapack $(OPENBLAS_LIB)/libopenblas.a
 
# METIS
#METIS_HOME = $(METIS_ROOT)
LIB_METIS = -L$(METIS_LIB) -lmetis
INC_METIS = -I$(METIS_INCLUDE)
 
# PARMETIS
#PARMETIS_HOME = $(PARMETIS_ROOT)
LIB_PARMETIS = -L$(PARMETIS_LIB) -lparmetis
INC_PARMETIS = -I$(PARMETIS_INCLUDE)
 
# STRUMPACK
STRUMPACKLIB = -L$(LIBDIR)/STRUMPACK/install/lib64 -lstrumpack $(LIB_PARMETIS) $(LIB_METIS) $(LIBLAPACK)
STRUMPACKINC = -I$(LIBDIR)/STRUMPACK/install/include $(INC_PARMETIS) $(INC_METIS)
 
# MUMPS
#MUMPS_HOME = $(MUMPS_ROOT)
#LIB_MUMPS  = -L$(MUMPS_PUBLIC_LEO_LIB) -lzmumps -ldmumps -lmumps_common $(LIB_PARMETIS) $(LIB_METIS)
#INC_MUMPS  = $(MUMPS_PUBLIC_LEO_INC) $(INC_SCOTCH) $(INC_PARMETIS) $(INC_METIS)
#ORDLIB     = -L$(MUMPS_PUBLIC_LEO_ROOT)/PORD/lib -lpord
 
# PASTIX
#LIB_PASTIX        = `$(PASTIX_INSTALL_ROOT)/pastix-conf --libs` -L$(MKLROOT) -lpciaccess
#LIB_PASTIX_MURGE  = `$(PASTIX_INSTALL_ROOT)/pastix-conf --libs_murge`
#LIB_PASTIX_BLAS   = `$(PASTIX_INSTALL_ROOT)/pastix-conf --blas`
#INC_PASTIX        = `$(PASTIX_INSTALL_ROOT)/pastix-conf --incs`
 
#PASTIX6_HOME      = -I$(PASTIX_ROOT)
#LIB_PASTIX6       = -L$(PASTIX6_HOME)/lib -lpastixf -lspmf -lpastix -lspm -lpastix_kernels $(LIB_SCOTCH)
#LIB_PASTIX6_BLAS  =
#INC_PASTIX6       = $(PASTIX6_HOME)/include $(INC_SCOTCH)
 
# BOOST
#BOOST_HOME = $(BOOST_ROOT)
#LIB_BOOST  = -L$(BOOST_HOME)/lib -lboost_math_tr1
#INC_BOOST  = -I$(BOOST_HOME)/include
 
#HIPS
#LIBHIPS   = -L$(HOME)/hips_trunk/trunk/LIB -lhips -lio $(LIBSCOTCH)
#INCHIPS   = -I$(HOME)/hips_trunk/trunk/LIB
 
#WSMP
#LIB_WSMP = -L$(WSMP_HOME) -lpwsmp64
 
# LIBFFTW
FFTW_HOME = $(FFTW_ROOT)
LIBFFTW   = -L$(FFTW_LIB) -lfftw3_mpi -lfftw3
INC_FFTW  = -I$(FFTW_INC)
 
# HDF5
HDF5INCLUDE = $(HDF5_INC)
HDF5LIB     = $(HDF5_LIB)/libhdf5_hl_fortran.a \
              $(HDF5_LIB)/libhdf5_fortran.a \
              $(HDF5_LIB)/libhdf5_hl_f90cstub.a \
              $(HDF5_LIB)/libhdf5_f90cstub.a \
              $(HDF5_LIB)/libhdf5_hl.a \
              $(HDF5_LIB)/libhdf5_tools.a \
              $(HDF5_LIB)/libhdf5.a $(ZLIB_NG_LIB)/libz.so -ldl          

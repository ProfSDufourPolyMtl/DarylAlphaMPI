# JEU DE COMPILATEURS POUR DARYL ET HSL SEULEMENT ET FLAGS DE BASE
# GNU
DARYL_F90 = /opt/gcc-4.9.0/bin/gfortran
DARYL_CC  = /opt/gcc-4.9.0/bin/gcc

DARYL_F90 = /opt/mpich-4.9.0/bin/mpif90
DARYL_CC  = /opt/mpich-4.9.0/bin/mpicc

DARYL_F90FLAGS = -cpp -O2 -m64 -ffixed-form
DARYL_CCFLAGS  = -O2 -m64

# INTEL
# DARYL_F90 = ifort
# DARYL_CC  = icc

# DARYL_F90FLAGS = -cpp -O2 -m64 -FI
# DARYL_CCFLAGS  = -O2 -m64

# DEBUGGAGE
# DARYL_F90 = ifort
# DARYL_CC  = icc

# DARYL_F90FLAGS = -cpp -O2 -FI -m64 -assume realloc_lhs -check all -traceback -warn all -fstack-protector -assume protect_parens -implicitnone -nofor-main
# DARYL_CCFLAGS  = -O2 -m64

# EMPLACEMENT DES LIBRAIRIES
# Vous pouvez utiliser le chemin absolu.

ANN_PATH     = /opt/ann
BLAS_PATH    = /opt/blas
LAPACK_PATH  = /opt/lapack
UFCONFIG_PATH= /opt/SuiteSparse-4.2.1/SuiteSparse_config
UMFPACK_PATH = /opt/SuiteSparse-4.2.1/UMFPACK
AMD_PATH     = /opt/SuiteSparse-4.2.1/AMD
CHOLMOD_PATH = /opt/SuiteSparse-4.2.1/CHOLMOD
COLAMD_PATH  = /opt/SuiteSparse-4.2.1/COLAMD
CCOLAMD_PATH = /opt/SuiteSparse-4.2.1/CCOLAMD
CAMD_PATH    = /opt/SuiteSparse-4.2.1/CAMD
HSL_PATH     = /opt/HSL-4.9.0
METIS_PATH   = /opt/metis-4.0.3
PARDISO_PATH = /opt/pardiso
MPI_PATH     = /opt/mpich-4.9.0/

# Inscrire le nom des lib pour chaque chemin.
ANN_LIB      = -L$(ANN_PATH)/lib/ -lANN
BLAS_LIB     = -L$(BLAS_PATH)/ -lblas
LAPACK_LIB   = -L$(LAPACK_PATH)/ -llapack
UFCONFIG_LIB = -L$(UFCONFIG_PATH)/ -lsuitesparseconfig
UMFPACK_LIB  = -L$(UMFPACK_PATH)/Lib/ -lumfpack
AMD_LIB      = -L$(AMD_PATH)/Lib/ -lamd
CHOLMOD_LIB  = -L$(CHOLMOD_PATH)/Lib/ -lcholmod
COLAMD_LIB   = -L$(COLAMD_PATH)/Lib/ -lcolamd 
CCOLAMD_LIB  = -L$(CCOLAMD_PATH)/Lib/ -lccolamd 
CAMD_LIB     = -L$(CAMD_PATH)/Lib/ -lcamd
HSL_LIB      = -L$(HSL_PATH)/lib/ -lHSL $(LAPACK_LIB) $(BLAS_LIB)
METIS_LIB    = -L$(METIS_PATH)/ -lmetis
PARDISO_LIB  = -L$(PARDISO_PATH)/ -lpardiso $(LAPACK_LIB) $(BLAS_LIB) -lgomp -lpthread -lm -lgfortran
MPI_LIB      = -L$(MPI_PATH)/lib/ -lmpichf90


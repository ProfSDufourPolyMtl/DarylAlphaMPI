include ../../rules.mk
include ../../make.inc

F90	= $(DARYL_F90)
FFLAGS	= $(DARYL_F90FLAGS)

CC	= $(DARYL_CC)
CFLAGS	= $(DARYL_CFLAGS)

LIBNAME = liblinalg
LIBRARY = $(LIBNAME).a

ARFLAGS = crsu

OBJS	=	BlasAddons.o \
		Matrix.o \
		MPIBlasAddons.o \
		MPIKrylovMethod.o \
		MPILinearSolver.o \
		MPIPreconditioner.o 

CINCLUDE=	

ifeq ($(HSL),1)
FINCLUDE=       -I $(HSL_PATH)/include/ \
                -I ../../global/include/ \
                -I $(MPI_PATH)/include/
else
FINCLUDE=       -I ../../global/include/ \
		-I $(MPI_PATH)/include/
endif

INCLUDE = ../include/

LIB	= ../lib/

lib:  $(OBJS)
	@ar $(ARFLAGS) $(LIBRARY) $(OBJS)
	cp *.mod $(INCLUDE); cp $(LIBRARY) $(LIB)


BlasAddons.o:./BlasAddons.f90
	 $(F90) -c $(FFLAGS) ./BlasAddons.f90 $(FINCLUDE)
	 
Matrix.o:./Matrix.f90 BlasAddons.o
	 $(F90) -c $(FFLAGS) ./Matrix.f90 $(FINCLUDE) 
	 
MPIBlasAddons.o:./MPIBlasAddons.f90 BlasAddons.o
	 $(F90) -c $(FFLAGS) ./MPIBlasAddons.f90 $(FINCLUDE)

MPIKrylovMethod.o:./MPIKrylovMethod.f90 MPIBlasAddons.o MPIPreconditioner.o BlasAddons.o
	 $(F90) -c $(FFLAGS) ./MPIKrylovMethod.f90 $(FINCLUDE)
	 
	 
MPIPreconditioner.o:./MPIPreconditioner.f90 MPIBlasAddons.o BlasAddons.o
	 $(F90) -c $(FFLAGS) ./MPIPreconditioner.f90 $(FINCLUDE)
	 
MPILinearSolver.o:./MPILinearSolver.f90 MPIKrylovMethod.o Matrix.o MPIBlasAddons.o BlasAddons.o
	 $(F90) -c $(FFLAGS) ./MPILinearSolver.f90 $(FINCLUDE) 	 

# This entry allows you to type " make clean " to get rid of
# all object and module files
clean:
	 rm -f -r *.o *.mod *.a

purge: 
	 rm -f -r *.o *.mod *.a $(LIB)/*.a $(INCLUDE)/*.mod

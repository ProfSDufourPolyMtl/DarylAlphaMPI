include ../../make.inc

F90	= $(DARYL_F90)
FFLAGS	= $(DARYL_F90FLAGS)

CC	= $(DARYL_CC)
CFLAGS	= $(DARYL_CFLAGS)

LIBNAME = libnonlin
LIBRARY = $(LIBNAME).a

ARFLAGS = crsu

OBJS	= NonLinSolver.o


FINCLUDE= 	-I ../../global/include/ \
		-I ../../linalg/include/ \
		-I ../../tools/include/ \
		-I ../../pblms/include/ \
		-I ../../kernel/include/ \
		-I ../../graph/include/ \
		-I ../../eqns/MultiPhysics/include/ \
		-I $(HSL_PATH)/include/
		
INCLUDE = ../include/

LIB	= ../lib/

lib:  $(OBJS)
	@ar $(ARFLAGS) $(LIBRARY) $(OBJS)
	cp *.mod $(INCLUDE); cp $(LIBRARY) $(LIB)
	
NonLinSolver.o:./NonLinSolver.f90
	 $(F90) -c $(FFLAGS) ./NonLinSolver.f90 $(FINCLUDE)

clean:
	 rm -f -r *.o *.mod *.a

purge: 
	 rm -f -r *.o *.mod *.a $(LIB)/*.a $(INCLUDE)/*.mod

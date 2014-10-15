include ../../make.inc

F90	= $(DARYL_F90)
FFLAGS	= $(DARYL_F90FLAGS)

CC	= $(DARYL_CC)
CFLAGS	= $(DARYL_CFLAGS)

LIBNAME = libkernel
LIBRARY = $(LIBNAME).a

ARFLAGS = crsu

OBJS	=	Element.o \
		Mesh.o \
		NodalInterpolation.o \
		Quadrature.o \
		TimeScheme.o \
		Transform.o \
		VectorialInterpolation.o 

FINCLUDE=	-I ../../global/include/ \
		-I ../../linalg/include/ \
		-I ../../graph/include/ \
		-I ../../pblms/include

INCLUDE = ../include/

LIB	= ../lib/

lib:  $(OBJS)
	@ar $(ARFLAGS) $(LIBRARY) $(OBJS)
	cp *.mod $(INCLUDE); cp $(LIBRARY) $(LIB)

Element.o:./Element.f90 
	 $(F90) -c $(FFLAGS) ./Element.f90 $(FINCLUDE)

Mesh.o:./Mesh.f90 Element.o Quadrature.o Transform.o \
	NodalInterpolation.o VectorialInterpolation.o
	 $(F90) -c $(FFLAGS) ./Mesh.f90 $(FINCLUDE)

NodalInterpolation.o:./NodalInterpolation.f90
	 $(F90) -c $(FFLAGS) ./NodalInterpolation.f90 $(FINCLUDE)
	 
Quadrature.o:./Quadrature.f90
	 $(F90) -c $(FFLAGS) ./Quadrature.f90 $(FINCLUDE)
	 
TimeScheme.o:./TimeScheme.f90
	 $(F90) -c $(FFLAGS) ./TimeScheme.f90 $(FINCLUDE)
	 
Transform.o:./Transform.f90 
	 $(F90) -c $(FFLAGS) ./Transform.f90 $(FINCLUDE)
	 
VectorialInterpolation.o:./VectorialInterpolation.f90 \
			NodalInterpolation.o
	 $(F90) -c $(FFLAGS) ./VectorialInterpolation.f90 $(FINCLUDE)

clean:
	 rm -f -r *.o *.mod *.a

purge: 
	 rm -f -r *.o *.mod *.a $(LIB)/*.a $(INCLUDE)/*.mod

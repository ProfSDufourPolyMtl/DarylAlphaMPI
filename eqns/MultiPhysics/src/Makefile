include ../../../make.inc

F90	= $(DARYL_F90)
FFLAGS	= $(DARYL_F90FLAGS)

CC	= $(DARYL_CC)
CFLAGS	= $(DARYL_CFLAGS)

LIBNAME = libmultiphysics
LIBRARY = $(LIBNAME).a

ARFLAGS = crsu

OBJS	=	DataIO.o \
		ElectroMagResidu.o \
		FluidDynResidu.o \
		GlobalEquations.o \
		HeatResidu.o \
		LocalEquations.o \
		Multiphase.o \
		Physics.o \
		SUPGParameter.o \
		TransportResidu.o \
		Turbulence.o \
		Viscoel.o \
		ViscoelResidu.o \
		PorousMediaResidu.o

FINCLUDE=	-I ../../../global/include/ \
		-I ../../../kernel/include/ \
		-I ../../../graph/include/ \
		-I ../../../linalg/include/ \
		-I ../../../pblms/include/ \
		-I ../../../tools/include/ \
		-I $(HSL_PATH)/include/

INCLUDE = ../include/

LIB	= ../lib/

lib:  $(OBJS)
	@ar $(ARFLAGS) $(LIBRARY) $(OBJS)
	cp *.mod $(INCLUDE); cp $(LIBRARY) $(LIB)
	
DataIO.o:./DataIO.f90 
	 $(F90) -c $(FFLAGS) ./DataIO.f90 $(FINCLUDE)
	 
ElectroMagResidu.o:./ElectroMagResidu.f90 
	 $(F90) -c $(FFLAGS) ./ElectroMagResidu.f90 $(FINCLUDE)

FluidDynResidu.o:./FluidDynResidu.f90
	 $(F90) -c $(FFLAGS) ./FluidDynResidu.f90 $(FINCLUDE)
	 
GlobalEquations.o:./GlobalEquations.f90 ElectroMagResidu.o \
		FluidDynResidu.o HeatResidu.o LocalEquations.o Multiphase.o \
		Physics.o TransportResidu.o Turbulence.o ViscoelResidu.o Viscoel.o \
		PorousMediaResidu.o
	 $(F90) -c $(FFLAGS) ./GlobalEquations.f90 $(FINCLUDE)
	 
HeatResidu.o:./HeatResidu.f90
	 $(F90) -c $(FFLAGS) ./HeatResidu.f90 $(FINCLUDE)
	 
LocalEquations.o:./LocalEquations.f90 ElectroMagResidu.o \
		FluidDynResidu.o HeatResidu.o TransportResidu.o ViscoelResidu.o \
		PorousMediaResidu.o
	 $(F90) -c $(FFLAGS) ./LocalEquations.f90 $(FINCLUDE)

Multiphase.o: ./Multiphase.f90
	 $(F90) -c $(FFLAGS) ./Multiphase.f90 $(FINCLUDE)

Physics.o: ./Physics.f90
	 $(F90) -c $(FFLAGS) ./Physics.f90 $(FINCLUDE)
	 
SUPGParameter.o:./SUPGParameter.f90
	 $(F90) -c $(FFLAGS) ./SUPGParameter.f90 $(FINCLUDE)
	 
TransportResidu.o:./TransportResidu.f90 SUPGParameter.o
	 $(F90) -c $(FFLAGS) ./TransportResidu.f90 $(FINCLUDE)

Turbulence.o: ./Turbulence.f90
	 $(F90) -c $(FFLAGS) ./Turbulence.f90 $(FINCLUDE)

Viscoel.o: ./Viscoel.f90
	 $(F90) -c $(FFLAGS) ./Viscoel.f90 $(FINCLUDE)
	 
ViscoelResidu.o:./ViscoelResidu.f90 SUPGParameter.o
	 $(F90) -c $(FFLAGS) ./ViscoelResidu.f90 $(FINCLUDE)

PorousMediaResidu.o:./PorousMediaResidu.f90
	 $(F90) -c $(FFLAGS) ./PorousMediaResidu.f90 $(FINCLUDE)

clean:
	 rm -f -r *.o *.mod *.a

purge: 
	 rm -f -r *.o *.mod *.a $(LIB)/*.a $(INCLUDE)/*.mod

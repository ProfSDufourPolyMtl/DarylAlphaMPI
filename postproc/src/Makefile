include ../../make.inc
CFLAGS = -m64 -O2 -ansi -std=c99 -pedantic
#CFLAGS = -O2 -m64 -traceback -fstack-protector

LDFLAGS =  

#CC 	 = /opt/gcc-4.9.0/bin/gcc
CC       = $(DARYL_CC)

DESTBIN  = ../bin

SOLTOVU  = sol2vu

SOLTOVTK = sol2vtk

CINCLUDE  = 

OBJS	  = Solution.o \
	    Sol2Vtk.o \
	    Sol2Vu.o
	    
postproc:$(OBJS)
	 $(CC) -o $(SOLTOVU)  Sol2Vu.o Solution.o $(LDFLAGS)
	 $(CC) -o $(SOLTOVTK) Sol2Vtk.o Solution.o $(LDFLAGS)

Solution.o:Solution.c 
	 $(CC) -c $(CFLAGS) Solution.c $(CINCLUDE)
	 
Sol2Vu.o:Sol2Vu.c 
	 $(CC) -c $(CFLAGS) Sol2Vu.c $(CINCLUDE)
	 
Sol2Vtk.o:Sol2Vtk.c 
	 $(CC) -c $(CFLAGS) Sol2Vtk.c $(CINCLUDE)	 

install:postproc 
	cp $(SOLTOVU) $(DESTBIN)
	cp $(SOLTOVTK) $(DESTBIN)
	
all:	postproc
	cp $(SOLTOVU) $(DESTBIN)
	cp $(SOLTOVTK) $(DESTBIN)
     
clean:
	rm -f -r *.o $(SOLTOVU) $(SOLTOVTK)

include ../config.mk

PROGRAMS := fdm_1d.x

.PHONY: all clean

all: $(PROGRAMS)

fdm_1d.x: fdm_1d.o
	$(FC) $(FFLAGS) -o $@ $^

%.o: %.f90
	$(FC) $(FFLAGS) -c $<

clean: 
	rm -f *.o *.mod *.dat $(PROGRAMS)
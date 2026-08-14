include ../config.mk

PROGRAMS := fdm_psv.x

.PHONY: all clean

all: $(PROGRAMS)

fdm_psv.x: fdm_psv.o m_psv.o
	$(FC) $(FFLAGS) -o $@ $^

fdm_psv.o: m_psv.o

%.o: %.f90
	$(FC) $(FFLAGS) -c $<

clean: 
	rm -f *.o *.mod *.dat $(PROGRAMS)
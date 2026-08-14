include ../config.mk

PROGRAMS := fdm_psv1.x fdm_psv2.x

.PHONY: all clean

all: $(PROGRAMS)

fdm_psv1.x: fdm_psv1.o m_psv.o
	$(FC) $(FFLAGS) -o $@ $^

fdm_psv1.o: m_psv.o

fdm_psv2.x: fdm_psv2.o m_psv.o
	$(FC) $(FFLAGS) -o $@ $^

fdm_psv2.o: m_psv.o

%.o: %.f90
	$(FC) $(FFLAGS) -c $<

clean: 
	rm -f *.o *.mod *.dat $(PROGRAMS)
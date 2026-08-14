include ../config.mk

PROGRAMS := fdm_sh1.x fdm_sh2.x

.PHONY: all clean

all: $(PROGRAMS)

fdm_sh1.x: fdm_sh1.o m_sh.o
	$(FC) $(FFLAGS) -o $@ $^

fdm_sh1.o: m_sh.o

fdm_sh2.x: fdm_sh2.o m_sh.o
	$(FC) $(FFLAGS) -o $@ $^

fdm_sh2.o: m_sh.o

%.o: %.f90
	$(FC) $(FFLAGS) -c $<

clean: 
	rm -f *.o *.mod *.dat $(PROGRAMS)
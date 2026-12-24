#Load the common configuration file
include ../config.mk

#List of the common source files
objs=poisson_fd.o poisson_fem.o conj_grad.o mpcg_fem.o vpoiss_fem.o
src=$(patsubst %.o,%.cc,$(objs))
tgmg_src=tgmg_config.hh tgmg.hh tgmg_problem.hh tgmg.cc tgmg_direct.cc
execs=pfd_test pfd_time pfem_test pfem_sym vpfem_test mat_test mpcg_test helm_test
tests=op_test

#The direct solver needs LAPACK. If the linking flags for LAPACK are blank, then
#everything is built without it.
ifneq ($(strip $(lp_lflags)),)
lp_iflags=-DTGMG_LAPACK
tests+=direct_test
endif

#Makefile rules
all: $(execs) $(tests)

lib: $(tgmg_src)

depend: $(src)
	$(cxx) $(cflags) -MM $(src) >Makefile.dep

-include Makefile.dep

pfd_test: pfd_test.cc poisson_fd.o
	$(cxx) $(cflags) -o $@ $^

pfd_time: pfd_time.cc poisson_fd.o
	$(cxx) $(cflags) -o $@ $^

pfem_test: pfem_test.cc poisson_fem.o
	$(cxx) $(cflags) -o $@ $^

vpfem_test: vpfem_test.cc vpoiss_fem.o
	$(cxx) $(cflags) -o $@ $^

pfem_sym: pfem_sym.cc vpoiss_fem.o
	$(cxx) $(cflags) -o $@ $^

mat_test: mat_test.cc $(tgmg_src) tgmg_predict.hh
	$(cxx) $(cflags) -o $@ $<

mpcg_test: mpcg_test.cc conj_grad.o mpcg_fem.o vpoiss_fem.o
	$(cxx) $(cflags) -o $@ $^

helm_test: helm_test.cc helmholtz.cc helmholtz.hh $(tgmg_src) tgmg_predict.hh
	$(cxx) $(cflags) $(lp_iflags) -o $@ helm_test.cc helmholtz.cc $(lp_lflags)

op_test: op_test.cc $(tgmg_src) tgmg_predict.hh
	$(cxx) $(cflags) -o $@ $<

direct_test: direct_test.cc $(tgmg_src) tgmg_predict.hh
	$(cxx) $(cflags) $(lp_iflags) -o $@ $< $(lp_lflags)

check: $(tests)
	for t in $(tests); do ./$$t || exit 1; done

%.o: %.cc
	$(cxx) $(cflags) -c $<

tgmg.cc: tgmg.in.cc tgmg_compile.pl
	perl tgmg_compile.pl

clean:
	rm -f $(execs) op_test direct_test $(objs)

.PHONY: all check clean lib depend

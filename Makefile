# Load the common configuration file
include ../config.mk

# The library is in src. It is header-only, apart from tgmg.cc, which is made by
# a Perl script. The executables are built in bin.
lib=src/tgmg.cc
iflags=-Isrc
examples=$(addprefix bin/,pfd_test pfd_time pfem_test pfem_sym vpfem_test \
	 mat_test mpcg_test helm_test multi_test elas_test size_test bc_test \
	 iter_test predict_test cycle_test)
tests=bin/op_test bin/debug_test

# The direct solver needs LAPACK. If the linking flags for LAPACK are blank, then
# everything is built without it.
ifneq ($(strip $(lp_lflags)),)
lp_iflags=-DTGMG_LAPACK
tests+=bin/direct_test
endif

# The extended precision example needs the QD library, and is only built if the
# linking flags for it are set
ifneq ($(strip $(qd_lflags)),)
examples+=bin/qd_test
endif

all: $(examples) $(tests)

lib: $(lib)

$(lib): src/tgmg.in.cc src/tgmg_compile.pl
	perl src/tgmg_compile.pl

# The problem classes that each example uses
bin/pfd_test bin/pfd_time bin/size_test bin/predict_test bin/cycle_test: \
	examples/poisson_fd.o
bin/pfem_test bin/size_test: examples/poisson_fem.o
bin/pfem_sym bin/vpfem_test: examples/vpoiss_fem.o
bin/mpcg_test: examples/conj_grad.o examples/mpcg_fem.o examples/vpoiss_fem.o
bin/helm_test: examples/helmholtz.o
bin/elas_test: examples/elasticity.o

# The files that can use LAPACK
examples/helm_test.o examples/helmholtz.o tests/direct_test.o: iflags+=$(lp_iflags)
bin/helm_test bin/direct_test: lflags=$(lp_lflags)

# The file that uses the QD library
examples/qd_test.o: iflags+=$(qd_iflags)
bin/qd_test: lflags=$(qd_lflags)

$(examples): bin/%: examples/%.o
	@mkdir -p bin
	$(cxx) $(cflags) -o $@ $^ $(lflags)

$(tests): bin/%: tests/%.o
	@mkdir -p bin
	$(cxx) $(cflags) -o $@ $^ $(lflags)

# When compiling each object file, the compiler also writes a .d file that lists
# the headers it uses, so that it is rebuilt if any of them change
%.o: %.cc | $(lib)
	$(cxx) $(cflags) $(iflags) -MMD -MP -c -o $@ $<

-include $(wildcard examples/*.d tests/*.d)

check: $(tests)
	for t in $(tests); do $$t || exit 1; done

clean:
	rm -rf bin
	rm -f $(lib) $(addsuffix /*.o,examples tests) $(addsuffix /*.d,examples tests)

.PHONY: all check clean lib

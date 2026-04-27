# Build rules for the embedded-boundary Poisson examples.
#
# The scripts are compiled through Basilisk's shared Makefile.defs. The
# local CFLAGS enable optimization, disable dimensional-analysis checks
# for these dimensionless examples, and select the Jacobi smoother used by
# the multigrid Poisson solver.
CFLAGS += -O2 -disable-dimensions -DJACOBI=1
include $(BASILISK)/Makefile.defs

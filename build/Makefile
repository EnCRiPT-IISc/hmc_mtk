# HMC-MTK: one Makefile for all supported machines.
#
# The settings are chosen from the operating system (found with uname) and the compiler:
#
#     system    COMPILER   wrapper     json-fortran modules
#     macOS     gnu        mpifort     ~/.local/include
#     Linux     intel      mpiifx      ~/.local/include/ifx
#
# Layout (this file is in build/; ".." is the top folder of the package):
#     ../src       source files (concrete types in ../src/op, ../src/classifier, ../src/cv)
#     .            object files and module files (*.mod, *.smod)
#     ../bin       simulate
#
#   make                 build ../bin/simulate
#   make info            show the settings in use
#   make clean
#
# Run make in this folder, or in the top folder, whose Makefile passes every target on
# to this one.
#
# The program needs the MD-MTK library, installed with "make install" in its folder:
#   md_mtk.mod in ${MODDIR}, libmd_mtk.dylib (macOS) or libmd_mtk.so (Linux) in ${LIBDIR}.
# If it was installed with another PREFIX, give the same one here: make PREFIX=/opt/md_mtk
#
# gfortran on Linux is not offered: the code uses the mpi_f08 module, which Intel MPI does
# not provide for gfortran.
#
# Anything particular to one machine (other paths, extra flags) goes in a file
# Makefile.local next to this one (in build/). It is read if it exists and is not tracked by git, so
# this file needs no local edits. Example Makefile.local:
#     PREFIX = /opt/md_mtk
#     EXTRA_F_FLAG = -g

UNAME ?= $(shell uname -s)

ifeq (${UNAME},Darwin)
  COMPILER ?= gnu
else ifeq (${UNAME},Linux)
  COMPILER ?= intel
else
  $(error unsupported system "${UNAME}": add a block for it in the Makefile)
endif

# ── macOS (Apple Silicon), gfortran + Open MPI ────────────────────────────────────────
ifeq (${UNAME}-${COMPILER},Darwin-gnu)
  FC = mpifort
  JSON_INC ?= ${HOME}/.local/include
  JSON_LIB ?= ${HOME}/.local/lib
  OPT_FLAG  = -O3
  F90_FLAG  = -ffree-line-length-none ${OPT_FLAG} ${EXTRA_F_FLAG}
  # the linker needs the SDK location
  export SDKROOT ?= $(shell xcrun --show-sdk-path)

# ── Linux x86-64, Intel oneAPI (ifx, Intel MPI) ───────────────────────────────────────
else ifeq (${UNAME}-${COMPILER},Linux-intel)
  FC = mpiifx
  JSON_INC ?= ${HOME}/.local/include/ifx
  JSON_LIB ?= ${HOME}/.local/lib
  # for debugging: make OPT_FLAG="-O0 -check bounds"
  OPT_FLAG  = -O3 -xHOST
  F90_FLAG  = ${OPT_FLAG} ${EXTRA_F_FLAG}

else
  $(error no settings for COMPILER=${COMPILER} on ${UNAME}; supported: macOS with gnu, Linux with intel)
endif

# where the MD-MTK library was installed:
#   md_mtk.mod in ${MODDIR}     the library in ${LIBDIR}
PREFIX ?= ${HOME}/.local
MODDIR ?= ${PREFIX}/include/md_mtk
LIBDIR ?= ${PREFIX}/lib

# machine-specific settings, if any (may override anything above)
-include Makefile.local

MD_MTK_MOD   = ${MODDIR}/md_mtk.mod
INCLUDE_FLAG = -I ${MODDIR} -I ${JSON_INC}
# the libraries are found at run time through the rpath (each folder given once)
RPATH_FLAG   = $(foreach dir,$(sort ${LIBDIR} ${JSON_LIB}),-Wl,-rpath,${dir})
LIB_FLAG     = -L ${LIBDIR} -lmd_mtk -L ${JSON_LIB} -ljsonfortran ${RPATH_FLAG}

TOP = ..
SRC = ${TOP}/src
BIN = ${TOP}/bin

# sources are looked up in ${SRC} and in its folders of concrete types: the order
# parameters (op), the classifiers (classifier) and the collective variables (cv)
VPATH = ${SRC} ${SRC}/op ${SRC}/classifier ${SRC}/cv

PROG = ${BIN}/simulate

.PHONY: all clean info
all: ${PROG}

#----------------------------------------------------------------------------------------------------
main.o : montecarlo.o input.o
montecarlo.o: order_parameter.o collective_variable.o
utils.o:
spherical_harmonics.o:

move1=verlet.o
${move1}: montecarlo.o

move2=replica_exchange.o
${move2}: montecarlo.o

move3=npt.o
${move3}: montecarlo.o

# submodule of montecarlo that reads the input: it uses the modules of the moves, of the
# cluster, of the crystal and of the order parameters
montecarlo_read.o: montecarlo.o ${move1} ${move2} ${move3} cluster.o crystal.o order_parameter.o collective_variable.o

# submodules of montecarlo: properties and bias of a configuration; log, cls_data and dump
montecarlo_properties.o: montecarlo.o cluster.o crystal.o
montecarlo_output.o: montecarlo.o collective_variable.o

# order parameters: the abstract type is in src, the concrete ones and the reader in src/op
order_parameter.o:

op1=steinhardt.o
${op1}: order_parameter.o spherical_harmonics.o

op2=coordination_number.o
${op2}: order_parameter.o

op3=mcg.o
${op3}: order_parameter.o

# submodule of order_parameter that allocates the order parameters by type: it uses
# their modules
order_parameter_read.o: order_parameter.o ${op1} ${op2} ${op3}

# classifier of crystal-like atoms: the abstract type is in src, the concrete ones and
# the reader in src/classifier
classifier.o:

clf1=svm.o
${clf1}: classifier.o

# submodule of classifier that allocates the classifier by name: it uses the modules of
# the classifiers
classifier_read.o: classifier.o ${clf1}

# collective variables: the abstract type is in src, the concrete ones and the reader
# in src/cv
collective_variable.o: order_parameter.o

cv1=radius.o
${cv1}: collective_variable.o

cv2=min_solvent.o
${cv2}: collective_variable.o order_parameter.o

cv3=volume.o
${cv3}: collective_variable.o

# submodule of collective_variable that allocates the collective variables by name: it
# uses their modules
collective_variable_read.o: collective_variable.o ${cv1} ${cv2} ${cv3}

# largest cluster, and the largest crystal in it
cluster.o: order_parameter.o utils.o
crystal.o: cluster.o order_parameter.o classifier.o utils.o

input.o:

OBJECTS=spherical_harmonics.o utils.o montecarlo.o montecarlo_read.o \
 montecarlo_properties.o montecarlo_output.o main.o input.o \
 ${move1} ${move2} ${move3} \
 order_parameter.o order_parameter_read.o ${op1} ${op2} ${op3} classifier.o classifier_read.o ${clf1} cluster.o crystal.o \
 collective_variable.o collective_variable_read.o ${cv1} ${cv2} ${cv3}

# every file uses md_mtk directly or through another module: recompile all of them when
# the library's module file is reinstalled
${OBJECTS}: ${MD_MTK_MOD}

${MD_MTK_MOD}:
	$(error ${MD_MTK_MOD} not found: install the MD-MTK library, or give its PREFIX)

#----------------------------------------------------------------------------------------------------
${PROG}: ${OBJECTS}
	@mkdir -p ${BIN}
	${FC} ${OPT_FLAG} ${EXTRA_F_FLAG} ${OBJECTS} ${LIB_FLAG} -o ${PROG}

%.o: %.f90
	${FC} ${F90_FLAG} ${INCLUDE_FLAG} -c -fPIC $<

info:
	@echo "system:    ${UNAME}"
	@echo "compiler:  ${COMPILER}  (${FC})"
	@echo "Fortran:   ${F90_FLAG}"
	@echo "include:   ${INCLUDE_FLAG}"
	@echo "link:      ${LIB_FLAG}"
	@echo "md_mtk:    ${MD_MTK_MOD}"
	@echo "built:     ${PROG}"

clean:
	rm -f *.smod *.mod *.o ${PROG}

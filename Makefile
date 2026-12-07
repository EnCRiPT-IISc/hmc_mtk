# HMC-MTK: one Makefile for all supported machines.
#
# The settings are chosen from the operating system (found with uname) and the compiler:
#
#     system    COMPILER   wrapper     json-fortran modules
#     macOS     gnu        mpifort     ~/.local/include
#     Linux     intel      mpiifx      ~/.local/include/ifx
#
#   make                 build ./simulate
#   make info            show the settings in use
#   make clean
#
# The program needs the MD-MTK library, installed with "make install" in its folder:
#   md_mtk.mod in ${MODDIR}, libmd_mtk.dylib (macOS) or libmd_mtk.so (Linux) in ${LIBDIR}.
# If it was installed with another PREFIX, give the same one here: make PREFIX=/opt/md_mtk
#
# gfortran on Linux is not offered: the code uses the mpi_f08 module, which Intel MPI does
# not provide for gfortran.
#
# Anything particular to one machine (other paths, extra flags) goes in a file
# Makefile.local next to this one. It is read if it exists and is not tracked by git, so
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

PROG=simulate

.PHONY: all clean info
all: ${PROG}

#----------------------------------------------------------------------------------------------------
main.o : montecarlo.o
montecarlo.o: system_module.o mcmoves.o input.o
mcmoves.o: system_module.o
utils.o:
system_module.o:
spherical_harmonics.o:

module1=nacl_module.o
${module1}: mcmoves.o system_module.o utils.o spherical_harmonics.o

# hydrate_module.f90 and hydrate_nlist.f90 are not in this folder: uncomment when they are added
#module2=hydrate_module.o
#submodule2_1=hydrate_nlist.o
#
#${module2}: mcmoves.o system_module.o utils.o spherical_harmonics.o
#${submodule2_1}: ${module2}

move1=verlet.o
${move1}: system_module.o mcmoves.o

move2=replica_exchange.o
${move2}: system_module.o mcmoves.o

input.o: system_module.o  mcmoves.o ${module1} ${module2} ${move1} ${move2}

OBJECTS=spherical_harmonics.o system_module.o utils.o mcmoves.o montecarlo.o main.o input.o \
 ${module1} ${module2} ${submodule2_1} ${move1} ${move2}

# every file uses md_mtk directly or through another module: recompile all of them when
# the library's module file is reinstalled
${OBJECTS}: ${MD_MTK_MOD}

${MD_MTK_MOD}:
	$(error ${MD_MTK_MOD} not found: install the MD-MTK library, or give its PREFIX)

#----------------------------------------------------------------------------------------------------
${PROG}: ${OBJECTS}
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

clean:
	rm -f *.smod *.mod *.o ${PROG}

# md_mtk.mod is in ~/.local/include/md_mtk, the json-fortran modules in ~/.local/include
md_mtk_mod=${HOME}/.local/include/md_mtk/md_mtk.mod
inc=-I ${HOME}/.local/include/md_mtk -I ${HOME}/.local/include
# libmd_mtk.dylib and libjsonfortran are found at run time through the rpath
lib=-L ${HOME}/.local/lib -lmd_mtk -ljsonfortran -Wl,-rpath,${HOME}/.local/lib
opt_flag=-O3
f90_flag=${opt_flag}
FC=mpif90
# on macOS the linker needs the SDK location
ifeq ($(shell uname -s),Darwin)
  export SDKROOT ?= $(shell xcrun --show-sdk-path)
endif

executable=simulate

# plain "make" builds the executable
.DEFAULT_GOAL := ${executable}

main.o : montecarlo.o
montecarlo.o: system_module.o mcmoves.o input.o
mcmoves.o: system_module.o
utils.o:
system_module.o:
spherical_harmonics.o:

#----------------------------------------------------------------------------------------------------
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

#----------------------------------------------------------------------------------------------------
input.o: system_module.o  mcmoves.o ${module1} ${module2} ${move1} ${move2}

objects=spherical_harmonics.o system_module.o utils.o mcmoves.o montecarlo.o main.o input.o \
 ${module1} ${module2} ${submodule2_1} ${move1} ${move2}

# every file uses md_mtk directly or through another module: recompile all of them when
# the library's module file is reinstalled
${objects}: ${md_mtk_mod}

#----------------------------------------------------------------------------------------------------
${executable}: ${objects}
	${FC} ${f90_flag} $^ ${lib} -o $@

%.o: %.f90
	${FC} -fPIC ${f90_flag} ${inc} -c $<

clean:
	rm -f *.mod *.smod *.o ${executable}

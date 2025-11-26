##
# Graupel verification and benchmarking
# NVHPC build for GPU
#
# @file
# @version 0.1

TARGET = nvhpc-gpu
SM ?= sm_80

SPACK_PREFIX = /scratch/fhrold/spack/opt/spack/linux-rocky9-zen2/gcc-11.4.1
ICON_PREFIX = /scratch/fhrold/ethz/thesis/icon-model/src
GRAUPEL_PREFIX = /scratch/fhrold/ethz/thesis/graupeltest

F90FLAGS = -g -Mrecursive -Mallocatable=03 -Mstack_arrays -acc=verystrict,gpu -gpu=$(SM) -Mnoflushz -Mnodaz -Mnofma
CXXFLAGS = -g -Wall -Wextra -acc=verystrict,gpu -gpu=$(SM) -Mnoflushz -Mnodaz -fortranlibs -Mnofma
ARGS = -O2

BENCH_INCLUDES = -I $(SPACK_PREFIX)/netcdf-cxx4-4.3.1-taz2y5bduaumfe2pp3vi6j5646dnjx6p/include \
				 -I $(SPACK_PREFIX)/netcdf-c-4.9.2-u5eihgojqzby7bmzg5bjw4jdxpmzyspe/include
BENCH_LIBS = -L $(SPACK_PREFIX)/netcdf-cxx4-4.3.1-taz2y5bduaumfe2pp3vi6j5646dnjx6p/lib64 \
			 -Wl,-rpath -Wl,$(SPACK_PREFIX)/netcdf-cxx4-4.3.1-taz2y5bduaumfe2pp3vi6j5646dnjx6p/lib64

CXX = nvc++
F90 = nvfortran

.PHONY: $(TARGET) all clean
.SUFFIXES:

all: $(GRAUPEL_PREFIX)/main-$(TARGET)-$(SM)
$(TARGET): all

%.smod %.mod: %.f90
	$(F90) $(F90FLAGS) $(ARGS) -fsyntax-only -c $< -o $@

mo_kind.o: $(ICON_PREFIX)/shared/mo_kind.f90
	$(F90) $(F90FLAGS) $(ARGS) $< -cpp -c -o $@

serde.o: $(ICON_PREFIX)/../serialize/serde.f90
	$(F90) $(F90FLAGS) $(ARGS) $< -cpp -c -o $@

mo_physical_constants.o: $(ICON_PREFIX)/shared/mo_physical_constants.f90 mo_kind.mod
	$(F90) $(F90FLAGS) $(ARGS) $< -cpp -c -o $@

mo_aes_thermo.o: $(ICON_PREFIX)/atm_phy_aes/mo_aes_thermo.f90 mo_kind.mod mo_physical_constants.mod
	$(F90) $(F90FLAGS) $(ARGS) $< -cpp -c -o $@

mo_aes_graupel.o: $(ICON_PREFIX)/atm_phy_aes/mo_cloud_mig/mo_aes_graupel.f90 mo_kind.mod mo_physical_constants.mod mo_aes_thermo.mod
	$(F90) $(F90FLAGS) $(ARGS) $< -cpp -c -o $@

graupel_iface.o: $(GRAUPEL_PREFIX)/graupel_iface.f90 mo_aes_graupel.mod
	$(F90) $(F90FLAGS) $(ARGS) $< -cpp -c -o $@

utils.o: $(GRAUPEL_PREFIX)/core/common/utils.cpp
	$(CXX) $(CXXFLAGS) $(ARGS) $^ -c -o $@

io.o: $(GRAUPEL_PREFIX)/io/io.cpp
	$(CXX) $(CXXFLAGS) $(ARGS) $(BENCH_INCLUDES) $^ -c -o $@

main.o: $(GRAUPEL_PREFIX)/main.cpp
	$(CXX) $(CXXFLAGS) $(ARGS) $(BENCH_INCLUDES) $^ -c -o $@

$(GRAUPEL_PREFIX)/main-$(TARGET)-$(SM):   mo_kind.o mo_physical_constants.o mo_aes_thermo.o \
						serde.o mo_aes_graupel.o graupel_iface.o utils.o io.o main.o
	$(CXX) $(CXXFLAGS) $(ARGS) $(BENCH_LIBS) $^ -lnetcdf-cxx4 -lgfortran -o $@

clean:
	rm -f *.o *.mod graupel_ast.f90

# end

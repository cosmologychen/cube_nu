# 主线默认 CPU 构建入口 + 可选 CUDA GPU 构建开关。
#
#   make                                           # 主线默认 CPU 版 -> ./main.x（沿用环境变量 FC/OFLAG/XFLAG/FFTFLAG）
#   make CUDA=1                                    # 可选 GPU 版（默认 dma）-> build/dma/main.gpu.x
#   make CUDA=1 GPU_MEM_MODE=zerocopy              # 可选 GPU 版（zerocopy）-> build/zerocopy/main.gpu.x
#   make CUDA=1 ZIPV=1                             # 启用 ZIPV 速度压缩
#   make CUDA=1 CUDA_HOME=/opt/cuda CUDA_ARCH=sm_80 NVCC=/opt/cuda/bin/nvcc
#   make CUDA=1 MKLROOT=/path/to/mkl CUFFT_INCLUDE=/path/to/cufft/include
#
# GPU 传输模式编译期由 -DCUDA_TRANSPORT_ZEROCOPY 切换；两种模式的对象与模块分别落在
# build/<mode>/，不与主线 CPU 构建产物混用。维度由 parameters.f90 运行时经 bind(C) 传入。

CUDA         ?= 0
GPU_MEM_MODE ?= dma
BUILD_ROOT   ?= build
JCC_FIX_FLAG ?= -Wa,-mbranches-within-32B-boundaries

#OPTIONS+=-CB
OPTIONS+=-DPID
OPTIONS+=-DZIPX
#OPTIONS+=-DZIPV
#OPTIONS+=-DHALOFIND
#OPTIONS+=-DSPEEDTEST

ifeq ($(ZIPV),1)
OPTIONS+=-DZIPV
endif
ifeq ($(SPEEDTEST),1)
OPTIONS+=-DSPEEDTEST
endif

ifeq ($(CUDA),0)
# ==================== 主线默认 CPU 构建（与原主线 Makefile 一致） ====================
MODFILE:=$(filter-out cube_gpu_layout_mod.f90,$(wildcard *.f90))
OBJFILE:= Green.o  power_nu.o $(addprefix ,$(notdir $(MODFILE:.f90=.o))) cicpower_global.o

.PHONY: all clean gpu
all: main.x
	@echo "done"

gpu:
	$(MAKE) CUDA=1

main.x: $(OBJFILE)
	@echo "Link files:"
	$(FC) $(XFLAG) $(OPTIONS) $(OBJFILE) -o $@ $(FFTFLAG)

power_test.x: $(OBJFILE)
	@echo "Link files:"
	$(FC) $(XFLAG) $(OPTIONS) $(OBJFILE) -o $@ $(FFTFLAG)

parameters.o: Makefile basic_functions.f08
variables.o: parameters.o simd.inc
pencil_fft.o: parameters.o
pencil_fft_c.o: parameters.o
pencil_fft_global.o: parameters.o pencil_fft_c.o cubefft.o
cicpower_global.o: ./neutrinos/cicpower_global.f90 variables.o cubefft.o pencil_fft.o pencil_fft_global.o parameters.o
	$(FC) $(OFLAG) $(JCC_FIX_FLAG) $(OPTIONS) $< -o $@ $(FFTFLAG)
power_nu.o: ./neutrinos/power_nu.f90 pencil_fft.o cicpower_global.o
	$(FC) $(OFLAG) $(JCC_FIX_FLAG) $(OPTIONS) $< -o $@ $(FFTFLAG)
timestep.o: power_nu.o variables.o
particle_mesh.o: variables.o pencil_fft.o cubefft.o power_nu.o
initialize.o: variables.o Green.o cubefft.o pencil_fft.o power_nu.o z_checkpoint.txt z_halofind.txt
finalize.o: variables.o cubefft.o pencil_fft.o power_nu.o
kick.o: kick.f90 pm32_order.inc power_nu.o variables.o cubefft.o pencil_fft.o
drift.o: cubefft.o

main.o: $(filter-out main.o,$(OBJFILE))
$(filter-out parameters.o variables.o,$(OBJFILE)): variables.o

power_test.o: $(filter-out power_test.o,$(OBJFILE))

Green.o: ./Green/Green.f90
	$(FC) $(OFLAG) $(JCC_FIX_FLAG) $(OPTIONS) $<
%.o: %.f90 Makefile
	$(FC) $(OFLAG) $(JCC_FIX_FLAG) $(OPTIONS) $< -o $@ $(FFTFLAG)

clean:
	rm -vf *.mod *.o *.out *.err *.x *.tar hostfile_* *~
	rm -rf $(BUILD_ROOT)

else ifeq ($(CUDA),1)
# ==================== 可选 CUDA GPU 构建 ====================
.DEFAULT_GOAL := all

CUDA_HOME     ?= /usr/local/cuda
CUDA_ARCH     ?= sm_75
NVCC          ?= $(CUDA_HOME)/bin/nvcc
CUDA_INCLUDE  ?= $(CUDA_HOME)/include
CUFFT_INCLUDE ?= $(CUDA_HOME)/include
CUDA_LIB      ?= $(CUDA_HOME)/lib64
CUFFT_LIB     ?= $(CUDA_HOME)/lib64
MKLROOT       ?= /opt/intel/oneapi/mkl/latest

# 仅当 FC 为 GNU make 默认值（f77）时回退为 ifort，保留外部环境变量 FC
ifeq ($(origin FC),default)
FC := ifort
endif

ifdef XFLAG
F90FLAGS ?= $(XFLAG)
else
F90FLAGS ?= -O3 -fpp -qopenmp -coarray=distributed -mcmodel=large
endif
FFLAG    ?=
FFTFLAG  ?= -I$(MKLROOT)/include/fftw -qmkl
# C++ 侧使用标准库 std::thread，不启用 -fopenmp，避免与 Intel OpenMP (libiomp5) 混链 libgomp
NVCCFLAGS ?= -O3 -std=c++17 -arch=$(CUDA_ARCH) -I$(CUDA_INCLUDE)

ifeq ($(GPU_MEM_MODE),dma)
TRANSPORT_FLAG :=
else ifeq ($(GPU_MEM_MODE),zerocopy)
TRANSPORT_FLAG := -DCUDA_TRANSPORT_ZEROCOPY
else
$(error Unsupported GPU_MEM_MODE=$(GPU_MEM_MODE); expected dma or zerocopy)
endif

B   := $(BUILD_ROOT)/$(GPU_MEM_MODE)
MOD := $(B)

F90_SRC := Green/Green.f90 neutrinos/cicpower_global.f90 neutrinos/power_nu.f90 \
           $(wildcard *.f90)
F90_OBJ := $(addprefix $(B)/,$(notdir $(F90_SRC:.f90=.o)))
GPU_OBJ := $(B)/pp_force_kernel.o $(B)/pm3_fft_cuda.o \
           $(B)/cube_gpu_worker.o $(B)/cube_gpu_dims.o
OBJ     := $(F90_OBJ) $(GPU_OBJ)

TARGET := $(B)/main.gpu.x

F90COMPILE = $(FC) $(F90FLAGS) $(JCC_FIX_FLAG) $(FFLAG) $(OPTIONS) -DCUDA -module $(MOD) -I$(MOD) -c

CUDA_RPATH := -Wl,-rpath,$(CUDA_LIB)
ifneq ($(CUFFT_LIB),$(CUDA_LIB))
CUDA_RPATH += -Wl,-rpath,$(CUFFT_LIB)
endif

.PHONY: all clean gpu
all: $(TARGET)
gpu: $(TARGET)

$(B):
	mkdir -p $(B)

# ---- Fortran：依赖顺序沿用主线 Makefile，额外加 initialize 的 z 表依赖 ----
$(B)/parameters.o: parameters.f90 basic_functions.f08 | $(B)
	$(F90COMPILE) $< -o $@ $(FFTFLAG)
$(B)/variables.o: $(B)/parameters.o simd.inc
$(B)/pencil_fft.o $(B)/pencil_fft_c.o: $(B)/parameters.o
$(B)/pencil_fft_global.o: $(B)/parameters.o $(B)/pencil_fft_c.o $(B)/cubefft.o
$(B)/Green.o: Green/Green.f90 $(B)/parameters.o $(B)/variables.o | $(B)
	$(F90COMPILE) $< -o $@
$(B)/cicpower_global.o: neutrinos/cicpower_global.f90 $(B)/variables.o $(B)/cubefft.o \
                        $(B)/pencil_fft.o $(B)/pencil_fft_global.o $(B)/parameters.o | $(B)
	$(F90COMPILE) $< -o $@ $(FFTFLAG)
$(B)/power_nu.o: neutrinos/power_nu.f90 $(B)/pencil_fft.o $(B)/cicpower_global.o | $(B)
	$(F90COMPILE) $< -o $@ $(FFTFLAG)
$(B)/cubefft.o: $(B)/pencil_fft.o
$(B)/drift.o: $(B)/cubefft.o
$(B)/timestep.o: $(B)/power_nu.o $(B)/variables.o
$(B)/particle_mesh.o: $(B)/variables.o $(B)/pencil_fft.o $(B)/cubefft.o $(B)/power_nu.o
$(B)/initialize.o: $(B)/variables.o $(B)/Green.o $(B)/cubefft.o $(B)/pencil_fft.o \
                   $(B)/power_nu.o z_checkpoint.txt z_halofind.txt
$(B)/finalize.o: $(B)/variables.o $(B)/cubefft.o $(B)/pencil_fft.o $(B)/power_nu.o
$(B)/kick.o: kick.f90 pm32_order.inc $(B)/power_nu.o $(B)/variables.o $(B)/cubefft.o \
             $(B)/pencil_fft.o $(B)/cube_gpu_layout_mod.o | $(B)
	$(F90COMPILE) $< -o $@ $(FFTFLAG)
$(B)/cube_gpu_layout_mod.o: cube_gpu_layout_mod.f90 $(B)/parameters.o $(B)/variables.o | $(B)
	$(F90COMPILE) $< -o $@
$(B)/buffer_grid.o $(B)/buffer_particle.o $(B)/checkpoint.o $(B)/cubefft.o \
$(B)/drift.o $(B)/particle_initialization.o: $(B)/variables.o
$(B)/main.o: $(filter-out $(B)/main.o,$(F90_OBJ))

$(B)/%.o: %.f90 | $(B)
	$(F90COMPILE) $< -o $@ $(FFTFLAG)

$(B)/%.o: Green/%.f90 | $(B)
	$(F90COMPILE) $< -o $@

$(B)/%.o: neutrinos/%.f90 | $(B)
	$(F90COMPILE) $< -o $@ $(FFTFLAG)

# ---- CUDA / C++：维度走运行时 Layout，头文件不再生成 ----
$(B)/pp_force_kernel.o: pp_force_kernel.cu cube_gpu_dims.hpp gpu_budget.hpp \
                        gpu_transport.hpp subtile_work_pool.hpp | $(B)
	$(NVCC) $(NVCCFLAGS) -DCUDA $(TRANSPORT_FLAG) -c $< -o $@

$(B)/pm3_fft_cuda.o: pm3_fft_cuda.cu cube_gpu_dims.hpp gpu_budget.hpp \
                     gpu_transport.hpp | $(B)
	$(NVCC) $(NVCCFLAGS) -DCUDA $(TRANSPORT_FLAG) -I$(CUFFT_INCLUDE) -c $< -o $@

$(B)/cube_gpu_worker.o: cube_gpu_worker.cpp cube_gpu_dims.hpp gpu_budget.hpp \
                            gpu_transport.hpp subtile_work_pool.hpp | $(B)
	$(NVCC) $(NVCCFLAGS) -DCUDA $(TRANSPORT_FLAG) -c $< -o $@

$(B)/cube_gpu_dims.o: cube_gpu_dims.cpp cube_gpu_dims.hpp | $(B)
	$(NVCC) $(NVCCFLAGS) -c $< -o $@

# ---- 链接（FFTFLAG 里含 -qmkl/-mkl，必须出现在链接行）----
$(TARGET): $(OBJ) | $(B)
	$(FC) $(F90FLAGS) $(FFLAG) $(OPTIONS) -DCUDA $(OBJ) -o $@ \
	    $(FFTFLAG) -L$(CUDA_LIB) -L$(CUFFT_LIB) $(CUDA_RPATH) -lcudart -lcufft -lstdc++ -lpthread

clean:
	rm -rf $(BUILD_ROOT)

else
$(error Unsupported CUDA=$(CUDA); expected 0 or 1)
endif

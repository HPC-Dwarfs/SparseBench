# Host C compiler (used for .c files)
ifeq ($(strip $(ENABLE_MPI)),true)
CC = mpicc
DEFINES += -D_MPI
else
CC = gcc
endif

# CUDA compiler
NVCC = nvcc

# Linker: use nvcc so it can resolve CUDA runtime symbols
LD = $(NVCC)

ifeq ($(strip $(ENABLE_OPENMP)),true)
OPENMP   = -fopenmp
endif

VERSION  = --version
CFLAGS   = -O3 -g -std=c99 $(OPENMP)
LFLAGS   = -Xcompiler "$(OPENMP)" -lm $(CUDA_ARCH)

# NVCC flags — host compiler options passed via -Xcompiler
# CUDA_ARCH ?= sm_80
NVCCFLAGS = -O3 -g $(CUDA_ARCH) -Xcompiler "$(OPENMP)"

DEFINES  += -D_GNU_SOURCE -DRUNTIME_BACKEND_IS_CUDA
INCLUDES  =
# cuBLAS: ChebFD Gram matrices and block update (cuda_vector_stream.cu)
LIBS      = -lcudart -lcublas -lm

# Dense eigensolver for the ChebFD GPU path (ortho Gram + Rayleigh-Ritz):
#   CUSOLVER (default) cusolverDnXsyevd on the device; SPARSEBENCH_EIGEN=jacobi
#            at runtime switches the same binary to host Jacobi
#   JACOBI   host cyclic Jacobi only (no cuSOLVER dependency)
CHEB_EIGEN ?= CUSOLVER
ifeq ($(strip $(CHEB_EIGEN)),CUSOLVER)
DEFINES  += -DCHEB_EIGEN_CUSOLVER
LIBS     += -lcusolver
endif

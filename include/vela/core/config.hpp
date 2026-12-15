// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <cstdint>

// ---------------------------------------------------------------------------
// Host/device annotations.
//
// Kernel bodies are written once as lambdas annotated with VELA_HD and run on
// either backend (CUDA or the CPU reference backend). Any translation unit
// that launches kernels (includes vela/core/exec.hpp) must be compiled by nvcc
// when VELA_ENABLE_CUDA is set; CMake does that via vela_cuda_sources().
// In CUDA builds VELA_LAMBDA is a __device__ lambda: only kernels call it,
// and unlike a __host__ __device__ lambda (nvcc's __nv_hdl_wrapper_t, which
// copies through helpers local to one translation unit) it is a plain,
// trivially copyable object, which automatic graphs need (exec.hpp).
// ---------------------------------------------------------------------------
#if defined(__CUDACC__)
#define VELA_HD __host__ __device__
#define VELA_DEVICE __device__
#define VELA_LAMBDA [=] __device__
// A kernel that may also run on the host (mem::HostScope).
#define VELA_HD_LAMBDA [=] __host__ __device__
// A device helper kept out of line: CUDA 12.6's device compiler never
// finishes kernels that inline many "pointer ? a : b" helpers (the local
// time stepping 1/deltaT of the Euler solvers); 12.9 is unaffected.
#define VELA_NOINLINE __noinline__
#else
#define VELA_HD
#define VELA_DEVICE
#define VELA_LAMBDA [=]
#define VELA_HD_LAMBDA [=]
#define VELA_NOINLINE
#endif

namespace vela {

// Index type for cells, faces and points. 32-bit like OpenFOAM's default
// WM_LABEL_SIZE=32; halves index bandwidth compared with 64-bit and covers
// meshes up to ~2 billion cells per GPU, far beyond device memory limits.
using label = std::int32_t;

// Floating-point type for fields and geometry. Double by default: CFD pressure
// solves need FP64 to converge reliably. Single precision is available for
// experiments and for mixed-precision components later.
#if defined(VELA_SINGLE_PRECISION)
using scalar = float;
#else
using scalar = double;
#endif

// Set from project(VERSION) in CMakeLists.txt; the fallback is for builds
// that bypass CMake.
#if defined(VELA_VERSION_STRING)
inline constexpr const char* versionString = VELA_VERSION_STRING;
#else
inline constexpr const char* versionString = "0.1.0";
#endif

}  // namespace vela

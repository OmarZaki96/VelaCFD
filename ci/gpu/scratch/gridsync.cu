// Per-iteration cost of 10 dependent phases over n doubles:
// (A) 10 kernels replayed as a CUDA graph, (B) one cooperative kernel
// with grid.sync() between phases. Build: nvcc -O3 -arch=sm_80 bench.cu
#include <cooperative_groups.h>
#include <cstdio>
#include <vector>
namespace cg = cooperative_groups;
#define CK(x) do { cudaError_t e = (x); if (e != cudaSuccess) { printf("%s:%d %s\n", __FILE__, __LINE__, cudaGetErrorString(e)); return 1; } } while (0)

__global__ void phase(int n, double* a, const double* b, int k) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) a[i] = 0.5 * a[i] + b[(i * 7 + k) % n];
}

__global__ void coop(int n, double* a, double* b, int iters) {
    cg::grid_group g = cg::this_grid();
    for (int it = 0; it < iters; ++it)
        for (int k = 0; k < 10; ++k) {
            double* x = (k & 1) ? b : a;
            const double* y = (k & 1) ? a : b;
            for (int i = blockIdx.x * blockDim.x + threadIdx.x; i < n; i += gridDim.x * blockDim.x)
                x[i] = 0.5 * x[i] + y[(i * 7 + k) % n];
            g.sync();
        }
}

int main() {
    int dev = 0, sms = 0, perSm = 0;
    CK(cudaDeviceGetAttribute(&sms, cudaDevAttrMultiProcessorCount, dev));
    CK(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&perSm, coop, 256, 0));
    printf("SMs %d, coop blocks per SM %d\n", sms, perSm);
    const int iters = 2000;
    for (int n : {4000, 20000, 50000, 100000, 200000}) {
        double *a, *b;
        CK(cudaMalloc(&a, n * sizeof(double)));
        CK(cudaMalloc(&b, n * sizeof(double)));
        CK(cudaMemset(a, 0, n * sizeof(double)));
        CK(cudaMemset(b, 0, n * sizeof(double)));
        const int grid = (n + 255) / 256;
        cudaStream_t s;
        CK(cudaStreamCreate(&s));
        cudaGraph_t gr;
        cudaGraphExec_t ex;
        CK(cudaStreamBeginCapture(s, cudaStreamCaptureModeGlobal));
        for (int k = 0; k < 10; ++k) phase<<<grid, 256, 0, s>>>(n, (k & 1) ? b : a, (k & 1) ? a : b, k);
        CK(cudaStreamEndCapture(s, &gr));
        CK(cudaGraphInstantiate(&ex, gr, 0));
        cudaEvent_t e0, e1;
        cudaEventCreate(&e0);
        cudaEventCreate(&e1);
        for (int w = 0; w < 50; ++w) CK(cudaGraphLaunch(ex, s));
        cudaEventRecord(e0, s);
        for (int it = 0; it < iters; ++it) CK(cudaGraphLaunch(ex, s));
        cudaEventRecord(e1, s);
        CK(cudaEventSynchronize(e1));
        float msA = 0;
        cudaEventElapsedTime(&msA, e0, e1);
        // B: cooperative, grid capped by residency
        int cgrid = grid < sms * perSm ? grid : sms * perSm;
        int it2 = iters;
        void* args[] = {&n, &a, &b, &it2};
        CK(cudaLaunchCooperativeKernel((void*)coop, cgrid, 256, args, 0, s));
        cudaEventRecord(e0, s);
        CK(cudaLaunchCooperativeKernel((void*)coop, cgrid, 256, args, 0, s));
        cudaEventRecord(e1, s);
        CK(cudaEventSynchronize(e1));
        float msB = 0;
        cudaEventElapsedTime(&msB, e0, e1);
        // B2: cooperative with one block per SM
        int cgrid2 = sms < grid ? sms : grid;
        CK(cudaLaunchCooperativeKernel((void*)coop, cgrid2, 256, args, 0, s));
        cudaEventRecord(e0, s);
        CK(cudaLaunchCooperativeKernel((void*)coop, cgrid2, 256, args, 0, s));
        cudaEventRecord(e1, s);
        CK(cudaEventSynchronize(e1));
        float msC = 0;
        cudaEventElapsedTime(&msC, e0, e1);
        printf("n %7d: graph 10 kernels %.2f us/iter | coop grid %d: %.2f us/iter | coop grid %d: %.2f us/iter\n", n,
               1000 * msA / iters, cgrid, 1000 * msB / iters, cgrid2, 1000 * msC / iters);
        cudaFree(a);
        cudaFree(b);
    }
    return 0;
}

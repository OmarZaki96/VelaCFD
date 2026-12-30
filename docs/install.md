# Installing VelaCFD

VelaCFD is a single executable, `vela`. Pick one of the ways below; all
of them give the same `vela` as a build from source (see the
[README](../README.md#building)).

> **Tested for 0.11.0:** the CPU `.deb`, installed in a clean Ubuntu 24.04
> container by following this page, meshes and runs pitzDaily, cavity (with a
> restart), damBreak on 4 processes, multiRegionHeater and forwardStep.
>
> **Tested for 0.9.0:** the CPU `.deb` is installed and runs the icoFoam
> cavity with the same fields as a source build. The CUDA `.deb` is installed on an
> NVIDIA A100 and gives solver output identical, line for line, to a source build on
> pitzDailyLaminar, at about 1M cells and on a small mesh. The Windows zip runs
> the cavity on Windows (GitHub's `windows-latest` runner) with the same fields as Linux,
> and every release repeats that check. The images only start `vela -help`.
> Please report problems on the
> [issue tracker](https://github.com/OmarZaki96/VelaCFD/issues).

## Known issues in 0.11.0

These give a wrong result without a warning in 0.11.0 and every earlier
release. Their fixes are in testing for the next release:

- OpenFOAM 13/14 compressible and buoyant cases with `CrankNicolson`: up to
  1e-1 off ([PR 681](https://github.com/OmarZaki96/VelaCFD/pull/681)).
- k-epsilon and k-omega SST on 2 or more processes: off next to processor
  boundaries, by 1e-4 and 1.5e-3
  ([PR 677](https://github.com/OmarZaki96/VelaCFD/pull/677)).
- Restarts of multi-region heat-transfer cases
  ([PR 684](https://github.com/OmarZaki96/VelaCFD/pull/684)):
  - v1912, v2412 and v2606 chtMultiRegionFoam and chtMultiRegionSimpleFoam
    move a restarted fluid region's pressure to `pRefValue`, which OpenFOAM
    doesn't (snappyMultiRegionHeater: U 2.6e-2 off).
  - v2412 and v2606 chtMultiRegionFoam with `pressureInletOutletVelocity` and
    kOmegaSST start with nut 1.5e-3 off on inflow faces.
  - Coupled walls with `thicknessLayers`/`kappaLayers` misread the form
    OpenFOAM writes back (`List<scalar> 1(0.003)`), which every restart and
    every decomposed case contains (wall T 4.7e-4 K off).
  - `directionalPressureGradientExplicitSource` and `meanVelocityForce` in a
    region re-read the saved gradient on a restart, where OpenFOAM starts
    from the initial one (windshieldCondensation: cabin U 27% off).
- v2412 and v2606 solar-load and view-factor walls with `thermalInertia` use
  the wrong wall temperature in the first step after a restart.

## Linux package (Ubuntu 24.04)

From 0.8.0, each [release](https://github.com/OmarZaki96/VelaCFD/releases) has two packages, built on Ubuntu 24.04 for x86-64:

| Package | Runs on | Needs |
|---|---|---|
| `velacfd-<version>-linux-x86_64-cuda.deb` | NVIDIA GPUs (A100, H100, RTX 30xx/40xx) | an NVIDIA driver for CUDA 12; no CUDA toolkit |
| `velacfd-<version>-linux-x86_64-cpu.deb` | any x86-64 CPU (OpenMP) | nothing |

```bash
# NVIDIA GPU
curl -LO https://github.com/OmarZaki96/VelaCFD/releases/download/v0.11.0/velacfd-0.11.0-linux-x86_64-cuda.deb
sudo apt install ./velacfd-0.11.0-linux-x86_64-cuda.deb

# CPU only
curl -LO https://github.com/OmarZaki96/VelaCFD/releases/download/v0.11.0/velacfd-0.11.0-linux-x86_64-cpu.deb
sudo apt install ./velacfd-0.11.0-linux-x86_64-cpu.deb

vela -help
```

The `./` matters: without it `apt` looks for a package of that name in its
repositories. `apt` installs what `vela` links to (OpenMP, zlib, the Open MPI
library, Scotch), but not the `mpirun` launcher. For decomposed runs
(`mpirun -np 4 vela -parallel`) install it too:

```bash
sudo apt install openmpi-bin
```

On a machine shared with other work, start decomposed CPU runs with
`OMP_NUM_THREADS=1` so the processes and their threads don't add up to more
than the cores ([details](parallel.md)). The
two packages replace each other; both install `/usr/bin/vela`, the
documentation in `/usr/share/doc/velacfd` and the OpenFOAM run environment
in `/usr/share/velacfd/openfoam-env` (`source
/usr/share/velacfd/openfoam-env/etc/bashrc` runs OpenFOAM tutorial
scripts unchanged, see [openfoam-env.md](openfoam-env.md)).

The same files are also published as `.tar.gz` archives (`bin/vela` and
`share/doc/velacfd`) for other distributions: unpack anywhere and put
`bin` on `PATH`. They need the shared libraries listed above.

## Container image

From 0.8.0, each release publishes `ghcr.io/omarzaki96/velacfd:<version>-cuda`
and `:<version>-cpu` (and `latest-cuda`, `latest-cpu`).

```bash
# NVIDIA GPU (needs the NVIDIA Container Toolkit on the host)
docker run --rm --gpus all --user "$(id -u):$(id -g)" -v "$PWD:/case" \
    ghcr.io/omarzaki96/velacfd:latest-cuda -case /case

# CPU
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD:/case" \
    ghcr.io/omarzaki96/velacfd:latest-cpu -case /case
```

The image's entry point is `vela`, so anything after the image name is
passed to it: `... velacfd:latest-cpu blockMesh -case /case` runs the blockMesh
utility. `--user` makes the results on the mounted case yours. Decomposed
runs work inside one container: `--entrypoint mpirun ... velacfd:latest-cuda
-np 2 vela -parallel -case /case`.

To build the images yourself, from the repository root:

```bash
docker build -f packaging/docker/Dockerfile.cuda -t velacfd:cuda .
docker build -f packaging/docker/Dockerfile.cpu -t velacfd:cpu .
```

## Building packages from source

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DVELA_BUILD_TESTS=OFF \
      -DVELA_INSTALL_SOLVER_EXECUTABLES=OFF -DCMAKE_SKIP_INSTALL_ALL_DEPENDENCY=ON
cmake --build build -j --target vela_cli
cd build && cpack -G "TGZ;DEB"
```

Packages leave out the per-solver executables (`velaSimple`, ...): `vela`
runs every solver from `application` in `system/controlDict`.

## Windows

Each release from 0.8.0 except 0.10.0 has `velacfd-<version>-windows-x86_64-cpu.zip`: unzip
it and run `bin\vela.exe` from a case directory, as on Linux. It is one
self-contained executable (no DLLs or runtime to install) and runs on the CPU
with OpenMP threads. Compared with the Linux build it leaves out:

- the GPU backend (use the CUDA package or image under WSL 2 for an NVIDIA GPU),
- MPI, so decomposed cases run with `vela -parallel` only under WSL 2,
- `#codeStream` and `coded` entries, which compile a library at run time.

Results are the same as the Linux build's: the binary is cross-compiled with
MinGW-w64 and CI checks the icoFoam cavity against the Linux result.

To build it yourself on Linux:

```bash
sudo apt-get install g++-mingw-w64-x86-64-posix libz-mingw-w64-dev
cmake -S . -B build-win -DCMAKE_TOOLCHAIN_FILE=packaging/windows/mingw-w64.cmake \
      -DCMAKE_BUILD_TYPE=Release -DVELA_ENABLE_CUDA=OFF -DVELA_ENABLE_MPI=OFF \
      -DVELA_BUILD_TESTS=OFF -DVELA_INSTALL_SOLVER_EXECUTABLES=OFF \
      -DCMAKE_SKIP_INSTALL_ALL_DEPENDENCY=ON
cmake --build build-win -j --target vela_cli
cd build-win && cpack
```

# Installing VelaCFD

VelaCFD is a single executable, `vela`. Pick one of the ways below; all
of them give the same `vela` as a build from source (see the
[README](../README.md#building)).

## Linux package (Ubuntu 24.04)

From 0.8.0, each [release](https://github.com/OmarZaki96/VelaCFD/releases) has two packages, built on Ubuntu 24.04 for x86-64:

| Package | Runs on | Needs |
|---|---|---|
| `velacfd-<version>-linux-x86_64-cuda.deb` | NVIDIA GPUs (A100, H100, RTX 30xx/40xx) | an NVIDIA driver for CUDA 12; no CUDA toolkit |
| `velacfd-<version>-linux-x86_64-cpu.deb` | any x86-64 CPU (OpenMP) | nothing |

```bash
sudo apt install ./velacfd-0.7.0-linux-x86_64-cuda.deb
vela -help
```

`apt` installs what `vela` links to (OpenMP, zlib, Open MPI, Scotch). The
two packages replace each other; both install `/usr/bin/vela` and the
documentation in `/usr/share/doc/velacfd`.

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

Not packaged yet. Use the Linux package or the container image under
WSL 2, which also gives the GPU build access to an NVIDIA GPU.

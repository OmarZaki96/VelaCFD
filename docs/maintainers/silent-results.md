# Silent wrong results found after each release

A *silent wrong result* is a case that ran without a warning and gave a
different answer from the OpenFOAM version it was written for. A setting
that VelaCFD refuses by name is not one. 1.0 needs two releases in a row
with no new entries here ([roadmap](../roadmap.md#10)).

For each release, list the silent wrong results that were found **after it
shipped** and that it contains. Name the fix's PR and the release that
fixes it. A wrong result that was found and fixed before the release went
out doesn't count against it.

How to keep this up to date:

- A `changelog.d/*.fixed.md` fragment for a silent wrong result says so
  ("gave a wrong result without a warning", with how far off) and names the
  oldest release it affects.
- The release PR moves those fixes into this file, against every release
  they affect, along with any known issues it lists.

| Release | Clean? | Silent wrong results found after it shipped |
|---|---|---|
| 0.12.1 | no | Its [known issues](../install.md#known-issues-in-0121), about 80 found while it was being tested, none new in 0.12.x: for example OpenFOAM 13/14 `coneInjection` in steady clouds, OpenFOAM 14 cases with only OpenFOAM 13 `combustionProperties`, boundary conditions without a `value` entry, MRF on moving meshes, probes just past a face, and in-between OpenFOAM versions run with a neighbour's rules. Fixes go into 0.13. |
| 0.12.0 | no | Its [known issues](../install.md#known-issues-in-0120), about 70 found while it was being released, for example the v2412/v2606 MRF pressure-work term, fireFoam heated walls, `select` entries, NaN runs that keep going, and many OpenFOAM 13/14 restarts. They are also in 0.11.0, except the decomposed OpenFOAM 13/14 restart with moving non-conformal couples. Fixes go into 0.12.1. |
| 0.11.0 | no | OpenFOAM 13/14 compressible and buoyant Crank-Nicolson, up to 1e-1 ([681](https://github.com/OmarZaki96/VelaCFD/pull/681)). k-epsilon and k-omega SST next to processor boundaries, 1e-4 to 1.5e-3 ([677](https://github.com/OmarZaki96/VelaCFD/pull/677)). Heat-transfer restarts: pRefValue shift, `thicknessLayers` in its written form, region gradient sources ([684](https://github.com/OmarZaki96/VelaCFD/pull/684)). chtMultiRegion `frozenFlow` ignored, v2412 solid correctors and thermal shells ([696](https://github.com/OmarZaki96/VelaCFD/pull/696)). v2412 region-film splash heat and decomposed film pressure gradient ([703](https://github.com/OmarZaki96/VelaCFD/pull/703)). OpenFOAM 13/14 XiFluid restarts, up to 5e-2 ([683](https://github.com/OmarZaki96/VelaCFD/pull/683)). GPU builds: parcels exactly on a face put into the wrong cell, up to 155% in v2412 DPMFoam ([734](https://github.com/OmarZaki96/VelaCFD/pull/734)); rhoCentralFoam outlets ([752](https://github.com/OmarZaki96/VelaCFD/pull/752)), the TVD limiter ([754](https://github.com/OmarZaki96/VelaCFD/pull/754)) and fieldAverage ([750](https://github.com/OmarZaki96/VelaCFD/pull/750)) rounded differently from the CPU. Also nearly everything in the 0.12.0 row. |
| 0.10.0 | no | Every wrong result listed in the 0.11.0 highlights, for example v2412 and v2606 Crank-Nicolson, the per-version boundary-condition audit, OpenFOAM 13/14 alpha sub-cycles, blockMesh `units [mm]`, and GPU parcels missing walls. Also everything in the 0.11.0 row above. |
| 0.9.0 and earlier | no | Each later release's highlights list wrong results that were present before. |

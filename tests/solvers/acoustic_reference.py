#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Independent reference for the acousticFoam gate.

  acoustic_reference.py init <case> <nx> <ny> <lx> <ly>
      writes <case>/0/pa: a Gaussian pulse on the nx x ny cell grid of the
      box [0, lx] x [0, ly] (blockMesh cell order).
  acoustic_reference.py run <case> <nx> <ny> <lx> <ly> <c0> <speed> <dt> <steps> <nCorr> <out>
      steps OpenFOAM v2412's acousticFoam algorithm on that grid and writes
      the cell values to <out> (one per line):
        d2dt2(pa) - c0^2 fvc::laplacian(pa) = 0, Euler d2dt2 (fixed dt, old-old
        level = initial field at the first step), the explicit Laplacian taken
        before the matrix updates the boundary coefficients;
        left/right acousticWaveTransmissive (advectiveSpeed `speed`, Euler):
        refValue = last step's face value, valueFraction 1/(1 + speed dt dc),
        snGrad from the coefficients (zero before the first update, as the
        dictionary constructor's valueFraction 0); top/bottom zeroGradient.
"""

import math
import sys


def pulse(x, y, lx, ly):
    return 1000.0 * math.exp(-((x - 0.5 * lx) ** 2 + (y - 0.45 * ly) ** 2) / (0.01 * lx * lx))


def init(case, nx, ny, lx, ly):
    dx, dy = lx / nx, ly / ny
    vals = [pulse((i + 0.5) * dx, (j + 0.5) * dy, lx, ly) for j in range(ny) for i in range(nx)]
    body = "\n".join(f"{v:.17g}" for v in vals)
    with open(f"{case}/0/pa", "w") as f:
        f.write(f"""FoamFile {{ version 2.0; format ascii; class volScalarField; object pa; }}
dimensions [1 -1 -2 0 0 0 0];
internalField nonuniform List<scalar> {len(vals)}
(
{body}
);
boundaryField
{{
    left {{ type acousticWaveTransmissive; advectiveSpeed SPEED; value uniform 0; }}
    right {{ type acousticWaveTransmissive; advectiveSpeed SPEED; value uniform 0; }}
    walls {{ type zeroGradient; }}
    frontAndBack {{ type empty; }}
}}
""")


def run(case, nx, ny, lx, ly, c0, speed, dt, steps, ncorr, out):
    dx, dy = lx / nx, ly / ny
    dcb = 2.0 / dx  # boundary deltaCoeffs of the left/right faces
    alpha = speed * dt * dcb
    vfrac = 1.0 / (1.0 + alpha)
    p = [pulse((i + 0.5) * dx, (j + 0.5) * dy, lx, ly) for j in range(ny) for i in range(nx)]
    p0 = p[:]
    # left/right face values and their mixed coefficients
    bl, br = [0.0] * ny, [0.0] * ny
    refl, refr = bl[:], br[:]
    updated = False
    for _ in range(steps):
        p00, p0 = p0, p[:]
        oldl, oldr = bl[:], br[:]
        for _ in range(ncorr):
            lap = [0.0] * (nx * ny)
            for j in range(ny):
                for i in range(nx):
                    k = j * nx + i
                    c = p[k]
                    s = 0.0
                    s += ((p[k + 1] - c) / dx) if i < nx - 1 else \
                        (vfrac * (refr[j] - c) * dcb if updated else 0.0)
                    s += ((p[k - 1] - c) / dx) if i > 0 else \
                        (vfrac * (refl[j] - c) * dcb if updated else 0.0)
                    s *= dy  # face area (unit depth)
                    if j < ny - 1:
                        s += (p[k + nx] - c) / dy * dx
                    if j > 0:
                        s += (p[k - nx] - c) / dy * dx
                    lap[k] = s / (dx * dy)
            # matrix construction updates the coefficients
            refl, refr = oldl, oldr
            updated = True
            p = [p0[k] * 2.0 - p00[k] + dt * dt * c0 * c0 * lap[k] for k in range(nx * ny)]
            bl = [vfrac * refl[j] + (1 - vfrac) * p[j * nx] for j in range(ny)]
            br = [vfrac * refr[j] + (1 - vfrac) * p[j * nx + nx - 1] for j in range(ny)]
    with open(out, "w") as f:
        f.write("\n".join(f"{v:.17g}" for v in p) + "\n")


if __name__ == "__main__":
    a = sys.argv
    if a[1] == "init":
        init(a[2], int(a[3]), int(a[4]), float(a[5]), float(a[6]))
    else:
        run(a[2], int(a[3]), int(a[4]), float(a[5]), float(a[6]), float(a[7]), float(a[8]), float(a[9]),
            int(a[10]), int(a[11]), a[12])

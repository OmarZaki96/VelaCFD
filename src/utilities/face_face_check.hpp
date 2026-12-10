// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The lines that OpenFOAM v1912's primitiveMesh::checkFaceFaces prints even
// with report off (checkMesh(false) after attach/detach topology changes):
// identical duplicate (baffle) faces, duplicate faces of different sizes,
// and faces whose shared points are not consecutive on both faces. Pairs
// facei < nbFacei sharing points are checked once; each face counts at most
// once per error kind.
#pragma once

#include <algorithm>
#include <map>
#include <string>
#include <vector>

#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities {

inline std::string checkFaceFacesLog(const PolyMesh& m) {
    const label nF = m.nFaces();
    std::vector<std::vector<label>> pointFaces(m.points.size());
    for (label f = 0; f < nF; ++f)
        for (label k = 0; k < m.faceSize(f); ++k) pointFaces[static_cast<std::size_t>(m.face(f)[k])].push_back(f);
    long nBaffle = 0, nDup = 0, nOrder = 0;
    auto wrap = [](label i, label n) { return i >= n ? 0 : (i < 0 ? n - 1 : i); };
    for (label fi = 0; fi < nF; ++fi) {
        const label* cf = m.face(fi);
        const label cn = m.faceSize(fi);
        std::map<label, label> common;
        for (label k = 0; k < cn; ++k)
            for (label nb : pointFaces[static_cast<std::size_t>(cf[k])])
                if (fi < nb) ++common[nb];
        bool dupErr = false, orderErr = false;
        for (const auto& [nb, nCommon] : common) {
            const label nn = m.faceSize(nb);
            if (nCommon == nn || nCommon == cn) {
                if (nn != cn)
                    dupErr = true;
                else
                    ++nBaffle;
            }
        }
        for (const auto& [nb, nCommon] : common) {
            const label* nf = m.face(nb);
            const label nn = m.faceSize(nb);
            if (!(nCommon >= 2 && nCommon != nn && nCommon != cn)) continue;
            for (label fp = 0; fp < cn; ++fp) {
                label nbI = -1;
                for (label k = 0; k < nn; ++k)
                    if (nf[k] == cf[fp]) {
                        nbI = k;
                        break;
                    }
                if (nbI == -1) continue;
                const label fpP = wrap(fp + 1, cn), fpM = wrap(fp - 1, cn);
                const label nbP = wrap(nbI + 1, nn), nbM = wrap(nbI - 1, nn);
                label curInc, nbInc;
                if (nf[nbP] == cf[fpP]) {
                    curInc = 1;
                    nbInc = 1;
                } else if (nf[nbP] == cf[fpM]) {
                    curInc = -1;
                    nbInc = 1;
                } else if (nf[nbM] == cf[fpM]) {
                    curInc = -1;
                    nbInc = -1;
                } else {
                    curInc = 1;
                    nbInc = -1;
                }
                label curFp = fp, curNb = nbI;
                do {
                    curFp = wrap(curFp + curInc, cn);
                    curNb = wrap(curNb + nbInc, nn);
                } while (cf[curFp] == nf[curNb]);
                curInc = -curInc;
                nbInc = -nbInc;
                for (label c = 0; c < nCommon; ++c) {
                    curFp = wrap(curFp + curInc, cn);
                    curNb = wrap(curNb + nbInc, nn);
                    if (cf[curFp] != nf[curNb]) {
                        orderErr = true;
                        break;
                    }
                }
                break;
            }
        }
        if (dupErr) ++nDup;
        if (orderErr) ++nOrder;
    }
    std::string s;
    if (nBaffle) s += "    Number of identical duplicate faces (baffle faces): " + std::to_string(nBaffle) + "\n";
    if (nDup)
        s += "  <<Number of duplicate (not baffle) faces found: " + std::to_string(nDup) +
             ". This might indicate a problem.\n";
    if (nOrder)
        s += "  <<Number of faces with non-consecutive shared points: " + std::to_string(nOrder) +
             ". This might indicate a problem.\n";
    return s;
}

}  // namespace vela::utilities

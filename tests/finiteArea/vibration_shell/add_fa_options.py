#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# add_fa_options.py <case> <filter 0|1> <timeStart>: system/faOptions with an
# externalFileSource reading the ensight series of make_ensight.py.
import sys
d, filt, start = sys.argv[1], sys.argv[2] == '1', sys.argv[3]
H = open(d + '/system/controlDict').read().split('application')[0].replace('controlDict', 'faOptions')
f = "filterRadius 0.02;\n    filterSweeps 3;" if filt else ""
open(d + '/system/faOptions', 'w').write(H + """pressure
{
    type            externalFileSource;
    fieldName       ws_vibrationShell;
    tableName       p;
    active          true;
    timeStart       %s;
    duration        1e-05;
    region          vibrationShell;
    selectionMode   all;
    sampleFormat    ensight;
    sampleFile      "<constant>/sampled/window/windowPatch.case";
    %s
}
""" % (start, f))

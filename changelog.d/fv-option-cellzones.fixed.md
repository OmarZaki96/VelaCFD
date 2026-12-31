- fvOptions in OpenFOAM v2412 and later cases now read a `cellZones` list in
  their cell selection, as OpenFOAM does: it wins over `cellZone`, and several
  zones select the union of their cells. Before, Vela used `cellZone` only and
  applied the source to other cells without a warning. Zone name patterns are
  refused.

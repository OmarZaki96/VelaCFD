- Clouds in OpenFOAM v2412 and later cases now read three settings that were
  ignored before (an "unread keyword" notice only): `UrMax` of
  `standardWallInteraction` and `localInteraction` (a parcel rebounding on a
  moving wall slower than it is removed), `cumulative` of the `general` size
  distribution, and `RanzMarshall`'s `a`, `b`, `m`, `n` (Nu = a + b Re^m Pr^n;
  the coal tutorial's parcel temperatures were 7% off with other values).

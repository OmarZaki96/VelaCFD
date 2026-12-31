- The `pressure` function object now reads OpenFOAM v2412's `hydrostaticMode`
  (`none`, `add`, `subtract`, with `g` and `hRef` from the dictionary or from
  `constant/g` and `constant/hRef`) and the older `calcTotal`/`calcCoeff`
  switches. Before, they were ignored with an "unread keyword" notice, and the
  result had no hydrostatic part and the wrong name.

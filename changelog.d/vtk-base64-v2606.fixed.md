- VTK XML binary files of OpenFOAM v2606 cases break the line after a
  base64 block only when the block ends with padding, as v2606 writes them
  (v1912 and v2412: always).

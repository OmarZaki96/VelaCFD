#!/usr/bin/env bash
# render.sh "<cases>": frames -> showcase/clips/<case>.{mp4,jpg}
set -uo pipefail
root=$PWD; cd showcase; tar --zstd -xf ../cases.tzst; mkdir -p geo clips; (cd geo; PYTHONPATH=.. python3 ../jet.py >/dev/null; PYTHONPATH=.. python3 ../car.py >/dev/null)
for c in $1; do
  [ -f ../out-$c.tar ] || continue; tar -xf ../out-$c.tar -C cases; out=/tmp/fr/$c; mkdir -p $out; ls cases/$c/frames | wc -l
  for i in 0 1 2 3; do case $c in
    jet|car) python3 render3d.py $c cases/$c $out --part $i/4 --base ${BASE:-.08} > /tmp/r$c$i.log 2>&1 & ;;
    *) DAM_H=${DAM_H:-.01} python3 render2d.py $c $out all $i/4 > /tmp/r$c$i.log 2>&1 & ;; esac; done; wait; grep -h -A3 Traceback /tmp/r$c*.log | head; tail -n 2 /tmp/r${c}0.log
  vf=null; case $c in step) vf=crop=1920:640:0:220 ;; esac
  ffmpeg -y -loglevel error -framerate 30 -pattern_type glob -i "$out/*.png" -vf $vf -c:v libx264 -crf 21 -preset slow -pix_fmt yuv420p -movflags +faststart clips/$c.mp4
  cp cases/$c/log.vela clips/$c.log; ls -la clips/$c.mp4
  n=$(ls $out | wc -l); for f in $((n/3)) $((n*2/3)) $((n-1)); do ffmpeg -y -loglevel error -i "$(ls $out/*.png | sed -n $((f+1))p)" -vf $vf -q:v 3 clips/$c-$f.jpg; done
done

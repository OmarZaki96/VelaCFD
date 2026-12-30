#!/usr/bin/env bash
# Runs on the free GitHub build runner. Generates the VelaCFD-vs-brae comparison
# cases from OpenFOAM v1912 tutorials with OpenFOAM's blockMesh (binary mesh), so
# the paid GPU pod only runs the solvers. Both codes get identical case files.
#
# Usage: prepare.sh <out-dir> [refine factors, default "1 3 9 20"] [--transient "3 9"]
# Writes <out-dir>/<case>/ and <out-dir>/cases.txt ("<case> <kind>" per line,
# kind = steady | transient). Steady: 100 fixed SIMPLE iterations; transient:
# 40 PIMPLE steps. No writes (writeInterval > endTime), no function objects,
# no residualControl.
#   pitzDaily{Laminar,KEps}_r<N>   simpleFoam pitzDaily, laminar (nu 1e-3) or the
#                                  tutorial's kEpsilon, every block refined N x N
#   pitzDailyPimple_r<N>           pimpleFoam RAS pitzDaily tutorial, 40 steps
set -eo pipefail
OUT=${1:?usage: prepare.sh <out-dir> [factors] [--transient factors]}
FACTORS=${2-"1 3 9 20"}   # an empty argument means no pitzDaily steady cases
TRANSIENT=""; [ "${3:-}" = --transient ] && TRANSIENT=${4:-"3 9"}
mkdir -p "$OUT"; OUT=$(cd "$OUT" && pwd)

# shellcheck disable=SC1091
source /usr/share/openfoam/etc/bashrc >/dev/null 2>&1 || true
command -v blockMesh >/dev/null || { echo "OpenFOAM is not available (blockMesh not found)"; exit 1; }
TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
  if [ -n "$d" ] && [ -f "$d/incompressible/simpleFoam/pitzDaily/system/controlDict" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found"; exit 1; }
fd() { foamDictionary "$@" >/dev/null; }

common() {  # case dir, endTime
  local c=$1
  chmod -R u+w "$c"
  foamDictionary -entry functions -remove "$c/system/controlDict" >/dev/null 2>&1 || true
  fd -entry endTime -set "$2" "$c/system/controlDict"
  fd -entry writeControl -set timeStep "$c/system/controlDict"
  fd -entry writeInterval -set 100000 "$c/system/controlDict"
  fd -entry writeFormat -set binary "$c/system/controlDict"
  fd -entry writeCompression -set off "$c/system/controlDict" || true
  foamDictionary -entry SIMPLE/residualControl -remove "$c/system/fvSolution" >/dev/null 2>&1 || true
  foamDictionary -entry PIMPLE/residualControl -remove "$c/system/fvSolution" >/dev/null 2>&1 || true
}
refine() {  # case dir, factor: refine every block N x N in-plane (2D case: one cell in z)
  [ "$2" = 1 ] || perl -pi -e "s/\\((\\d+) (\\d+) 1\\)/\"(\".(\$1*$2).\" \".(\$2*$2).\" 1)\"/ge" "$1/system/blockMeshDict"
}
mesh() {  # case dir
  (cd "$1" && blockMesh > log.blockMesh 2>&1) || { tail "$1/log.blockMesh"; exit 1; }
  echo "$(basename "$1"): $(grep -m1 -oE 'nCells: [0-9]+' "$1/log.blockMesh")"
}
allrunPre() {  # case dir, LD_PRELOAD shim: the tutorial's Allrun.pre (else Allrun without its
               # solver) with stand-in RunFunctions; Debian's OpenFOAM ships no bin/tools.
  local c=$1 rf=/tmp/RunFunctions.stand-in script=Allrun.pre
  cat > "$rf" <<'RF'
runApplication() {
  local suffix="" a
  while [ "${1#-}" != "$1" ]; do case $1 in -s) suffix=.$2; shift 2 ;; *) shift ;; esac; done
  a=$1; shift
  echo "  $a $*"
  LD_PRELOAD="$PRE_SHIM" "$a" "$@" > "log.$(basename "$a")$suffix" 2>&1 || { tail -5 "log.$(basename "$a")$suffix"; exit 1; }
}
runParallel() { runApplication "$@"; }
restore0Dir() { rm -rf 0; cp -r 0.orig 0; }
getApplication() { sed -n 's/^ *application *\([A-Za-z0-9_]*\);.*/\1/p' system/controlDict; }
paraFoam() { :; }
RF
  [ -f "$c/$script" ] || script=Allrun
  # (the solver line of an Allrun is dropped; the vela CLI runs the case)
  sed -E '/runApplication +\$\(getApplication\)/d;/^\.\/Allrun\.pre/d' "$c/$script" |
    sed -E "s#^\. .*/bin/tools/RunFunctions.*#. $rf#" > "$c/.prep.sh"
  (cd "$c" && PRE_SHIM=$2 bash ./.prep.sh > log.prep 2>&1) ||
    { echo "Allrun replay failed for $(basename "$c")"; tail -15 "$c/log.prep"; return 1; }
  grep -h -m1 -oE 'nCells: [0-9]+' "$c"/log.blockMesh* 2>/dev/null | head -1 | sed "s/^/$(basename "$c"): /"
}

: > "$OUT/cases.txt.tmp"
for f in $FACTORS; do
  c="$OUT/pitzDailyLaminar_r$f"
  cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$c"; common "$c" 100
  fd -entry simulationType -set laminar "$c/constant/turbulenceProperties"
  fd -entry nu -set 1e-3 "$c/constant/transportProperties"
  rm -f "$c"/0/{k,epsilon,omega,nut,nuTilda,f,v2}
  refine "$c" "$f"; mesh "$c"; echo "pitzDailyLaminar_r$f steady" >> "$OUT/cases.txt.tmp"

  c="$OUT/pitzDailyKEps_r$f"
  cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$c"; common "$c" 100
  fd -entry RAS/RASModel -set kEpsilon "$c/constant/turbulenceProperties"
  rm -f "$c"/0/{omega,nuTilda,f,v2}
  refine "$c" "$f"; mesh "$c"; echo "pitzDailyKEps_r$f steady" >> "$OUT/cases.txt.tmp"
done
for f in $TRANSIENT; do
  src="$TUT/incompressible/pimpleFoam/RAS/pitzDaily"
  [ -d "$src" ] || { echo "no pimpleFoam pitzDaily tutorial; transient cases skipped"; break; }
  c="$OUT/pitzDailyPimple_r$f"
  cp -r "$src" "$c"; chmod -R u+w "$c"
  dt=$(foamDictionary -entry deltaT -value "$c/system/controlDict")
  # Fixed deltaT (every code takes the same steps): the tutorial's 1e-4 only works
  # with its adjustTimeStep (maxCo 5); held fixed, the impulsive start reaches a
  # Courant number of 14 in step 2 and blows up (OpenFOAM v1912 at r9: 470 by
  # step 4). A tenth of it keeps max Co near 1.5-2. Refining N x N shrinks cells
  # N times, so deltaT shrinks N times too.
  ndt=$(awk -v d="$dt" -v n="$f" 'BEGIN{printf "%.6g", d/(10*n)}')
  fd -entry deltaT -set "$ndt" "$c/system/controlDict"
  fd -entry adjustTimeStep -set no "$c/system/controlDict" || true
  common "$c" "$(awk -v d="$ndt" 'BEGIN{printf "%.6g", 40*d}')"
  refine "$c" "$f"; mesh "$c"; echo "pitzDailyPimple_r$f transient" >> "$OUT/cases.txt.tmp"
done
# MORE_CASES (env): "kind:N ..." extra cases, N = refinement factor.
#   pimpleCo:N    pimpleFoam RAS pitzDaily with the tutorial's adjustTimeStep (maxCo 5),
#                 deltaT / N, stopped after 40 steps (cases.txt column 3)
#   squareBend:N  rhoSimpleFoam squareBend (kEpsilon), every block refined N x N x N, 100 iterations
#   damBreak:N    interFoam laminar damBreak, refined N x N, fixed deltaT 0.001/N, 40 steps
hexRefine() {  # case dir, factor, 2 or 3 (refined directions): "hex (...) [zone] (a b c)"
  [ "$2" = 1 ] || perl -0pi -e "s/(hex\s*\([^)]*\)\s*(?:\w+\s*)?)\(\s*(\d+)\s+(\d+)\s+(\d+)\s*\)/\$1.'('.(\$2*$2).' '.(\$3*$2).' '.(\$4*($3==3?$2:1)).')'/ge" "$1/system/blockMeshDict"
}
SHIM=""
for spec in ${MORE_CASES:-}; do
  k=${spec%%:*}; f=${spec#*:}
  case $k in
    pimpleCo)  # pimpleCo:N@T runs to endTime T instead of stopping after 40 steps (clean exit, e.g. for VELA_PROFILE)
      et_set=""; case $f in *@*) et_set=${f#*@}; f=${f%@*} ;; esac
      c="$OUT/pitzDailyPimpleCo_r$f"
      cp -r "$TUT/incompressible/pimpleFoam/RAS/pitzDaily" "$c"; chmod -R u+w "$c"
      dt=$(foamDictionary -entry deltaT -value "$c/system/controlDict")
      et=$(foamDictionary -entry endTime -value "$c/system/controlDict")
      fd -entry deltaT -set "$(awk -v d="$dt" -v n="$f" 'BEGIN{printf "%.6g", d/n}')" "$c/system/controlDict"
      fd -entry adjustTimeStep -set yes "$c/system/controlDict" 2>/dev/null || fd -entry adjustTimeStep -add yes "$c/system/controlDict"
      fd -entry maxCo -set 5 "$c/system/controlDict" 2>/dev/null || fd -entry maxCo -add 5 "$c/system/controlDict"
      common "$c" "${et_set:-$et}"
      refine "$c" "$f"; mesh "$c"
      if [ -n "$et_set" ]; then echo "pitzDailyPimpleCo_r$f transient" >> "$OUT/cases.txt.tmp"
      else echo "pitzDailyPimpleCo_r$f transient 40" >> "$OUT/cases.txt.tmp"; fi ;;
    squareBend|squareBendFV)  # FV: fixed inlet velocity (20 0 0) instead of the tutorial's massFlowRate
      c="$OUT/${k}_r$f"
      cp -r "$TUT/compressible/rhoSimpleFoam/squareBend" "$c"; common "$c" 100
      [ "$k" = squareBend ] || fd -entry boundaryField/inlet -set "{ type fixedValue; value uniform (20 0 0); }" "$c/0/U"
      hexRefine "$c" "$f" 3; mesh "$c"; echo "${k}_r$f rhosimple" >> "$OUT/cases.txt.tmp" ;;
    damBreak)
      c="$OUT/damBreak_r$f"
      cp -r "$TUT/multiphase/interFoam/laminar/damBreak/damBreak" "$c"; chmod -R u+w "$c"
      sed -i '/#sinclude/d' "$c/system/controlDict"
      ndt=$(awk -v n="$f" 'BEGIN{printf "%.6g", 0.001/n}')
      fd -entry deltaT -set "$ndt" "$c/system/controlDict"
      fd -entry adjustTimeStep -set no "$c/system/controlDict"
      common "$c" "$(awk -v d="$ndt" 'BEGIN{printf "%.6g", 40*d}')"
      fd -entry writeControl -set timeStep "$c/system/controlDict"
      hexRefine "$c" "$f" 2; mesh "$c"
      if [ -z "$SHIM" ]; then  # Ubuntu's v1912 aborts in dictionary::digest(); stub it out.
        printf '%s\n' '#include <string.h>' \
          'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' > /tmp/digest.c
        cc -shared -fPIC -O2 -o /tmp/libdigest.so /tmp/digest.c && SHIM=/tmp/libdigest.so
      fi
      rm -f "$c/0/alpha.water"; cp "$c/0/alpha.water.orig" "$c/0/alpha.water"
      (cd "$c" && LD_PRELOAD="$SHIM" setFields > log.setFields 2>&1) || { tail "$c/log.setFields"; exit 1; }
      echo "damBreak_r$f inter" >> "$OUT/cases.txt.tmp" ;;
    cht)  # cht:N  chtMultiRegionFoam multiRegionHeater (two fluids, three solids), blockMesh
          # counts x N in every direction (N=7: ~1M cells), fixed deltaT 1e-3, 40 steps, vela CLI.
      name=multiRegionHeater_r$f; c="$OUT/$name"
      cp -r "$TUT/heatTransfer/chtMultiRegionFoam/multiRegionHeater" "$c"; chmod -R u+w "$c"
      rm -rf "$c"/log.* "$c/0"
      hexRefine "$c" "$f" 3
      (cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 && cp -r 0.orig 0 &&
        splitMeshRegions -cellZones -overwrite > log.splitMeshRegions 2>&1 &&
        for r in heater leftSolid rightSolid; do rm -f 0/$r/{nut,alphat,epsilon,k,U,p_rgh}; done &&
        for r in bottomWater topAir heater leftSolid rightSolid; do
          changeDictionary -region $r > log.changeDictionary.$r 2>&1 || exit 1
        done) || { tail -5 "$c"/log.*; exit 1; }
      echo "$name: $(grep -m1 -oE 'nCells: [0-9]+' "$c/log.blockMesh")"
      st=$(foamDictionary -entry startTime -value "$c/system/controlDict")
      fd -entry deltaT -set 0.001 "$c/system/controlDict"
      fd -entry adjustTimeStep -set no "$c/system/controlDict"
      common "$c" "$(awk -v s="$st" 'BEGIN{printf "%.10g", s+40*0.001}')"
      echo "$name cli 42" >> "$OUT/cases.txt.tmp" ;;
    tut)  # tut:<name>=<tutorial path>@<steps>: any v1912 tutorial run by the `vela` CLI (VelaCFD only),
          # fixed deltaT (the tutorial's initial one), <steps> steps from the start time, clean exit.
          # Options after the steps, comma-separated: dt=<deltaT> sets deltaT; of=<app> also times
          # OpenFOAM v1912 <app> on one core of the build runner (log tail in this job's log);
          # mech=dlr36|h2 swaps a reactingFoam GRI case's mechanism for DLR_A_LTS's 36-species
          # reduced GRI or chemFoam h2's 10-species hydrogen one (CHEMKIN; the CH4 field becomes H2).
          # ref=<N> refines every 2-D block N x N in-plane and divides deltaT by N; keep writes the
          # final fields (ascii, 17 digits), which run.sh copies to results/fields/ with the
          # case's input, so a CPU run can be compared with the GPU one. pre runs the tutorial's
          # Allrun.pre (or its Allrun, solver left out) with stand-in RunFunctions in place of
          # blockMesh/topoSet/setFields, for cases meshed with subsetMesh, regions or baffles.
          # snappy meshes with OpenFOAM's blockMesh, surfaceFeatureExtract and snappyHexMesh
          # (serial, -overwrite; 0/ is copied again from 0.orig); geom=<file> copies
          # resources/geometry/<file> into constant/triSurface first; bg=<N> multiplies the
          # background block counts by N in all three directions (motorBike: bg=2 ~ 1.8M cells).
      name=${f%%=*}; rest=${f#*=}; rel=${rest%@*}; n=${rest##*@}; [ "$n" != "$rest" ] || n=30
      setdt=""; ofapp=""; mech=""; tref=1; keep=""; pre=""; snap=""; geom=""; bg=1; IFS=, read -ra topts <<< "$n"; n=${topts[0]}
      for o in "${topts[@]:1}"; do
        case $o in dt=*) setdt=${o#dt=} ;; of=*) ofapp=${o#of=} ;; mech=*) mech=${o#mech=} ;; ref=*) tref=${o#ref=} ;; keep) keep=1 ;; pre) pre=1 ;;
          snappy) snap=1 ;; geom=*) geom=${o#geom=} ;; bg=*) bg=${o#bg=} ;; esac
      done
      c="$OUT/$name"
      [ -d "$TUT/$rel" ] || { echo "WARNING: no tutorial $rel; $name skipped"; continue; }
      cp -r "$TUT/$rel" "$c"; chmod -R u+w "$c"
      sed -i '/#sinclude/d;/#include.*FOAM_CASE/d' "$c/system/controlDict"
      [ -d "$c/0" ] || { [ -d "$c/0.orig" ] && cp -r "$c/0.orig" "$c/0"; }
      for o in "$c"/0/*.orig; do [ -e "$o" ] && [ ! -e "${o%.orig}" ] && cp "$o" "${o%.orig}"; done
      case $mech in
        "") ;;
        dlr36) cp "$TUT/combustion/reactingFoam/RAS/DLR_A_LTS/constant/"{reactionsGRI,thermo.compressibleGasGRI} "$c/constant/" ;;
        h2)
          cp -r "$TUT/combustion/chemFoam/h2/chemkin" "$c/"
          # (perl: the image has no python3)
          perl -0777 -pi -e 's/chemistryReader\s+\w+;/chemistryReader chemkinReader;\nCHEMKINFile "<case>\/chemkin\/chem.inp";\nCHEMKINThermoFile "<case>\/chemkin\/therm.dat";\nCHEMKINTransportFile "<case>\/chemkin\/transportProperties";/; s/\n\s*foamChemistry\w*\s+[^;]*;//g' "$c/constant/thermophysicalProperties"
          mv "$c/0/CH4" "$c/0/H2"; sed -i 's/object *CH4;/object H2;/' "$c/0/H2" ;;
        *) echo "unknown mech=$mech"; exit 1 ;;
      esac
      st=$(foamDictionary -entry startTime -value "$c/system/controlDict")
      [ -z "$setdt" ] || fd -entry deltaT -set "$setdt" "$c/system/controlDict"
      dt=$(foamDictionary -entry deltaT -value "$c/system/controlDict")
      if [ "$tref" != 1 ]; then  # a field written for the coarse mesh is reset from its .orig
        for o in "$c"/0/*.orig; do [ -e "$o" ] && cp -f "$o" "${o%.orig}"; done
        # (setFields sets those fields again; without a .orig, start from uniform 0)
        perl -0pi -e 's/internalField\s+nonuniform\s+List<scalar>\s*\d+\s*\(.*?\)\s*;/internalField   uniform 0;/s' "$c"/0/*
        hexRefine "$c" "$tref" 2
        dt=$(awk -v d="$dt" -v r="$tref" 'BEGIN{printf "%.10g", d/r}')
        fd -entry deltaT -set "$dt" "$c/system/controlDict"
      fi
      fd -entry adjustTimeStep -set no "$c/system/controlDict" 2>/dev/null || true
      common "$c" "$(awk -v s="$st" -v d="$dt" -v n="$n" 'BEGIN{printf "%.10g", s+n*d}')"
      if [ -z "$SHIM" ]; then  # Ubuntu's v1912 aborts in dictionary::digest(); stub it out.
        printf '%s\n' '#include <string.h>' \
          'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' > /tmp/digest.c
        cc -shared -fPIC -O2 -o /tmp/libdigest.so /tmp/digest.c && SHIM=/tmp/libdigest.so
      fi
      if grep -lq 'lumpedMassWallTemperature' "$c"/0/* 2>/dev/null; then  # not in VelaCFD yet
        echo "NOTE: $name: lumpedMassWallTemperature -> fixedValue"
        perl -pi -e 's/type\s+lumpedMassWallTemperature;/type fixedValue;/' "$c"/0/*
      fi
      if [ -n "$keep" ]; then
        fd -entry writeInterval -set "$n" "$c/system/controlDict"
        fd -entry writeFormat -set ascii "$c/system/controlDict"
        fd -entry writePrecision -set 17 "$c/system/controlDict"
        touch "$c/.keep"
      fi
      if [ -n "$geom" ]; then
        mkdir -p "$c/constant/triSurface"; cp "$TUT/resources/geometry/$geom" "$c/constant/triSurface/"
      fi
      if [ -n "$snap" ]; then
        hexRefine "$c" "$bg" 3
        (cd "$c" && blockMesh > log.blockMesh 2>&1) || { tail "$c/log.blockMesh"; exit 1; }
        if [ -f "$c/system/surfaceFeatureExtractDict" ]; then
          (cd "$c" && LD_PRELOAD="$SHIM" surfaceFeatureExtract > log.surfaceFeatureExtract 2>&1) || { tail "$c/log.surfaceFeatureExtract"; exit 1; }
        fi
        (cd "$c" && LD_PRELOAD="$SHIM" timeout 5400 snappyHexMesh -overwrite > log.snappyHexMesh 2>&1) || { tail "$c/log.snappyHexMesh"; exit 1; }
        if [ -d "$c/0.orig" ]; then rm -rf "$c/0"; mkdir "$c/0"; cp -r "$c/0.orig/." "$c/0/"; fi
        echo "$name: $(grep -E 'mesh : cells:' "$c/log.snappyHexMesh" | tail -1) ($(grep -m1 -oE 'Finished meshing in = [0-9.]+ s' "$c/log.snappyHexMesh"))"
      elif [ -n "$pre" ]; then
        allrunPre "$c" "$SHIM" || exit 1
      else
        mesh "$c"
        for u in topoSet setFields; do
          [ -f "$c/system/${u}Dict" ] || continue
          (cd "$c" && LD_PRELOAD="$SHIM" $u > log.$u 2>&1) || { echo "WARNING: $u failed for $name"; tail -5 "$c/log.$u"; }
        done
      fi
      if [ -n "$ofapp" ]; then
        echo "== OpenFOAM v1912 $ofapp (CPU, 1 core of the build runner) on $name"
        rm -rf "/tmp/of-$name"; cp -r "$c" "/tmp/of-$name"
        (cd "/tmp/of-$name" && LD_PRELOAD="$SHIM" timeout 1500 "$ofapp" > "log.$ofapp" 2>&1) || echo "$ofapp exit $?"
        grep -E '^ExecutionTime' "/tmp/of-$name/log.$ofapp" | awk '{print NR, $3}' | tr '\n' ' '; echo
        tail -15 "/tmp/of-$name/log.$ofapp"
      fi
      echo "$name cli $((n + 2))" >> "$OUT/cases.txt.tmp" ;;
    mixerAMI)  # mixerAMI:N  pimpleFoam laminar mixerVesselAMI2D, m4 counts x N (N=6: 110,592 cells),
               # deltaT 1e-4, 20 steps, run by the vela CLI; OpenFOAM pimpleFoam (CPU) timed here too.
      name=mixerVesselAMI2D_r$f; c="$OUT/$name"
      cp -r "$TUT/incompressible/pimpleFoam/laminar/mixerVesselAMI2D" "$c"; chmod -R u+w "$c"
      command -v m4 >/dev/null || apt-get install -y -qq --no-install-recommends m4 >/dev/null
      m=$c/system/blockMeshDict.m4
      perl -pi -e "s/define\((Nr|Ni|NR|Na),\s*\d+\)/'define('.\$1.', '.({Nr=>12,Ni=>4,NR=>12,Na=>12}->{\$1}*$f).')'/ge" "$m"
      grep -E 'define\((Nr|Ni|NR|Na),' "$m"
      [ -d "$c/0" ] || cp -r "$c/0.orig" "$c/0"
      if [ -z "$SHIM" ]; then
        printf '%s\n' '#include <string.h>' \
          'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' > /tmp/digest.c
        cc -shared -fPIC -O2 -o /tmp/libdigest.so /tmp/digest.c && SHIM=/tmp/libdigest.so
      fi
      (cd "$c" && m4 system/blockMeshDict.m4 > system/blockMeshDict && blockMesh > log.blockMesh 2>&1 &&
        { [ ! -f system/topoSetDict ] || LD_PRELOAD="$SHIM" topoSet > log.topoSet 2>&1; } &&
        { [ ! -f system/topoSetDict ] || setsToZones -noFlipMap > log.setsToZones 2>&1; }) ||
        { tail -5 "$c"/log.*; exit 1; }
      echo "$name: $(grep -m1 -oE 'nCells: [0-9]+' "$c/log.blockMesh")"
      fd -entry deltaT -set 1e-4 "$c/system/controlDict"
      fd -entry adjustTimeStep -set no "$c/system/controlDict" 2>/dev/null || true
      common "$c" 2e-3
      fd -entry startTime -set 0 "$c/system/controlDict"
      echo "== OpenFOAM v1912 pimpleFoam (CPU, 1 core of the build runner) on $name"
      cp -r "$c" /tmp/of-$name
      (cd /tmp/of-$name && LD_PRELOAD="$SHIM" timeout 1500 pimpleFoam > log.pimpleFoam 2>&1) || echo "pimpleFoam exit $?"
      grep -E '^ExecutionTime' /tmp/of-$name/log.pimpleFoam | awk '{print NR, $3}' | tr '\n' ' '; echo
      tail -20 /tmp/of-$name/log.pimpleFoam
      echo "$name cli 22" >> "$OUT/cases.txt.tmp" ;;
    deformBox)  # deformBox:N  pimpleFoam on an N^3 box whose bottom wall oscillates, the mesh moved by
                # displacementLaplacian with inverseDistance diffusivity (ci/gpu/compare/deform_box.sh;
                # N=100: 1M cells), deltaT 1e-3, 20 steps, run by the vela CLI.
      name=deformBox_r$f; c="$OUT/$name"
      bash "$(dirname "$0")/deform_box.sh" "$c" "$f" 20
      mesh "$c"
      echo "$name cli 22" >> "$OUT/cases.txt.tmp" ;;
    of13mixer)  # of13mixer:N  OpenFOAM 13 incompressibleFluid mixerVessel2D: a rotor turning inside
                # non-conformal couples (the mesh is stitched again every step), cell counts x N
                # (N=6: 110,592 cells), deltaT 1e-3/N, 20 steps, run by the vela CLI. Meshed with
                # OpenFOAM 13's own tools (the workflow installs it for any of13* entry).
      name=of13MixerVessel2D_r$f; c="$OUT/$name"; of13=/opt/openfoam13
      [ -f $of13/etc/bashrc ] || { echo "of13mixer: OpenFOAM 13 is not installed"; exit 1; }
      cp -r $of13/tutorials/incompressibleFluid/mixerVessel2D "$c"; chmod -R u+w "$c"
      cp $of13/tutorials/resources/blockMesh/mixerVessel2D "$c/system/blockMeshDict"
      perl -pi -e "s/^(nCellsRootTip|nCellsMid|nCellsBladeBlade)(\\s+)(\\d+);/\$1.\$2.(\$3*$f).';'/e" "$c/system/blockMeshDict"
      grep -E '^nCells' "$c/system/blockMeshDict"
      dt=$(awk -v f="$f" 'BEGIN{printf "%.10g", 1e-3/f}')
      # The mesh's #codeStream: OpenFOAM refuses dynamic code run by root, as in the GPU
      # build container, so there the tools run as an unprivileged user.
      runAs=(env -i HOME="$HOME" PATH=/usr/bin:/bin)
      if [ "$(id -u)" = 0 ]; then
        id vela-of >/dev/null 2>&1 || useradd -m vela-of
        chown -R vela-of "$c"
        runAs=(runuser -u vela-of -- env -i HOME=/home/vela-of PATH=/usr/bin:/bin)
      fi
      (cd "$c" && "${runAs[@]}" bash -c "set --; source $of13/etc/bashrc > /dev/null 2>&1; set -e
        blockMesh > log.blockMesh 2>&1; createBaffles -overwrite > log.createBaffles 2>&1
        splitBaffles -overwrite > log.splitBaffles 2>&1
        createNonConformalCouples -overwrite nonCouple1 nonCouple2 > log.ncc 2>&1
        rm -f system/functions; foamDictionary -entry functions -set '{}' system/controlDict > /dev/null
        foamDictionary -entry deltaT -set $dt system/controlDict > /dev/null
        foamDictionary -entry endTime -set \$(awk -v d=$dt 'BEGIN{printf \"%.10g\", 20*d}') system/controlDict > /dev/null
        foamDictionary -entry writeInterval -set 100000 system/controlDict > /dev/null
        foamDictionary -entry writeControl -set timeStep system/controlDict > /dev/null
        foamDictionary -entry adjustTimeStep -set no system/controlDict > /dev/null
        foamDictionary -entry writeFormat -set binary system/controlDict > /dev/null") ||
        { tail -5 "$c"/log.*; exit 1; }
      [ "$(id -u)" = 0 ] && chown -R 0:0 "$c"
      echo "$name: $(grep -m1 -oE 'nCells: [0-9]+' "$c/log.blockMesh")"
      echo "$name cli 22" >> "$OUT/cases.txt.tmp" ;;
    of13bcl)  # of13bcl:N  OpenFOAM 13 multiphaseEuler bubbleColumnLaminar made 3-D: (6N 40N 4N)
              # cells (N=10: 960,000), walls on all four sides, deltaT 1e-3, 7 steps, run by the
              # vela CLI. Meshed and set with OpenFOAM 13's own tools.
      name=of13BubbleColumnLaminar3D_r$f; c="$OUT/$name"; of13=/opt/openfoam13
      [ -f $of13/etc/bashrc ] || { echo "of13bcl: OpenFOAM 13 is not installed"; exit 1; }
      cp -r $of13/tutorials/multiphaseEuler/bubbleColumnLaminar "$c"; chmod -R u+w "$c"
      perl -pi -e "s/\(25 75 1\)/($(( 6 * f )) $(( 40 * f )) $(( 4 * f )))/" "$c/system/blockMeshDict"
      perl -0pi -e 's/\(2 6 5 1\)/(2 6 5 1)\n            (0 3 2 1)\n            (4 5 6 7)/; s/defaultPatch\s*\{[^}]*\}\n//' "$c/system/blockMeshDict"
      grep -E 'hex' "$c/system/blockMeshDict"
      (cd "$c" && env -i HOME="$HOME" PATH=/usr/bin:/bin bash -c "set --; source $of13/etc/bashrc > /dev/null 2>&1; set -e
        blockMesh > log.blockMesh 2>&1
        cp 0/alpha.air.orig 0/alpha.air; cp 0/alpha.water.orig 0/alpha.water
        setFields > log.setFields 2>&1
        rm -f system/functions; foamDictionary -entry functions -set '{}' system/controlDict > /dev/null
        foamDictionary -entry deltaT -set 1e-3 system/controlDict > /dev/null
        foamDictionary -entry endTime -set 7e-3 system/controlDict > /dev/null
        foamDictionary -entry writeInterval -set 100000 system/controlDict > /dev/null
        foamDictionary -entry writeControl -set timeStep system/controlDict > /dev/null
        foamDictionary -entry writeFormat -set binary system/controlDict > /dev/null") ||
        { tail -5 "$c"/log.*; exit 1; }
      echo "$name: $(grep -m1 -oE 'nCells: [0-9]+' "$c/log.blockMesh")"
      echo "$name cli 9" >> "$OUT/cases.txt.tmp" ;;
    *) echo "unknown MORE_CASES entry $spec"; exit 1 ;;
  esac
done
mv "$OUT/cases.txt.tmp" "$OUT/cases.txt"
echo "Prepared cases:"; cat "$OUT/cases.txt"; du -sh "$OUT"

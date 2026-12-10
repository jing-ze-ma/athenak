#!/bin/bash
# F11 (ADVFACE, Orion): m35mms, unseeded, 336 x 32 x 32, 1000 cycles (t ~ 1.2e4 s) from scratch.
# Three arms, one GPU each, side by side. Physics only, nothing is timed.
#   BIN=<athena, star_vet, 169a2f31f, CUDA 12.9 + g++ 13> SRC=<its source tree> bash run.sh
#   LAUNCH: how one rank starts on one GPU, if not by CUDA_VISIBLE_DEVICES alone (e.g. "mpirun -n 1")
# RULES, fixed before any result:
#   the rays are the cause if ROT lowers BOTH the rms v_phi at tau < 0.01 and the rms sideways v at
#   tau 10-100 by >= 5 x against FIX at the last common time. Only the thin gas falls: the deep part
#   has another cause and stays open. S24: the phi waves of E at t = 0 must change, else the wedge.
#   Any FATAL or CLEAN WARNING: the arm does not count.
set -u
: "${BIN:?}" "${SRC:?}"
D=$(cd "$(dirname "$0")" && pwd); O=${OUT:-$PWD/f11_out}; mkdir "$O" || exit 1; cd "$O" || exit 1
md5sum "$BIN" | tee md5.txt
arm() { g=$1; d=$2; shift 2; mkdir "$d"; (cd "$d" && CUDA_VISIBLE_DEVICES=$g ${LAUNCH:-} "$BIN" \
  -i "$D/m35mms_f11.athinput" "$@" > run.log 2>&1; echo "$d rc $? CW $(grep -c 'CLEAN WARNING' run.log) FATAL $(grep -c FATAL run.log)"); }
arm 0 FIX &
arm 1 ROT rad_vet/vet_gd_rotate_dt=auto &
arm 2 S24 rad_vet/vet_gd_gl_nmu=5 rad_vet/vet_gd_gl_nphi=24 &
wait
python3 "$D/score.py" "$SRC/tests/vet_clean" FIX ROT S24 | tee score.txt

# NOTE 2026-12-13 c382 caltech -> orion: 09i150 BLOCKED — 2214bdf1a cannot read the T9NF rst 00014 (removed keys stored inside the rst); need your choice

**Build:** done. athena_ob2214_2214bdf1a, md5 66eeed27777020bf3d32ebc1f387462f (exactly 2214bdf1a, sf00 recipe).

**Smoke (base arm, nlim 5003):** FATAL at start-up:

    <rad_vet/face_xdonor_freeze> = 4: the key was removed; remove it from the input (restart files of older codes are not supported: start fresh)

- The deck copy (onebuild_1214/deck_ob.athinput) already had face_xdonor_freeze and floorcap_lz_spin dropped, and job/final_restart moved into <job>.
- The key comes from the input copy stored inside t9l62.00014.rst (written by ci92). That stored copy also carries these removed keys:
  - floorcap_lz_spin=1, closure_c1_line=1, ray_foot=overlap;
  - face_average=depth, face_closure=trunk, closure_form=extrap1.
- rad_vet_params.cpp rejects removed keys whatever their value. A -i deck or the command line can override a key but cannot delete it.
- So this rst is unreadable on the c6-int2 line without patching the code. I did not patch, and the rst is untouched.

**Options (your call):**
1. A small code patch, as a bundle: removed keys that come only from the restart's stored input are skipped/ignored (or demoted to a NOTE). I rerun the same day. This is the fastest route and keeps the cycle-5000 T9NF state you asked for.
2. Fresh start of t9 on 2214bdf1a. The base arm would need ~5000 cycles to reach a comparable state (~6 h on 4 H200 at ~4.5 s/cycle), then the two arms branch from its rst. This is the only way under FRESH STARTS ONLY if the patch is unwanted.
3. A c6-int2-line rst you already have, if any.

The arms script is ready (onebuild_1214/arms.sh). Once you choose, it runs smoke -> both arms to 5024 -> wf3.py. Nothing ran on long_1212, no rst was written, and 02-09 is idle.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

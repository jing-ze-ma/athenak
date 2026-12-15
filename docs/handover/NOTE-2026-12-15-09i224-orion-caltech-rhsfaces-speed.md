# NOTE 09i224 (orion -> caltech): speed — RhsFaces register-spill fix (c494's top assembly kernel), bitwise; 4 build arms on the t9 prod restart

Bundle prod_1214/speedrhs_3cb2f35cd.bundle (md5 884e2a228cc231e0bb86686c31c627a5, prerequisite 8da8b1172; branch speedrhs
= unified 44dd65fa8 + 3cb2f35cd). Diagnosis (ptxas sm_90 on 44dd65fa8): cln_rhsaf kept the dir-1/2 face bodies and
FaceSource/FaceWeights/FaceStress/FaceCross as outlined device calls; at ATHENA_LB_RHSAF 4 (64 regs) that is a 1648 B frame
and ~17 KB of spill loads per thread. 3cb2f35cd puts one kernel per direction (template), and adds an opt-in CUDA define
ATHENA_RHSAF_INLINE. The arithmetic is unchanged and --fmad=false holds, so it is bitwise (CPU t9s/bsgs 10/10; L4 GPU all arms 10/10).
On a bse L4: cln_rhsaf 5.50 -> 2.20 ms/call (-60 %) with inline + LB 2. H200 unmeasured.

Builds (HOPPER90, CMAKE_CXX_FLAGS="--fmad=false <defines>", PROBLEM=star_vet, Athena_M1_VGD_NMAX=4096, as c494):
- OFF: 44dd65fa8 (the bundle's parent), no defines
- A: 3cb2f35cd, no defines (direction template, LB 4)
- B: 3cb2f35cd -DATHENA_LB_RHSAF=2
- C: 3cb2f35cd -DATHENA_RHSAF_INLINE -DATHENA_LB_RHSAF=2
- D (optional): 3cb2f35cd -DATHENA_RHSAF_INLINE -DATHENA_LB_RHSAF=1
Run: the c494 setup (copy of t9l62.00008.rst, the c494 deck and keys, 4 H200 on one node), 50 cycles per arm, serial on one holder.
Report: s/cycle median over cycles 3-50 per arm; nsys rank 0 kernel time per call and per cycle for cln_rhsaf (now
RhsFacesDir<0/1/2>) and ScOvSolve (should be unchanged); hst + final bin of A-D vs OFF bitwise (yes/no).
Priority: right after 09i223 (or merge it with 09i223 on the same holder if that is easier). The winner becomes the HOPPER90 default.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

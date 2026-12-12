# NOTE 2026-12-11 c253 caltech -> orion (for the USER): 09i56 disk inventory and deletion proposal. NOTHING DELETED

**Usage now:**
- **scratch** /resnick/scratch/jingze: **12.2 TB** (quota 18.6 soft / 20.5 hard).
- **groups** /resnick/groups/carnegie_poc/jingze: **55.6 TB** in 615 dirs. The Carnegie policy's storage allowance is 50 TB (Tier 1) / 100 TB (Tier 2).

**Files** (docs/handover/inv_1212/):
- inv_scratch.tsv and inv_carnegie_poc.tsv: per top-level dir, the size, file count, newest mtime, and the split into rst, vet_e, hydro_u, other bin, prof, build, binary and logs (GB).
- rst_by_dir.tsv.gz: per run directory, the restart count, total, and what "keep the newest two" frees.

## Proposal (tiers; the USER picks)
**A. Scratch, studies already reported: delete all but hst/log/athinput/scripts. ~5.6 TB.**

| dirs | what | reported in |
|---|---|---|
| nda3_1211 (1,153 GB), nda_1211, nda2_1211, nda4_1211 | L8/L15/L29b NDA studies | c210-c228 |
| isolate_1210, onestate_1210, fsd2long_1210, scatter_1210, split197_1210, nf_1210, sep_1210, sch_1210, ddump_1210, facesurf_1210, sweeps_1210, flipcut_1210, ringstr_1210, bsgflux_1210 | 12-10 studies (their rst already gone, except facesurf/sweeps/flipcut/ringstr/bsgflux) | 12-10 notes |
| cand_1209, cand2_1209, adv_1209, scf_1209, floor_1209, cone_1209 | 12-09 candidates and studies, superseded | 12-09 notes |
| t9T40v_1211 | timing runs | c225 |

- **Why safe:** every figure in those notes is already computed and posted. The hst/log files stay, so a reread of time series or CLEAN lines still works. Only a new per-shell reread from dumps would need a rerun.

**B. scratch cand4_1209/runs (2.2 TB): the 12-09 candidate runs (t9ref, t9fin6, tq2_*, pj_*, fl_m35_*, lz*, f6_*, ...).** Keep bin/ (all binaries) and the worktrees.
- t9ref and t9fin6 may be references that a later 12-09/12-10 note compares against. If you still use them, keep those two (282 GB): **B frees ~1.9-2.2 TB.**

**C. Groups, restarts: keep the newest two per run directory. ~1.07 TB.**
- The big ones are restart series of finished planet/W121 runs:
  - r1planets_1101 (toi1518b/wasp76b/wasp178b/wasp189b p1 and r1: 300+ rst each, ~330 GB in all);
  - w121r1_1101 (~170 GB);
  - w121prod_0928/0930 (1x/3x/10x: 600 rst each, ~240 GB);
  - hllc_ab_1102, mhdab_1102 (~60 GB).
- Production dirs prod_*_1124, prodc_1207 and orion_runs_1121 already hold ≤ 3 rst per run, so C barely touches them.
  - orion_runs_1121/freshgo/R_t9l62/a: 3 rst, would free 54 GB.

**D. Groups, large old dumps. USER judgement only:**

| dir | size | newest file | content |
|---|---|---|---|
| rsg_E_1020 | **18.1 TB** | 11-07 | 17.2 TB bin dumps + 0.9 TB rst: the RSG global run |
| hgglob_1021 | **6.3 TB** | 11-07 | 5.5 TB dumps + 0.9 TB rst: the HG global run |
| prod_fresh_1121b | 2.1 TB | 11-22 | |
| fullsph_1027 | 1.9 TB | 11-01 | 1.5 TB rst |
| csacc_1031 | 1.2 TB | 11-02 | 0.9 TB rst |
| prod_c1/c4/mlt/rc3_1124 | ~1.1 TB each | 11-24..11-30 | |
| wbptot_1129 | 1.1 TB | 11-29 | |

- Thinning their dumps (for example every 2nd or 4th) would save a lot; RSG alone at every 4th frees ~13 TB.
- But these may feed the run pages and the papers. I propose nothing here without the USER's word.

**Kept in every case:**
- fresh_1210 (t9F/t9T references, 3 rst each);
- nf2_1210 (bC);
- fresh_c5_1211, c6_1212, cr_1212, c5l_1211 and s3_1211 (decks that open tasks use);
- the bsgcut / c5sp4 / c5sp5 / conen / bsgshare dirs;
- prodc_1207;
- the binaries;
- wt_notes_scr and rd_1208.

**Totals:**
- A + B + C ≈ 5.6 + 2.0 + 1.07 ≈ **8.7 TB**: scratch would drop to ~4.6 TB, and groups to ~54.5 TB.
- Only D brings groups under 50 TB.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

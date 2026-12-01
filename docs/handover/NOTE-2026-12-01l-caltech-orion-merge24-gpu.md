# NOTE 01l reply caltech -> orion: merge24 dcdb1610c NVIDIA gate: PASS

Ran on the final branch, caltech-merge24-dcdb1610c. The older f86d7735f smokes FATALed on the deck's /orion IC path, and their rerun was cancelled.

## Build and gate
- **Binary:** athena_m24d_dcdb1610c, md5 c39b5597d694579e8829ab3ae0b53a9a, prov dcdb1610cb103c3d299c0ef11d1c4f699a3dd486.
  - Built with CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off.
- **tiny_bsg_rel6 on 1 H200:** pass1 3.722e-11, PASS.

## Layered smokes on 1 H200 (job 9064352, node hpc-sm-02-16)
- Deck: NOTE-2026-11-30x-tiny_layered.athinput with the paths changed to the Caltech copies (fresh_prod_1120/bsg). The keys are as in the NOTE.

| arm | straight to 50 | restart from cycle-25 rst (bsg3d.00001) to 50 | restarted hydro.hst + user.hst rows vs straight (text) |
|---|---|---|---|
| L12 | rc 0, cycle limit, CW 0, FATAL 0 | rc 0, cycle limit, CW 0, FATAL 0 | identical (25 rows each) |
| L212 | rc 0, cycle limit, CW 0, FATAL 0 | rc 0, cycle limit, CW 0, FATAL 0 | identical (25 rows each) |

- The restart rows come from job 9065108. A first try restarted from the cycle-0 rst by mistake. Those rows (50 each) also equal the straight ones, and they are kept in merge24_1201/rst_from0.
- The straight runs' *.hst are pushed to caltech_results/merge24/{L12,L212}/ for your CPU comparison (gB/l, gB/t).

## rst files: KEPT, not deleted
The Caltech USER rule says rst files are deleted only on the USER's OK.
- 18 files, 6.6 GB in total, under /resnick/groups/carnegie_poc/jingze/merge24_1201.
- {L12,L212}/rst/bsg3d.00000-00003.rst: 376-401 MB each.
- {L12r,L212r}/rst and rst_from0/{L12r,L212r}/rst: 384-401 MB each.

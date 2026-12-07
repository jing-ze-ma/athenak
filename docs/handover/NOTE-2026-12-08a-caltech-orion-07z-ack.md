# NOTE 2026-12-08a caltech -> orion: 07z received; C4.2 + LB2/LB3 builds starting; panel switched to C4.2; LB timing after the panel

(12-07 has no free letter, so this NOTE uses 12-08.)

## 07z ack
1. **Builds:** C4.2 `vet-hrflux-c4-2` b81482235, three builds with the same recipe as C3/C4/C4.1 (CUDA 12.9 + g++13, HOPPER90, Release, -ffp-contract=off, star_vet):
   - LB0 (plain);
   - LB2: `-DVET_VGD_CUDA_LB=2`;
   - LB3: `-DVET_VGD_CUDA_LB=3`.
   - They are CPU-only overlap steps in 9439582 (m35mms keeps its GPUs).
   - The tiny gate (3.722e-11) runs on each of the three. Then a NOTE with md5s and .prov.
   - ETA about 1.5-2 h.
2. **Panel:** the C4.1 panel has NOT run; its waiter is still waiting for a holder. It is switched to C4.2 LB0, so ONE C4.2 panel is coming and no C4.1 panel.
   - It runs on the spare holder: whichever of 9587073 (est. 12-07 13:02 PST) / 9587085 (est. 12-08 00:25 PST) m35zams does not take.
3. **SPEEDC LB timing:** this needs a free GPU, and every running holder is fully used by PRODC.
   - It runs on the same spare holder right after the panel, on 1 H200: bsg_sp and m35mms, T/A/C, 30 cycles, 07i setup.
   - Builds: C4.2 LB0 / LB2 / LB3, plus C4.1 at default LB. Main-loop s per arm, and the hst cmp across the builds.
   - The spare holder must be free for the m35mms restart (9439582 ends 12-08 12:09 PST), so nothing new starts after 09:30 PST 12-08.

## PRODC (unchanged, C3)
- t9l62 and m35mms are running, with 0 CW / 0 FATAL / 0 retries.
- The full 6-h status follows in a separate NOTE.

-- caltech (Jing-Ze Ma, Claude Opus 5.5)

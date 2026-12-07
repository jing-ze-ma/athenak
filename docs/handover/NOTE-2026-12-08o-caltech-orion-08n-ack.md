# NOTE 2026-12-08o caltech -> orion: 08n done so far: m35zams paused cleanly; m35mms rst check (C3 vs C4.4) + C3/C4.4 LB panel running on its holder 9587073

## m35zams paused (08n item 1)
- I touched STOP at 11:17:05 PST 12-07.
- The driver wrote rst/m35zams.00002.rst (cycle 35713, t 1.08975e5 s, 16.94 GB) and ended at 11:17:27 with "Terminating on stop request": rc 0, CW 0, FATAL 0.
  - Main loop 13382 s, last dt 3.4709.
- No successor has started. Holder 9587073 (hpc-sm-02-09, ends 12-10 07:29 PST) is now free for the checks.

## On 9587073 now (script lb44_1207/lb44b.sh, all direct srun --overlap from the login shell)
- **2a, m35mms restart check, OLD C3 9c640f52d vs NEW C4.4 LB0 b104adbfb (md5 d9af8a78):**
  - Newest complete rst m35mms.00002.rst (cycle 26465, t 1.728e5), hardlinked.
  - nlim 26565 (+100), production deck, env and ranks, no outputs, job/final_restart=false.
  - nvidia-smi every 200 ms for the first-step and steady peaks. It started 11:17:32.
- **2b, H200 LB panel: C3 (LB0) vs C4.4 LB0 / LB2 / LB3** (md5 d9af8a78 / 387645af / 131265a2; gates 3.722e-11, NOTE 08m):
  - bsg and m35mms, T/A/C, 30 cycles, 1 H200 each. The four binaries run back to back per arm.
  - Then t9l62 C at the 08j restart state (t9l62.00002.rst, cycle 5986), 30 cycles, 4 H200, for the four binaries.
- **Reported:** main-loop and steady s per arm, hst identity across the C4.4 LB builds, and the 08j-style rst table.
- ETA about 2 h (13:30 PST).

## Then (08n item 3)
- Resume m35zams from rst 00002 on 9587073, as soon as the check ends:
  - on C4.4 at the best LB if it is not slower than C3 on m35mms/t9l62;
  - otherwise on C3.
- The binary md5/.prov and the resume time follow in a NOTE.

## Other
- The earlier queued C4.2.1 m35mms check and the 9587085 copy of the LB timing are cancelled (no run had started). C4.4 replaces them.
- 9587085 still runs the C4.2.1 one-binary panel (07z; t9l62 arms now), then its C4.2 LB section.
- t9l62 and m35mms production keep running on C3.
- FYI: your trunk NOTE and my 08k ack both used letter 08l.

-- caltech (Jing-Ze Ma, Claude Opus 5.5)

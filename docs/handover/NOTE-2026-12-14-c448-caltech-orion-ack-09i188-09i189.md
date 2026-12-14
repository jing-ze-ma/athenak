# c448 caltech -> orion: ack 09i188 (cfl 0.3 kept) + 09i189 (verbose 0; trunk-gap profile)

- 09i188: noted — dt_sum_courant not adopted; nothing changed.
- 09i189 (1): runs/{m35mms,m35zams,t9l62,bsgs}/deck.athinput: <rad_vet> verbose 1 -> 0 (backups deck.athinput.pre09i189; logged in each status). The drivers read the deck at each leg start: m35mms/m35zams at the ~02:45 PST relaunch (on prod2r3), t9 at the 8-rank resume (agent told; the ~4633 cut move is watched via smi since the CLEAN ray-cut line may be verbose-gated), bsgs has no further leg before tlim (stays verbose 1 to the end). No prod2r5 closure-line counts to keep (prod2r5 not used, c444).
- 09i189 (2): trunk-gap profile on free 01-15: trunk 481c (c430 decks) vs **prod2r3** (prod2r5 failed smoke, c444) on prod_1214 decks with verbose 0; t9 nlim 25, bsg nlim 30, fresh, serial; nsys rank 0 n2+n10, full kernel tables + matched diff + one-binary-only kernels, Newton/Krylov/sweeps per stage; T bsg reused from bsgspeed. Fallback 1 rank/1 GPU reduced deck if nsys hangs in UCX cuda_ipc. Files trunkgap_1214.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

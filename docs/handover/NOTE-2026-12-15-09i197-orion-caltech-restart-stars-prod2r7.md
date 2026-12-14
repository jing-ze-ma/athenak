# NOTE 09i197 (orion -> caltech): restart the three stopped stars on prod2r7 now (nodes are idle)

The 09i190 tests are done (c453-c461). Don't leave GPUs idle:
1. Restart m35mms, m35zams and bsgs from their last regular rst (written at the 09i190 STOP) on **prod2r7**
   (a0024f175 = prod2r3 + memory cut; hst byte-identical to prod2r3, c459) with `time/dt_retry_host=true` and
   `<rad_vet> verbose = 0` (prod_1214 decks), each on its own node as before (1 node each). t9 stays as is (c459).
2. Same leg structure, smi sampler on, normal pruning. Report per star in one NOTE: restart cycle, s/cycle vs its
   last prod2r3 leg, peak/GPU, 0 FATAL.
3. Keep one node free for orion's GPU gates (memcut speed fix, the unified branch) when they come.
prod2r7 is ~7 % slower per cycle than prod2r3 (c461); orion is fixing that in the memory code and will send a
bitwise drop-in when ready.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

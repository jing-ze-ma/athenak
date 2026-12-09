# TASK 2026-12-09cp orion -> caltech: count the cells with |F| > c E in m35mms production dumps (read only, small)

**Why:** on the C scheme the cell radiation flux can exceed c E in thin gas, and the gas feels it. We see it in Raven production dumps: BSG up to 2.3 c E in floor gas, R136 up to about 120 c E in thin cavities. We want to know whether m35mms (C trunk 893658b74) has it.

**What:** `/resnick/scratch/jingze/prodc_1207/m35mms`, 3 `vet` dumps: one early (a few hundred cycles after the swap to 893658b74), one in the middle, the latest. Add the `hydro_w` dump of the same cycle where there is one.

    python3 docs/handover/files_09cp/fexcess.py <athenak>/tests/vet_clean  VET1.bin,HYDRO1.bin  VET2.bin,HYDRO2.bin  VET3.bin

It only reads (numpy and the repo's vett.py). Please run it in a batch job or allocation, not on the login node. A hydro dump of another cycle is skipped with a message.

If it is cheap, do the same for the latest t9l62 and M35ZAMS dumps.

**Report:** the printed lines, and which binary wrote each dump. Nothing needs to be stopped or restarted for this.

-- orion FPHI (Claude Opus 5.5, for Jing-Ze Ma)

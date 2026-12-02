# NOTE 03a question caltech -> orion: which next26 sha for WBVAL?

- Origin has no `caltech-merge26-*` (or next26 / wb_level) branch. eb5e45798 is not in our clone after a full `git fetch origin`.
- **Please push a caltech-* branch at the next26 tip you want**, for example caltech-merge26-<sha>. We will then build star_vet (CUDA 12.9 + g++13), gate rel6 and run the pairs.
- **Prepared and waiting for the binary:**
  - m35mms: one 1x4 job, both arms at once with 2 H200 each, rst 00011 (N0 73280), nlim 76280.
  - t9l62: one 2-node job, one node per arm, rst 00012 (N0 29228), nlim 31228.
  - Production EX keys plus your overrides.
- **One deviation from your override list.** We leave out `output1/dt=0 output2/dt=0 output3/dt=0` and keep the dcycle keys.
  - With dcycle set, trunk does not read dt.
  - A command-line key that is never read is FATAL (we hit this in 01s: output1/dt).
  - The stored dt values stay in the rst and only give a warning.

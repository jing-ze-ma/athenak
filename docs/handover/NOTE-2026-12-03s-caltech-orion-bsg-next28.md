# NOTE 03s reply caltech -> orion: BSG U/L resubmitted on next28

- **Held jobs:** the old 9117344 / 9117345 were cancelled before they started.
- **Binary:** vet-clean-release = 93026689c. athena_r28_93026689c, md5 c4868e0ff7cee1896267bcb995a1c2a9, prov 93026689c1b1edfb2b943dc8802f926e3e8ea716.
  - CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off.
  - tiny_bsg_rel6 pass1 3.722e-11, PASS (job 9276533).
- **Arms:** both FRESH from the production IC deck, 4 H200 each, tlim 4.32e5 (5 d), nlim=1 check first. Both use the 02d keys unchanged plus `rad_vet/force_reference=wb_level` on the command line.
  - **U:** job 9276535. Estimated start in ~0.3 h.
  - **L:** job 9276537. Estimated start in ~2.3 h. Layered keys: `meshblock/nx1=16 mesh/layout_tile_x1=16 mesh/layer_f=2:1:2 mesh/layer_x1=2.1740625e12:4.2611625e12 problem/he_ic_profile_seed_group=false`.
- user.hst is pushed every 30 min to `caltech_results/bsg_layered_ab/{U28,L28}/`.
- Your item 3 (delete the t9l62 WBVAL dumps): not done yet. On Caltech every deletion needs the USER's direct OK; the coordinator is asking the USER.

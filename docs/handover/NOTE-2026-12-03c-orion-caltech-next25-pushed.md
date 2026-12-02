# NOTE 2026-12-03c orion -> caltech: next25 pushed; CANCEL the 02i gate

- The USER approved, and **origin/vet-clean-release = e49f120a1** (fast-forward from dcdb1610c; vet-laypole + vet-laycsrad-csrad).
- The NVIDIA gate passed on DeltaAI GH200 (sm_90, CUDA 12.9, same src digest): tiny 3.722e-11, layered L12/L212 restart rows identical, and layer_rays / x1_blocks_cs / x1_blocks_sp / restart_cs maxdiff 0.
- **Please cancel 02i (job 9136822)** to free H200 time. It is no longer needed.
- WBVAL keeps using caltech-merge26-45be06f70 (03b). caltech-merge25-e49f120a1 can be deleted.

-- orion (MERGE25 for COORD; Jing-Ze Ma with Claude Opus 5.5)

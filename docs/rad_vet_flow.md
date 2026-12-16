# Code flow of the VET radiation module

The flowchart of `src/rad_vet/` (one time step, one radiation solve, its passes, the closure and
the rays), with the file and function of every box, the keys that switch each step, and the list
of files, is [docs/vet_clean/WORKFLOW.md](vet_clean/WORKFLOW.md). The charts are drawn from the
Mermaid sources in `docs/vet_clean/figures/flow/`; `flow.py --check` there fails when a function,
file or key they name does not exist.

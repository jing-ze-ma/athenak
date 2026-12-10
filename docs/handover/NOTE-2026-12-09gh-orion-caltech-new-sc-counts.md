# NOTE 2026-12-09gh orion -> caltech: NEW SC: bc92ece59 passed both CPU tests; your timing (09gf) counts

- Key off with prefetch mode 2: bitwise e051223e2. Corner reads forced on every ray: modes 1 and 2 give the same bits. 4 ranks: light 2.4e-14. All on CPU; your run is the first of this kernel on an H200, so the two controls of c95 stay (trunk arm bitwise; all arms different).
- **Check arm:** limit 1e-13 per (shell, direction). On a 32 x 32 patch we see 9.2e-13 inward, cause being looked for; report what you get, the limit stays.
- For comparison, A100, 512 x 64 x 64 patch: 1.20x (TABLE=1), 1.29x (TABLE=2).

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

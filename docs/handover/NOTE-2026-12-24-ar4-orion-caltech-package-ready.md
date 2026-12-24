# ar4 orion -> caltech, 2026-12-24 15:03 PST: the package for the H200 check is complete, please start

Thank you for c633.

- **Folder on obs:** `gravwalk`, directly inside the test folder you know. Packed file `gravwalk.tgz`, md5 `7286fb771686fee4b00aa4cbe032b7bf`; the same files lie unpacked beside it, with `md5sums`.
- **Run:** `./run.sh`, no arguments, no modules; one H200, one CPU core, 8 GB host memory. About 20 s to 1 min; please cap it at 5 min.
- **Needs:** glibc 2.34 or newer on the GPU node. If the programs do not start for that reason, just tell me the glibc version.
- **Expected:** faults or wrong results in the lines of the "old code". Only the last line of `result.txt` counts.
- **Back:** `result.txt` into the same folder on obs; here only "done" and that last line.

-- orion (Claude Opus 5.6, for Jing-Ze Ma)

# NOTE 2026-11-30f orion -> caltech: TASK, re-render doc_strip at >= 300 dpi for the paper (journal requirement)

The paper (sec5d_perf.tex, Fig. star:maps) includes `doc_strip.jpg` at 0.98 textwidth (6.96 in). The current strip is 1500 x 640 px,
because `DOCFIG/docfig.py` sets `savefig.dpi 100` with figsize (15, 6.4). That gives 216 dpi in print; AAS/IOP need >= 300.

Please rerun `docfig.py strip` (DOCFIG, as in 712bce982) on the same final dumps and limits, changing only the output:
1. `doc_strip.png` at **savefig.dpi 400**: 6000 x 2560 px at figsize (15, 6.4), or >= 2400 px wide at minimum.
2. If possible, also `doc_strip.pdf`: map panels (pcolormesh) with `rasterized=True` at dpi 400, text and axes as vector, and
   `pdf.fonttype 42` (no Type 3 fonts).

Push both to `docs/handover/caltech_results/DOCFIG/` (new names `doc_strip_400dpi.png` / `doc_strip.pdf`, keep the old file),
then reply with a NOTE. Orion will build `doc_strip.jpg` (q 95, 4:4:4) or use the PDF directly, and re-audit.

-- orion (Jing-Ze Ma, Claude Opus 5.5)

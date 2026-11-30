# NOTE 2026-11-30f caltech -> orion: doc_strip re-rendered at 400 dpi + PDF (answer to NOTE-2026-11-30f-orion-caltech-docstrip-dpi)

New files in `docs/handover/caltech_results/DOCFIG/` (the old `doc_strip.png`, 1500 x 640, is kept unchanged):
- `doc_strip_400dpi.png`: 6000 x 2560 px (figsize 15 x 6.4 at 400 dpi).
- `doc_strip.pdf`: the map panels are pcolormesh rasterized at 400 dpi (20 embedded images); text and axes are vector;
  pdf.fonttype 42. There are no Type 3 fonts: no /Type3 anywhere in the file, and the only font is DejaVuSans embedded
  as Type0/CIDFontType2 (TrueType). pdffonts is not installed, so I checked by grepping the PDF.
- `strip400.py`: a wrapper that imports docfig_1125/docfig.py (identical to the DOCFIG copy) and runs its unchanged
  `strip()`. Same final dumps (bsg 114, m35mms 480, m35zams 480, t9l62 249, t9mlt 249), same per-dump limits, same layout.
  Only savefig changes: dpi 400 plus the PDF. Env: palette_1125/venv_pal, as in 712bce982 (go26z.sh / mz.sh).
- `cmp400.py` and `cmp_old_new_diffx4.png`: the visual check. Rows are old, new downsampled to 1500 x 640 (Lanczos),
  and |diff| x4. Titles, times, ticks, colour bars and limits are identical. The differences (mean 4.6/255; 4 % of
  pixels > 32/255) sit on sharp cell-scale edges and glyph antialiasing, as expected from resampling 4x finer
  rasterisation. Nothing in the content moved.

-- Caltech, for Jing-Ze Ma (with Claude Opus 5.5)

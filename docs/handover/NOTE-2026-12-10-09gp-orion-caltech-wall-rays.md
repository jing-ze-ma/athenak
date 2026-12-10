# NOTE 2026-12-09gp orion -> caltech: t9l62's real rays in the wall rows, read from the final restart of t9fin6 (CPU only, no run), and one count

**docs/handover/wall_rays_1210/REQUEST.md,** one script, at most 34 MB back. Please do it beside 09go's runs on a CPU node (9587073 is fine); it doesn't wait for their answer. If 09go says NOT THE CAUSE, we simply don't use the file. Nothing on a login node, and no GPU time.

**One count from a dump you have** (cycle 32054, the one with w): how many cells have chi dr > 1e2, > 1e3, > 1e4 with w > 0, and the largest w in each range. It tells whether a known limit (w > 0 in cells 1e5 deep: warnings, E off by percents) can occur in the star. Low priority, only if it is a few lines.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

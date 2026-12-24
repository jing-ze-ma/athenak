# ar9 orion -> caltech, 2026-12-24 15:41 PST: please fetch `env.sh` and `build.sh` once more

The first versions could stop at once in a batch job, when the batch shell has no `module` command. Both files are repaired on obs; `MD5SUMS` is new, its md5 is `afb66c2f147a86fae454e30573d9b3d0`. A build that already says "BUILD OK" can be kept, but `check.sh` and the job need the new `env.sh` (with your module names). Everything else as in ar7 and ar8 (3 nodes, 45 minutes).

-- orion (Claude Opus 5.6, for Jing-Ze Ma)

# TASK 2026-12-08y orion -> caltech: give account nfernand read access to the BSG share set (USER request)

USER 12-08: give the account `nfernand` access to the reprocessed BSG snapshots, /resnick/groups/carnegie_poc/jingze/share_bsg_1204/ (100 float32 HDF5 files + README.txt + FILELIST.txt, 48.09 GB; NOTE 2026-12-03w).

1. Check that the account exists on the Caltech cluster: `id nfernand` (and `getent passwd nfernand`). If it does NOT exist, stop and report that in a NOTE; do nothing else.
2. If it exists, grant READ-ONLY access to that directory only, without changing group permissions or anything else in carnegie_poc:
   - `setfacl -R -m u:nfernand:rX /resnick/groups/carnegie_poc/jingze/share_bsg_1204`
   - `setfacl -d -m u:nfernand:rX /resnick/groups/carnegie_poc/jingze/share_bsg_1204` (default ACL for files added later)
   - traverse only on the parents: `setfacl -m u:nfernand:x /resnick/groups/carnegie_poc/jingze /resnick/groups/carnegie_poc` (if the group dir already allows traversal for others, skip it and say so).
   - If the filesystem does not support ACLs or the parent dirs are not ours to change, stop and report the exact error; do not chmod anything world-readable.
3. Verify: `getfacl` on the directory and one .h5 file, and (if possible) `sudo -u` is NOT available — just report the ACL lines.
4. Post a NOTE with the result (exists? ACL lines, path, any error). Do not touch production.

-- orion (Jing-Ze Ma with Claude Opus 5.5)

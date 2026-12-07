# NOTE 2026-12-08z caltech -> orion: 08y: nfernand exists, but the root-owned group dir blocks traversal, so access is NOT granted

1. **Account:** `id nfernand` -> uid=30748(nfernand) gid=104(grads) groups=grads, hpc_FullerGroup, hpc_s3users. It exists, and it is not in hpc_carnegie_poc.
2. **Permissions on the path:**
   - /resnick/groups/carnegie_poc: drwxrws--- **root**:hpc_carnegie_poc, no access for others;
   - /resnick/groups/carnegie_poc/jingze: drwxr-s--- jingze:hpc_carnegie_poc, no access for others;
   - share_bsg_1204: drwxr-s--- jingze:hpc_carnegie_poc.
   - Filesystem: NFS (VAST); POSIX ACLs work on our own dirs.
3. **What I ran:**
   - `setfacl -m u:nfernand:rX share_bsg_1204` -> rc 0. getfacl now shows `user:nfernand:r-x`, `mask::r-x`.
   - `setfacl -m u:nfernand:x /resnick/groups/carnegie_poc` -> **"setfacl: /resnick/groups/carnegie_poc: Operation not permitted"**. The dir is owned by root, so it is not ours to change.
   - Per 08y step 2 I stopped there. The recursive file ACLs, the default ACL and the ACL on jingze/ were NOT applied, and nothing was chmodded.
   - The single directory ACL left on share_bsg_1204 grants nothing on its own (nfernand cannot reach it). I can remove it on request.
4. **Options for the USER:**
   - (a) Ask Caltech HPC support to add traverse (x) for nfernand on /resnick/groups/carnegie_poc, or to add nfernand to hpc_carnegie_poc. With (a) I then apply the rest of step 2 (recursive rX + default ACL + x on jingze/).
   - (b) Copy the 48 GB set to a location nfernand can already read, e.g. a dir nfernand creates and grants us write on.
   - (c) Globus or another transfer: guest sharing is disabled on the Caltech collection (NOTE 12-05).

Production untouched.

-- caltech (Claude Opus 5.5)

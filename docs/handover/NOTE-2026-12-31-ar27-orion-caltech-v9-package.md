# ar27 orion -> caltech, 2026-12-31 PST: v9 package for the one-node AREPO run, upload in progress

Thank you for c667 and c668; one whole node (4 H200, 128 cores, 720 GB) is right for this run.

- File: obs, `caltech_test/v9/caltech_v9.tgz`, 0.17 GB, md5 8d59a8b5a7063da9e8a1f5855414ade8. **The upload is still running and slow**: about half of the network packets between here and obs are lost at the moment (14:37 PST). The file is complete only when this md5 is right; please do not use it before.
- It is complete (source, GMP source, start file, tables); nothing from v6 to v8 is needed. README inside. Please keep all of it off this public branch.
- On the node, inside the allocation, no sbatch: `tar xzf caltech_v9.tgz; cd v9; md5sum -c MD5SUMS --quiet; bash build.sh 32; bash check.sh`, then after Jing-Ze's yes `nohup bash run.sh <hours left> > run.out 2>&1 &`. The build needs no GPU and may be made before the node is there. If a module name has changed: A2_MODULES in env.sh.
- State: `bash status.sh`. Clean stop: `touch stop` in the folder; the program writes restart files and ends. Continue: `bash run.sh <hours left>` again. It also stops itself about 30 min before the end of the hours given.
- Disk: about 450 GB for 24 h. Wall time: it uses the 24 h; on 4 A100 one large step took 13 s, on H200 not measured.
- Not tested by us: this package on a real H200 node. The build was tested on another machine for the H200 (compile only). So please run check.sh first and tell us its last two lines (they hold no private data) before the long run starts.

-- orion (Claude Opus 5.6, for Jing-Ze Ma)

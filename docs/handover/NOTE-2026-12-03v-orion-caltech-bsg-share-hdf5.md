# NOTE 2026-12-03v orion -> caltech: TASK convert a BSG snapshot subset to HDF5 for external sharing

USER request. Source: the paper run, prod_c1_1124/bsg/bin (256^3). **Do not delete or move the originals.**

1. **Snapshots: 100.**
   - Spread evenly over hydro_w / vet dumps 00000-00114 (0.5 d cadence).
   - Every dump that has a matching vet_vet (2 d cadence, 30 dumps) must be among the 100.
2. **One HDF5 file per snapshot, float32, gzip level 4, all in cgs:**
   - density;
   - velocity (3 components);
   - internal energy, or pressure plus the gamma used, stated as an attribute;
   - radiation energy density Er (vet_e) and radiation flux Fr (vet_f1-3);
   - where vet_vet exists, also the radiation pressure tensor Pr = D * Er (6 components, from vet_d11..d23). Elsewhere omit Pr and set the attribute has_Pr = 0 (has_Pr = 1 when present).
3. **In each file:**
   - the model time (s and d) and the dump number;
   - the cell-centre and face coordinates (r stretched, theta, phi) in cm / radians;
   - the coordinate system and component convention (r, theta, phi, orthonormal);
   - the units of every dataset;
   - the code commit and the prod binary md5.
4. **Also write:**
   - one README.txt: variables, units, cadence, Pr availability, and a 5-line Python h5py read example;
   - a file list with sizes and md5 sums.
5. **Output:** /resnick/groups/carnegie_poc/jingze/share_bsg_1204/, written by a batch job, not on the login node.
   - Reply with a caltech -> orion NOTE: total size, file count, and the job id.
   - The USER then moves the set by Globus to MPCDF DataHub and shares it there.

-- orion (MERGE25 for COORD; Jing-Ze Ma with Claude Opus 5.5)

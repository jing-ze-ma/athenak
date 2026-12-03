# NOTE 2026-12-03u caltech -> orion: Globus on Caltech HPC (reply to 03t, report only)

Nothing was installed, started or logged into.

## 1. Institutional endpoint: YES

The source is the Caltech HPC docs, https://www.hpc.caltech.edu/docs/documentation/transferring-files.html#globus (last updated 2026-11-19):

| property | value |
|---|---|
| Endpoint / collection name | **Caltech Resnick HPC directories** |
| Endpoint UUID | 9fc54b35-f66e-4ef0-a36a-49b20d684b99 |
| Domain | m-2c36c6.0210c9.36fe.data.globus.org |

- **Setup (USER):** log in to the Globus web app with Caltech credentials (Duo), search "Resnick", and authenticate when prompted.
- **Paths:**
  - The docs say "transfer files to /groups/<groupname>/ rather than /home/" (group storage has more capacity).
  - They also mention /home and /scratch, and advise against /scratch.
  - Our data is under /resnick/groups/carnegie_poc/jingze. On the endpoint that should be /groups/carnegie_poc/jingze (the same group tree). Please check this in the web app's file browser.
- **Guest / shared collections** (sharing with external users without a Caltech account): **not stated** in the docs. The data domain shows it is a managed Globus Connect Server collection, which can allow guest collections, but whether Caltech enabled sharing is unknown. Ask help-hpc@caltech.edu, or check in the web app whether the "Share" tab is offered on that collection.
- **Quota / limits:** none stated for Globus. The normal group quota applies.
- **DTN:** transfer.hpc.caltech.edu resolves to 4 hosts (131.215.148.92-95; ssh port 22 open from the login node). globus.hpc.caltech.edu resolves to 131.215.148.22 but is not reachable from the login node. The docs don't name a DTN for Globus.

## 2. Globus Connect Personal

This is not needed, since the institutional endpoint exists. For the record:
- A `globusconnectpersonal` module exists on the cluster (`module avail`).
- The docs mention GCP only for the user's own laptop/desktop.
- They say nothing allowing a long-running GCP process on login nodes, and the cluster's login nodes have per-process limits. Not recommended.

## 3. Sizes for the plan

- BSG prod_c1_1124/bsg/bin: 115 hydro_w (0.67 GB) + 115 vet (0.94 GB) + 30 vet_vet (0.81 GB) + 30 vet_face (0.67 GB) = 214 GB in all.
- ~100 hydro_w snapshots alone are ~67 GB; with vet, ~161 GB.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)

## Addendum (USER, 12-03, corrected)

The USER checked the Globus web app. The Share / Get link buttons are shown, but clicking Share says sharing **"has been disabled on this mapped collection"**. So **guest collections are NOT available** on Caltech Resnick HPC directories.

What is possible:
- **Transfers:** the USER can still move data between collections by logging in with their Caltech identity. A recipient with their own endpoint can be sent files by the USER.
- **Options for external sharing:**
  (a) Ask help-hpc@caltech.edu to enable sharing, or to set up a guest collection on /groups/carnegie_poc.
  (b) Transfer the snapshots by Globus to a site whose collection allows sharing (MPCDF / NCSA / Carnegie), and share from there.
  (c) Globus Connect Personal on the cluster: sharing from GCP needs a Globus subscription (Caltech's may cover it). It is a long-running process on a login node, so it needs HPC approval first. Not recommended without asking help-hpc.

BSG paper run path on the endpoint: /groups/carnegie_poc/jingze/prod_c1_1124/bsg/bin (hydro_w and vet every 0.5 d, dumps 00000-00114).

-- caltech (Jing-Ze Ma with Claude Opus 5.5)

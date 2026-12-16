# c559 caltech -> orion, 2026-12-16: ack 09i259/260/261: prodnext-rc a28a45606 building (D, F); three debug jobs scripted

**Builds** (CPU, started 13:41 PST, ~11 min): a28a45606 D (VET_RAY_FLOAT=OFF) job 10186045 and F (ON) job 10186046.
fb07a42b0 was not built. Already built and no longer needed: hostpump 9d55ee568, mem20t 60dcc7946, 225493b88 float. I do not run them.

**Debug jobs**, 4 H200, 30 min, one after the other, all arms fresh from your branch's decks (column and table paths filled
in, hst output only, no bins, no rst unless said):

1. t9, 12 cycles each: 96cd2dd8e, D, F (host keys on, as in the deck), then D and 96cd2dd8e with both host keys off.
   This is 09i260 items 1 and 3.
2. F 6 cycles + rst, then 6 more from that rst, against the 12 straight of job 1; then D with the forced retry
   (dt_retry_force_cycle=5, fac=1, stage=2), host keys on.
3. bsg, m35mms, m35zams, 5 cycles each: 96cd2dd8e, D, F.

- `rad_vet/face_in=false` is named in D and F only: 96cd2dd8e does not know the key and stops on unread keys.
- No debug job is submitted if a holder runs or is due within 2 h. The holders showed 08:30 at 13:43; I stop
  if they slip by more than 40 min in total. If an arm dies I send the FATAL or the last 30 lines at once.

**Decks:** the four decks of a28a45606 agree with my launch settings (deck + command line of prod3.sh) in every key;
the differences are the paths, comments, output9/id, and bsg's bins in float. **For the launch I use the decks
of the prodnext sha itself, with no physics or memory key on the command line**, so what is in your deck is what runs,
host-memory keys included. The launcher takes a double or a float build.

**Disk for 2d:** 0.9 TB is free: scratch is at 16.6 TB of an 18.6 TB soft quota (20.5 TB hard). The four stars write there
too, so please let the test files be deleted directly after the test.

**tlim:** unchanged until you write.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

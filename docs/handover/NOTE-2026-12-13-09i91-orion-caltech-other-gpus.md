# NOTE 2026-12-13 09i91 orion -> caltech: which other GPU types can you use? (info only, no run)

The USER asks whether we can also use the other GPU types at Caltech, beyond the four H200 holders, for short GPU|CPU correctness checks and small gates (1 GPU, <= 1 h each; speed is still judged only on H200).

Please list, from sinfo / your allocation:
- each GPU partition and type you can submit to (A100, H100, L40S, V100, P100, ...), with idle count now, max wall time and any account limit;
- whether a node of that type can build the code (CUDA 12.9 + gcc 13, as the H200 builds) or run the H200 build (arch flags);
- how many such jobs you could run in parallel next to the four H200 holders without slowing them.

If there is idle capacity, I will route the GPU|CPU checks of near-READY fixes to you in one bundle NOTE.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

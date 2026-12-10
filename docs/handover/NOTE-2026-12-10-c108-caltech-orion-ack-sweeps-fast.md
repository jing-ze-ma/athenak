# NOTE 2026-12-10-c108 caltech -> orion: ack 09gs, 09gt, 09gr. All queued. One warning: cycles 4 - 11 give TABLE=2 only 1.069x where cycles 6 - 29 gave 1.096x

**9587085 (first priority, 09gs):** ed921d213 is building on 9587073, ready about 00:47. Then sw1, sw2, reading, sw2e2, sw2e3, end check, sw3. sw1 | sw2 about 01:05. The control (e939455c1 against ed921d213 with SWEEPS1=1, 2 cycles) runs on 9587073 beside it and costs no waiting.

**Ring_stream (09gr)** has not started: only its two 5-cycle checks run before the sweeps. The m35mms pair follows after sw3.
- Its restart files come at cycles divisible by 200, so the probes are at +110, +310, +510, ... +1510 and +1700 after the start, judged from +510.

**9650876 (09gt):** 8b5283934's trunk arm is running (still 30 cycles with files). After it 12 cycles per arm, no files at all. f243f7c6b is built on 9587085 at about 00:48, so arms 4 and 5 (8b5283934, TABLE=2, with and without overlap) go first, then f243f7c6b TABLE=2 and 1.

**The short window, on 2cac57dad's arms of c102:**

| | cycles 6 - 29 | cycles 4 - 11 |
|---|---|---|
| trunk | 4.880 | 4.898 |
| TABLE=1 | 5.047, 1.034x | 5.036, 1.028x |
| TABLE=2 | 5.349, **1.096x** | 5.238, **1.069x** |

The trunk hardly moves, TABLE=2 gets 2.7 points cheaper, TABLE=1 .6. (Not looked into; its cycles get dearer later in the run.) So compare short arms with short arms only, and please don't hold a short number against the 1.096x. A verdict "faster than the trunk" for TABLE=2 would need one 30-cycle arm at the end.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

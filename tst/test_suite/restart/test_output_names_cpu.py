"""
Two output blocks of one file_type and id write the same file names and overwrite each
other's files (the prod star decks' output7 and output9 did): a fresh run must stop at
startup, a restart must warn and go on, and another id must be accepted.
"""

import glob
import os
import shutil
import subprocess

DECK = """
<job>
basename = names
<mesh>
nghost = 2
nx1 = 16
x1min = 0.0
x1max = 1.0
ix1_bc = periodic
ox1_bc = periodic
nx2 = 1
x2min = 0.0
x2max = 1.0
ix2_bc = periodic
ox2_bc = periodic
nx3 = 1
x3min = 0.0
x3max = 1.0
ix3_bc = periodic
ox3_bc = periodic
<meshblock>
nx1 = 16
nx2 = 1
nx3 = 1
<time>
evolution = dynamic
integrator = rk2
cfl_number = 0.3
nlim = 2
tlim = 1.0
<hydro>
eos = ideal
reconstruct = plm
rsolver = llf
gamma = 1.4
<problem>
pgen_name = linear_wave
wave_flag = 0
amp = 1.0e-3
dens = 1.0
pgas = 0.6
vx0 = 0.0
along_x1 = true
<output1>
file_type = bin
variable = hydro_w
dcycle = 1
<output2>
file_type = bin
variable = hydro_w
dt = 1.0e30
id = hydro_w
<output3>
file_type = rst
dcycle = 1
"""


def athena(*args):
    p = subprocess.run(
        ["./athena"] + list(args), stdout=subprocess.PIPE, stderr=subprocess.STDOUT
    )
    return p.returncode, p.stdout.decode(errors="replace")


def test_output_names():
    with open("names.athinput", "w") as f:
        f.write(DECK)
    try:
        rc, out = athena("-i", "names.athinput")
        assert rc != 0 and "write the same file names" in out, out[-2000:]
        assert "output2/id=hydro_w_2" in out, out[-2000:]
        rc, out = athena("-i", "names.athinput", "output2/id=hydro_w_2")
        assert rc == 0 and "write the same file names" not in out, out[-2000:]
        assert len(glob.glob("bin/names.hydro_w_2.*.bin")) > 0
        rc, out = athena("-r", "rst/names.00001.rst", "output2/id=hydro_w")
        assert rc == 0 and "### WARNING" in out, out[-2000:]
        assert "write the same file names" in out, out[-2000:]
    finally:
        for p in glob.glob("names.*") + glob.glob("*/names.*"):
            os.remove(p)
        for d in ("bin", "rst"):
            if os.path.isdir(d) and not os.listdir(d):
                shutil.rmtree(d)

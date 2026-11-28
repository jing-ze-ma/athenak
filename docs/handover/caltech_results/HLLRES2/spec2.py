"""spec_hll.py ARM: HLLRES lateral spectra of v_r - <v_r> per shell (a0dc2503's spec_k.py definitions: 2-D FFT per shell, power binned by rounded |k| in wedge periods), with the arm's own radial grid, every hydro_w dump; plus the complex coefficient of the strongest mode at 0.74 R_ph,IC on every shell (radial structure, nodes) and its value over time (frequency). k is per wedge (10 deg here, 20 deg for the full-wedge runs): k20 = k * 20 / wedge_deg. Read only."""
import os, re, sys, glob
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, '/resnick/groups/carnegie_poc/jingze/rsgE_page/vispy_4de8168d'); import bin_convert as bc
RP = 9.554e11
run = sys.argv[1]
D = {'prod': '/resnick/groups/carnegie_poc/jingze/prod_c1_1124/m35mms/', 'm35c': '/resnick/groups/carnegie_poc/jingze/m35c_1126/M35C/'}.get(run, '/resnick/groups/carnegie_poc/jingze/hllres2_1127/' + run + '/')
OUT = '/resnick/groups/carnegie_poc/jingze/hllres2_1127/spec/' + run + '/'; os.makedirs(OUT, exist_ok=True)
gf = glob.glob(D + '*.x1grid.txt')[0]; rows = [l.split() for l in open(gf) if not l.startswith('#')]; g = np.array([x[:4] for x in rows if len(x) == 4], float)
n_ = int(re.search(r'is = 3 ie = (\d+)', open(gf).readline()).group(1)) - 2; rc = g[3:3 + n_, 2]; NI = int(np.searchsorted(rc, 0.93*RP)); NB = 140; I74 = int(np.argmin(abs(rc/RP - 0.74)))
def asm(d, v, ni):
    lg = np.asarray(d['mb_logical']); n3, n2, n1 = d['mb_data'][v][0].shape; P = np.empty((n3*(lg[:, 2].max() + 1), n2*(lg[:, 1].max() + 1), ni))
    for m in range(len(lg)): P[lg[m, 2]*n3:(lg[m, 2] + 1)*n3, lg[m, 1]*n2:(lg[m, 1] + 1)*n2] = np.asarray(d['mb_data'][v][m])[:, :, :ni]
    return P
def one(f):
    n = int(f.split('.')[-2]); o = OUT + 's_%05d.npz' % n
    if os.path.exists(o): return
    h = bc.read_binary(f); t = float(h['time']); wdeg = (h['x3max'] - h['x3min'])*180/np.pi; v = asm(h, 'velx', NI); va = asm(h, 'velx', h['mb_data']['velx'][0].shape[2]); del h; ra = va.reshape(-1, va.shape[2]); ra = ra.std(axis=0); N3, N2 = v.shape[:2]
    ky = np.fft.fftfreq(N3, 1./N3).astype(int); kx = np.fft.fftfreq(N2, 1./N2).astype(int); KX, KY = np.meshgrid(kx, ky); b = np.rint(np.hypot(KX, KY)).astype(int); ax = (abs(KX) <= 1) | (abs(KY) <= 1)
    cnt = np.bincount(b.ravel(), minlength=400)[:NB]; cax = np.bincount(b[ax].ravel(), minlength=400)[:NB]; sp = np.zeros((NB, NI), np.float32); sa = np.zeros((NB, NI), np.float32); rms = np.zeros(NI); mean = np.zeros(NI)
    FF = np.empty((N3, N2, NI), np.complex64)
    for i in range(NI):
        x = v[:, :, i]; mean[i] = x.mean(); x = x - mean[i]; rms[i] = x.std(); F = np.fft.fft2(x)/(N3*N2); FF[:, :, i] = F; P = abs(F)**2
        sp[:, i] = np.bincount(b.ravel(), P.ravel(), minlength=400)[:NB]; sa[:, i] = np.bincount(b[ax], P[ax], minlength=400)[:NB]
    P74 = abs(FF[:, :, I74])**2; P74[b < 3] = 0; jy, jx = np.unravel_index(np.argmax(P74), P74.shape)
    np.savez_compressed(o, t=t, n=n, r=rc[:NI], sp=sp, sa=sa, cnt=cnt, cax=cax, rms=rms, mean=mean, N=[N3, N2], wdeg=wdeg, mode=[ky[jy], kx[jx]], coef=FF[jy, jx, :], i74=I74, rms_all=ra, r_all=rc[:len(ra)])
    print('done', run, n, '%.4e' % t, flush=True)
if __name__ == '__main__':
    fs = sorted(glob.glob(D + 'bin/m35mms.hydro_w.*.bin'))
    if run == 'prod': fs = [f for f in fs if int(f.split('.')[-2]) <= 200]
    with Pool(int(os.environ.get('NPROC', '4'))) as p: p.map(one, fs, chunksize=1)
    print('ALL', run, len(fs))

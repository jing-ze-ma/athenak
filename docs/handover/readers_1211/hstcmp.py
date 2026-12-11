# hstcmp.py HST COLS A=DIR[,DIR2] B=DIR[,DIR2] [ROW ...]  (rd.py beside it): B / A - 1 of history columns (by NAME from the
# header, e.g. COLS = L_mid,L_top; HST = t9l62.user.hst) of two runs or restart chains, row by row (AUDITF3 12-11, replaces
# the row-index parts of FRESH_1210/rest.py, COMBINED_1210/t9crest.py, NEXTFLUX_1210/t9rest.py).  rd.hst checks every file:
# one header, the same columns, time strictly increasing (a reused directory or an overlapping chain stops).  Rows are
# paired by index (row i = the i-th cycle of each run, from the same start); the pairing is printed with the largest
# relative time difference of the paired rows, and stops if the runs' row counts differ (no silent truncation).
# ROW: the rows to print (default: the last; negative counts from the end).
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rd
name, cols = sys.argv[1], sys.argv[2].split(',')
(la, A), (lb, B) = (rd.hst(s.split('=', 1)[1].split(','), name) for s in sys.argv[3:5])
if len(A) != len(B):
    sys.exit('rows: A %d, B %d (the runs do not cover the same cycles)' % (len(A), len(B)))
dt = np.abs(B[:, 0]/A[:, 0] - 1)[1:].max() if len(A) > 1 else 0.0
print('%d rows paired by index, time A %g - %g, largest |t_B/t_A - 1| %.2e' % (len(A), A[0, 0], A[-1, 0], dt))
rows = [int(r) for r in sys.argv[5:]] or [-1]
for q in cols:
    y = B[:, lb.index(q)]/A[:, la.index(q)] - 1
    i = int(np.abs(y).argmax())
    print('%s B/A - 1 (%%): %s | largest %+.4f at row %d | drift row 0 -> last A %+.3f B %+.3f' % (
        q, ' '.join('row %d %+.4f' % (r % len(A), 100*y[r]) for r in rows), 100*y[i], i,
        100*(A[-1, la.index(q)]/A[0, la.index(q)] - 1), 100*(B[-1, lb.index(q)]/B[0, lb.index(q)] - 1)))

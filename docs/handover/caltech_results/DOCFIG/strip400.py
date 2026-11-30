"""strip400.py: NOTE 11-30f. docfig.py strip unchanged (same final dumps, limits, layout), output only: PNG at savefig.dpi 400
and a PDF (pcolormesh already rasterized=True in docfig.strip; rasterized at dpi 400, vector text/axes, pdf.fonttype 42)."""
import sys, os
sys.path.insert(0, '/resnick/groups/carnegie_poc/jingze/docfig_1125'); import docfig
import matplotlib.pyplot as plt, matplotlib.figure as mf
plt.rcParams.update({'savefig.dpi': 400, 'pdf.fonttype': 42, 'ps.fonttype': 42})
OUT = '/resnick/groups/carnegie_poc/jingze/docfig_1125/out400/'
_save = mf.Figure.savefig
def save(self, fn, *a, **k):
    assert os.path.basename(str(fn)) == 'doc_strip.png', fn          # never touch the old file
    _save(self, OUT + 'doc_strip_400dpi.png', dpi=400); _save(self, OUT + 'doc_strip.pdf', dpi=400, format='pdf')
    print('wrote', OUT, self.get_size_inches())
mf.Figure.savefig = save
docfig.strip = docfig.strip  # noqa
_print = print
import builtins
_gs = os.path.getsize
os.path.getsize = lambda p: _gs(OUT + 'doc_strip_400dpi.png') if str(p).endswith('out/doc_strip.png') else _gs(p)
docfig.strip()

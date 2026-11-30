import numpy as np, re, zlib
from PIL import Image
O = '/resnick/groups/carnegie_poc/jingze/docfig_1125/'
a = Image.open(O + 'out/doc_strip.png').convert('RGB'); b = Image.open(O + 'out400/doc_strip_400dpi.png').convert('RGB')
print('old', a.size, 'new', b.size)
bd = np.asarray(b.resize(a.size, Image.LANCZOS), float); ad = np.asarray(a, float); d = np.abs(ad - bd)
print('downsampled diff: mean %.2f /255, 99th pct %.1f, frac pixels > 32: %.4f' % (d.mean(), np.percentile(d, 99), (d.max(-1) > 32).mean()))
Image.fromarray(np.concatenate([ad, bd, np.clip(d*4, 0, 255)], 0).astype(np.uint8)).save(O + 'out400/cmp_old_new_diffx4.png')
p = open(O + 'out400/doc_strip.pdf', 'rb').read(); print('pdf bytes', len(p), 'Type3:', p.count(b'/Type3'), 'TrueType/Type0:', p.count(b'/TrueType'), p.count(b'/Type0'), 'images:', p.count(b'/Subtype /Image'))

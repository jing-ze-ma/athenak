# med.py < stab.out: median and worst a over the printed cycles from 12 on
import sys,re,statistics as t
d={};q=None
for l in sys.stdin:
    if l.startswith('==') and 'dumps' in l: q=l.split()[1]; d[q]=[]
    m=re.match(r' +(\d+): (\S+) @',l)
    if m and int(m[1])>=12: d[q].append(float(m[2]))
for q,v in d.items(): print('%-10s %d median %.2e worst %.2e, from 15 on %.2e'%(q,len(v),t.median(v),max(v),max(v[3:])))

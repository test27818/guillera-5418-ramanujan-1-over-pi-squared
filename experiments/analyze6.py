"""Summarize the finite-field diagnostic, without treating a hit as a proof."""
import sys
from pathlib import Path
from collections import Counter
base=Path(sys.argv[1] if len(sys.argv)>1 else '/tmp/guillera5418')
rows=Path('patterns6.dat').read_text().split()
data={int(f.stem[1:]):[list(map(int,L.split())) for L in f.read_text().splitlines()] for f in sorted(base.glob("d[0-9]*.txt"))}
data={p:ds for p,ds in data.items() if len(ds)==len(rows)}
for p,ds in data.items():
 print(p,len(ds),'counts, hits, crit, rankloss, ctrl, many',*[sum(d[i]>0 for d in ds) for i in [0,3,4,5,6,7]])
def score(i):
 a=[ds[i] for p,ds in data.items() if ds[i][7]]
 return (sum(d[4]>0 and d[4]==d[3] for d in a),sum(d[4]>0 for d in a),sum(min(d[1:3])==0 and d[0]>4 for d in a),sum(d[4] for d in a))
def show(ii):
 for i in ii:
  print(i,rows[i],score(i), ' '.join('/'.join(map(str,[d[1],d[2],d[3],d[4]])) for d in [ds[i] for ds in data.values()]))
idx=list(range(len(rows)))
if '--results' in sys.argv:
 ids=list(map(int,(base/'index.dat').read_text().split()))
 for f in sorted(base.glob('f[0-9]*.txt')):
  dd=[list(map(int,L.split())) for L in f.read_text().splitlines()]
  if len(dd)==len(ids):data[int(f.stem[1:])]=dict(zip(ids,dd))
 print('multi-prime ramification')
 show(sorted(ids,key=lambda i:(score(i)[1],score(i)[0]),reverse=True)[:7])
 print('possible squares')
 show([i for i in ids if all(min(ds[i][1:3])==0 for ds in data.values()) and any(ds[i][7] for ds in data.values()) and sum(ds[i][0] for ds in data.values())>20][:10])
 print('rank drop frequency')
 print(Counter(sum(ds[i][5]>0 for ds in data.values()) for i in ids))
 quit()
if '--focus' in sys.argv:
 def proper(i):
  return sum(d[i][0] for d in data.values())<=4*sum(data)
 def promising(i):
  return proper(i) and (score(i)[1]>=2 or all(min(d[i][1:3])==0 for d in data.values()) or any(d[i][5] for d in data.values()))
 subset=[i for i in idx if promising(i)]
 print('focused subset',len(subset))
 print(Counter(score(i)[1] for i in idx if proper(i)))
 show(sorted((i for i in subset if score(i)[1]>=2),key=score,reverse=True)[:15])
 (base/'focus.dat').write_text(''.join(rows[i]+'\n' for i in subset))
 (base/'index.dat').write_text(''.join(str(i)+'\n' for i in subset))
 quit()
show(sorted(idx,key=score,reverse=True)[:12])
print('character bias with at least one hit')
show(sorted((i for i in idx if score(i)[1]),key=lambda i:(score(i)[2],score(i)[0]),reverse=True)[:8])
print('all split')
show([i for i in idx if all(min(ds[i][1:3])==0 for ds in data.values()) and any(ds[i][7] for ds in data.values()) and sum(ds[i][0] for ds in data.values())>30][:15])


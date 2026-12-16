"""Class counts and labeled mass by exact number of replaced line sets."""
from itertools import combinations
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess, sys
from collections import Counter

def run(exe,a,k,mode):
    data=''.join(' '.join(map(str,r))+'\n' for r in a)
    res=subprocess.run([exe,str(len(a)),str(k),mode],input=data,check=True,text=True,capture_output=True)
    tokens=res.stderr.split()
    return dict(zip(tokens[::2],tokens[1::2]))

def cases():
    for name,n,cap in [('six',6,6),('seven',7,4),('eight',8,4)]:
        a=[tuple(map(int,r.split())) for r in (Path('examples')/name).read_text().splitlines()]
        assert sum(a[i][i] for i in range(n))==sum(a[i][n-1-i] for i in range(n))==n*(n*n+1)//2
        for which in ['columns','rows']:
            if which=='rows': a=list(zip(*a))
            for k in range(2,cap+1):
                for positions in combinations(range(n),k):
                    order=[j for j in range(n) if j not in positions]+list(positions)
                    yield (name,which,k),[[row[j] for j in order] for row in a]
def measure(job):
    key,a=job
    rec=run(sys.argv[1],a,key[-1],'fresh')
    return key,int(rec['classes']),int(rec['labeled'])

if __name__=='__main__':
    classes,labels=Counter(),Counter()
    with ThreadPoolExecutor(max_workers=int(sys.argv[2])) as pool:
        for key,c,v in pool.map(measure,cases()):
            classes[key]+=c
            labels[key]+=v
    print('seed change sets classes labeled')
    for key in classes:
        print(*key,classes[key],labels[key])
    for which in ['columns','rows']:
        a=[tuple(map(int,r.split())) for r in Path('examples/six').read_text().splitlines()]
        if which=='rows': a=list(zip(*a))
        full=run(sys.argv[1],a,6,'fast')
        same=run(sys.argv[1],a,1,'fast')
        for field,hist in [('classes',classes),('labeled',labels)]:
            # The seed class is excluded by every fresh run.
            assert int(full[field])==int(same[field])+sum(hist['six',which,k] for k in range(2,7))

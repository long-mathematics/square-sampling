"""Compile classes.cpp in a temporary directory and combine exact counts."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

def run(full, workers):
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'classes'
        subprocess.run(['g++','-O3','-march=native','-std=c++20',
                        *(['-DCHECK_ALL'] if full else []),
                        str(Path(__file__).with_name('classes.cpp')),'-o',str(exe)],check=True)
        def part(i):
            # The last worker continues to exhaustion. No assumed partition total.
            end = 0 if i==15 else (i+1)*202854
            job = subprocess.run([str(exe),str(end),str(i*202854+1)],
                                 check=True,capture_output=True,text=True)
            return dict((k,int(v)) for k,v in map(str.split,job.stdout.splitlines())),job.stderr.splitlines()
        c=Counter()
        samples=[]
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for counts,examples in pool.map(part,range(16)):
                c.update(counts)
                samples.extend(examples)
    rows=c.pop('processed')
    if not full: rows=2*rows-c['fixed']
    result={'row_partitions':rows}
    for prefix in ['class','component','groups']:
        hist={int(key.split('_')[1]):c.pop(key) for key in list(c) if key.startswith(prefix+'_')}
        result[prefix]=dict(sorted(hist.items()))
    result.update(c)
    result['witnesses']=[list(map(int,row.split()[1:])) for row in sorted(samples)]
    assert sum(result['class'].values())==sum(result['groups'].values())==c['orthogonal']
    assert result['class'][0]==result['groups'][0]==c['no_match']+c['isolated_only']
    for typ in ['class','component']:
        assert 2*sum(k*v for k,v in result[typ].items())==c['ordered']
    assert sum(result['component'].values())==sum(k*v for k,v in result['groups'].items())
    result['labeled_magic']=8*c['ordered']
    return result

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--cross-check',action='store_true')
    args=parser.parse_args()
    result=run(False,args.workers)
    if args.cross_check:
        check=run(True,args.workers)
        # The fast search only writes witnesses on the chosen side of each
        # complementary row pair, without expanding them to their complements.
        assert all(w in check['witnesses'] for w in result['witnesses'])
        assert {k:v for k,v in result.items() if k!='witnesses'}=={k:v for k,v in check.items() if k!='witnesses'}
    print(json.dumps(result,indent=2))

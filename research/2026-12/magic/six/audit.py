"""Replay the arithmetic, compare independently generated bins, and verify borders."""
from hashlib import sha256
from itertools import combinations, product, permutations
from math import factorial
from pathlib import Path
import re
import sys
import urllib.request

def table(path):
    tokens = Path(path).read_text().split()
    return dict(zip(tokens[::2], map(int, tokens[1::2])))

def audit_bins(text):
    data = sorted((int(a,16), int(x)) for a,x in re.findall(
        r'([0-9a-f]{9})\s+(\d+) [a-f0-9]{32}', text))
    assert len(data) == 4329
    def reverse(x):
        return int(f'{x:036b}'[::-1], 2)
    possible = sorted({max(mask, reverse(mask))
                       for b in combinations(range(1,36),5) if sum(b)==75
                       for mask in [(1<<35)+sum(1<<(x-1) for x in b)]})
    assert [k for k,x in data] == possible
    payload = ''.join(f'{k:09x} {x}\n' for k,x in data)
    print('Mask and count SHA-256', sha256(payload.encode()).hexdigest())
    pairs = sum(v for _,v in data)
    print('Published uncorrected units', pairs, 'squares', pairs*24)
    total = (pairs+40+331635432)*24
    assert total == 17753889197660635632
    print('Corrected squares', total, 'labeled', 8*total)
    tail = Path('tail.txt').read_text().splitlines()[1:]
    assert len(tail)==170
    bins = hits = overlap = semis = shared = 0
    for i,line in enumerate(tail):
        r,mask,jobs,rows,classes,count,both,inter = line.split()
        assert int(r)==i and (int(mask,16),int(count))==data[i]
        hits += int(count)
        bins += int(count)>0
        overlap += int(inter)
        semis += int(classes)
        shared += int(both)
    f=table('batch.txt')
    assert sum(f['ordered_'+a] for a in '310') == 2*f['edges']
    assert f['classes']==f['kits']*factorial(6)**2
    assert f['oeis_both_axes']==24*f['edges']
    print('Recounted bins', len(tail), 'nonempty', bins, 'semimagic classes modulo transpose', semis)
    print('Tail', hits*24, 'family', 24*f['edges'], 'intersection', 24*overlap)
    print('Union classes modulo transpose', semis+f['classes']-shared,
          'union squares', (hits+f['edges']-overlap)*24)

def reduced_six():
    # Choose both corners from the smaller half in increasing order.
    # List the two sorted sides without corners. The opposite cells are forced.
    numbers = set(range(1,11))
    for a,b in combinations(range(1,11),2):
        rest = numbers-{a,b}
        for h in combinations(sorted(rest),4):
            for u in product(*[(x,37-x) for x in h]):
                if sum(u)+a+b!=111:
                    continue
                for v in product(*[(x,37-x) for x in sorted(rest-set(h))]):
                    if sum(v)+a+37-b==111:
                        yield (a,b,*sorted(u),*sorted(v))

def audit_borders():
    b = dict(tuple(map(int,line.split())) for line in Path('borders.txt').read_text().splitlines())
    assert [b[n] for n in range(3,14)]==[1,2,10,140,185,28490,3568,4117006,68166,695025466,1324149]
    records = sorted(reduced_six())
    assert len(records)==len(set(records))==b[6]==140
    assert Path('six-borders.txt').read_text()==''.join(' '.join(map(str,r))+'\n' for r in records)
    # Check all normalized placements and every side ordering with a fixed core.
    core = [[x+10 for x in line] for line in
            [[1,2,15,16],[12,14,3,5],[13,7,10,4],[8,11,6,9]]]
    distinct = set()
    for a,c,*side in records:
        for top in permutations(side[:4]):
            for left in permutations(side[4:]):
                board = [[a,*top,c]]
                board += [[x,*row,37-x] for x,row in zip(left,core)]
                board.append([37-c,*(37-x for x in top),37-a])
                assert sorted(sum(board,[]))==list(range(1,37))
                assert all(sum(t)==111 for t in (*board,*zip(*board)))
                assert sum(board[i][i] for i in range(6))==sum(board[i][5-i] for i in range(6))==111
                distinct.add((a,c,top,left))
    assert len(distinct)==80640
    print('Checked canonical order-six borders with a core', len(distinct))
    a = {3:1,4:880,5:275305224,6:17753889197660635632}
    for n in range(5,11):
        v = 8*b[n]*factorial(n-2)**2*a[n-2]
        if n>6:
            a[n]=v
        print('Order', n, 'with specified central layers', v)

if __name__=='__main__':
    html = (Path(sys.argv[1]).read_text() if len(sys.argv)>1 else
            urllib.request.urlopen('https://magicsquare6.net/doku.php?id=subtotals', timeout=35).read().decode())
    audit_bins(html)
    audit_borders()

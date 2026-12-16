"""Exact class expansion. From any one semimagic array, list all magic
arrays with those same unordered row sets and same unordered column sets.
Run without arguments to verify the four-by-four database and 5x5 witnesses.
"""
from collections import Counter, defaultdict
from itertools import permutations
from pathlib import Path
import json

def completions(board):
    """Yield (component, row-major tuple) for each labeled magic reordering."""
    n=len(board)
    assert n>=2 and sorted(x for row in board for x in row)==list(range(1,n*n+1))
    target=n*(n*n+1)//2
    assert all(sum(line)==target for line in (*board,*zip(*board)))
    valid=[p for p in permutations(range(n)) if sum(row[j] for row,j in zip(board,p))==target]
    neighbors={p:[] for p in valid}
    for p in valid:
        for q in valid:
            rev=tuple(p.index(j) for j in q)
            if sum(i==j for i,j in enumerate(rev))==n%2 and all(rev[j]==i for i,j in enumerate(rev)):
                neighbors[p].append(rev)
    remaining=set(valid)
    group=0
    for start in valid:
        if start not in remaining or not neighbors[start]:
            continue
        group+=1
        stack=[start]
        remaining.remove(start)
        while stack:
            p=stack.pop()
            for rev in neighbors[p]:
                q=tuple(p[j] for j in rev)
                if q in remaining:
                    remaining.remove(q)
                    stack.append(q)
                pairs=[(i,j) for i,j in enumerate(rev) if i<j]
                middle=tuple(i for i,j in enumerate(rev) if i==j)
                for order in permutations(pairs):
                    for bits in range(1<<len(pairs)):
                        left=tuple(pair[(bits>>i)&1] for i,pair in enumerate(order))
                        rows=left+middle+tuple(rev[i] for i in reversed(left))
                        cols=tuple(p[i] for i in rows)
                        yield group,tuple(board[i][j] for i in rows for j in cols)

def direct(board):
    n=len(board)
    target=n*(n*n+1)//2
    for r in permutations(range(n)):
        for c in permutations(range(n)):
            if sum(board[i][j] for i,j in zip(r,c))!=target: continue
            if sum(board[i][j] for i,j in zip(r,reversed(c)))!=target: continue
            yield tuple(board[i][j] for i in r for j in c)

def rows(a,n):
    return tuple(a[i:i+n] for i in range(0,n*n,n))

def check():
    folder=Path(__file__).resolve().parent
    path=folder.parents[3]/'magic_square_sampling_lab/magic_lab/magic4.txt'
    classes=defaultdict(set)
    for line in path.read_text().splitlines():
        a=tuple(map(int,line.split()))
        b=rows(a,4)
        key=tuple(tuple(sorted(tuple(sorted(x)) for x in t)) for t in (b,zip(*b)))
        classes[key].add(a)
    assert len(classes)==190
    groups=Counter()
    for data in classes.values():
        board=rows(min(data),4)
        out=list(completions(board))
        assert len(data)==len(out) and {a for g,a in out}==data==set(direct(board))
        groups[len(set(g for g,a in out))]+=1
    print('Order 4:',len(classes),'nonempty classes,',sum(map(len,classes.values())),'squares, classes by component count',dict(sorted(groups.items())))
    example=False
    for sample in json.loads((folder/'results.json').read_text())['witnesses']:
        edges,k,*a=sample
        board=rows(a,5)
        out=list(completions(board))
        assert len(out)==16*edges and {a for g,a in out}==set(direct(board))
        cnt=Counter(g for g,a in out)
        assert len(cnt)==k
        # Independently identify the two diagonals by their actual label sets.
        # Glue arrays sharing either diagonal and compare the component sizes.
        by_diag=defaultdict(set)
        for _,a in out:
            for diag in (a[::6],a[4:21:4]):
                by_diag[frozenset(diag)].add(a)
        unseen=set(a for g,a in out)
        runs=[]
        while unseen:
            stack=[unseen.pop()]
            seen=set(stack)
            while stack:
                a=stack.pop()
                for diag in (a[::6],a[4:21:4]):
                    fresh=by_diag[frozenset(diag)] & unseen
                    unseen-=fresh
                    seen.update(fresh)
                    stack.extend(fresh)
            runs.append(seen)
        assert {frozenset(t) for t in runs}=={frozenset(a for g,a in out if g==j) for j in cnt}
        if k==6 and board[0][1]==15:
            first=rows(out[0][1],5)
            assert first==((1,19,24,15,6),(12,14,4,22,13),(25,17,11,2,10),
                           (9,8,5,23,20),(18,7,21,3,16))
            second=tuple(first[i][j] for i in (1,2,0,3,4) for j in (0,1,3,2,4))
            assert next(g for g,b in out if b==second)!=out[0][0]
            example=True
        print('Order 5:',edges,'edges,',len(out),'squares, component sizes',sorted(cnt.values()))
    assert example
if __name__=='__main__':
    check()

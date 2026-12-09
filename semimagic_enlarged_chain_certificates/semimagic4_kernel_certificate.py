#!/usr/bin/env python3
"""Exact order-four kernel and reproducible all-pairs congestion certificate.

K = 1/4 H_three_rows + 1/4 H_three_columns + 1/2 H_three_by_three.
States are row/column orbits, all of cardinality (4!)^2. Each H is the
uniform exact conditional heat bath, with its block chosen uniformly.
The optional numerical eigenvalues are explicitly not the rigorous bound.
"""
from collections import Counter,deque
from fractions import Fraction
import hashlib
import itertools
import json
from pathlib import Path

from semimagic_enlargement4 import build,matrix,state_of

HERE=Path(__file__).resolve().parent

def rectangle3_fiber(a,rows,columns):
    values=sorted(a[4*r+c] for r in rows for c in columns)
    mask=sum(1<<(v-1) for v in values)
    row_sums=[sum(a[4*r+c]for c in columns)for r in rows]
    col_sums=[sum(a[4*r+c]for r in rows)for c in columns]
    row_options=[]
    for target in row_sums[:2]:
        options=[]
        for x,y in itertools.permutations(values,2):
            z=target-x-y
            if z<1 or z>16 or z==x or z==y or not(mask&(1<<(z-1))):continue
            options.append((x,y,z,(1<<(x-1))|(1<<(y-1))|(1<<(z-1))))
        row_options.append(options)
    result=[]
    for a0,a1,a2,ma in row_options[0]:
        for b0,b1,b2,mb in row_options[1]:
            if ma&mb:continue
            bottom=(col_sums[0]-a0-b0,col_sums[1]-a1-b1,col_sums[2]-a2-b2)
            if any(x<1 or x>16 for x in bottom)or len(set(bottom))!=3:continue
            mc=sum(1<<(x-1) for x in bottom)
            if mc!=(mask^(ma|mb)):continue
            b=list(a)
            for r,entries in zip(rows,((a0,a1,a2),(b0,b1,b2),bottom)):
                for c,x in zip(columns,entries):b[4*r+c]=x
            result.append(tuple(b))
    assert a in result and len(result)==len(set(result))
    return result

def show_fraction(value):
    return {'exact':str(value),'decimal':float(value)}

def main():
    parts,pidx,adjacent,states,sidx=build()
    count=len(states)
    assert len(parts)==392 and count==954
    triples=list(itertools.combinations(range(4),3))
    kernel=[{}for _ in states]
    fiber_hist=Counter()
    def add(i,j,weight):kernel[i][j]=kernel[i].get(j,Fraction())+weight
    for i,(p,q)in enumerate(states):
        for fixed_block in parts[p]:
            choices=[r for r in adjacent[q]if fixed_block in parts[r]]
            for r in choices:add(i,sidx[r,q],Fraction(1,16*len(choices)))
        for fixed_block in parts[q]:
            choices=[c for c in adjacent[p]if fixed_block in parts[c]]
            for c in choices:add(i,sidx[p,c],Fraction(1,16*len(choices)))
        a=matrix(parts[p],parts[q])
        for rows in triples:
            for columns in triples:
                fiber=rectangle3_fiber(a,rows,columns)
                fiber_hist[len(fiber)]+=1
                targets=[state_of(b,pidx,sidx)for b in fiber]
                assert len(targets)==len(set(targets))
                for j in targets:add(i,j,Fraction(1,32*len(fiber)))
    for i,row in enumerate(kernel):
        assert sum(row.values())==1
        for j,value in row.items():assert value==kernel[j].get(i,Fraction())
    neighbors=[sorted(j for j in row if j!=i)for i,row in enumerate(kernel)]
    degrees=list(map(len,neighbors))
    directed_load={(i,j):0 for i,row in enumerate(neighbors)for j in row}
    distance_hist=Counter()
    maximum_distance=0
    for source in range(count):
        parent=[-1]*count;distance=[-1]*count;distance[source]=0
        order=[source]
        for v in order:
            for w in neighbors[v]:
                if distance[w]<0:
                    parent[w]=v;distance[w]=distance[v]+1;order.append(w)
        assert len(order)==count
        distance_hist.update(d for d in distance if d)
        maximum_distance=max(maximum_distance,max(distance))
        # For every target t, its canonical path is the sorted-neighbor BFS
        # tree path from source to t. Add its full length to every used edge.
        subtree_weight=distance[:]
        for v in reversed(order[1:]):
            u=parent[v]
            directed_load[u,v]+=subtree_weight[v]
            subtree_weight[u]+=subtree_weight[v]
    worst_edge=max(directed_load,key=lambda e:Fraction(directed_load[e],count)/kernel[e[0]][e[1]])
    rho=Fraction(directed_load[worst_edge],count)/kernel[worst_edge[0]][worst_edge[1]]
    gap=1/rho
    minimum_transition=min(value for i,row in enumerate(kernel)for j,value in row.items()if j!=i)
    rows=[]
    for i,row in enumerate(kernel):
        for j,value in sorted(row.items()):
            rows.append(f'{i}\t{j}\t{value.numerator}\t{value.denominator}\t{directed_load.get((i,j),0)}\n')
    capacity_bytes=''.join(rows).encode()
    capacity_path=HERE/'semimagic4_kernel_capacities.tsv'
    capacity_path.write_bytes(capacity_bytes)
    partition_values=[[[v+1 for v in range(16)if block&(1<<v)]for block in p]for p in parts]
    (HERE/'semimagic4_kernel_states.json').write_text(json.dumps({'partitions':partition_values,'states':states},separators=(',',':'))+'\n')
    result={
        'order':4,'labeled_semimagic_states':549504,'quotient_states':count,'orbit_size':576,
        'kernel':'K=(H_three_rows+H_three_columns)/4+H_three_by_three/2; each conditional fiber sampled uniformly and each block chosen uniformly.',
        'full_chain':'Follow K by an independent uniform whole-row permutation and whole-column permutation. This orbit averaging commutes with K.',
        'exact_row_sums_one':True,'exact_detailed_balance':True,'connected':True,
        'nonself_undirected_edges':sum(degrees)//2,
        'degree_histogram':dict(sorted(Counter(degrees).items())),
        'three_by_three_fiber_size_histogram':dict(sorted(fiber_hist.items())),
        'canonical_path_rule':'For each source, BFS with neighbors in ascending quotient-state index; use the resulting rooted tree path to each target.',
        'ordered_pairs':count*(count-1),'diameter':maximum_distance,
        'ordered_pair_distance_histogram':dict(sorted(distance_hist.items())),
        'average_path_length':show_fraction(Fraction(sum(d*c for d,c in distance_hist.items()),count*(count-1))),
        'capacity_convention':'Directed capacity pi(i)K(i,j)=K(i,j)/954; pi is uniform.',
        'load_convention':'Integer L(i,j)=sum of full path lengths over all ordered source-target pairs whose directed canonical path uses (i,j).',
        'congestion_formula':'rho=max_(i,j) L(i,j)/(954*K(i,j)).',
        'congestion':show_fraction(rho),
        'spectral_gap_lower_bound':show_fraction(gap),
        'worst_directed_edge':list(worst_edge),
        'worst_edge_integer_load':directed_load[worst_edge],
        'worst_edge_transition':show_fraction(kernel[worst_edge[0]][worst_edge[1]]),
        'minimum_nonzero_off_diagonal_transition':show_fraction(minimum_transition),
        'capacities_tsv_columns':['from','to','K_numerator','K_denominator','integer_path_load'],
        'capacities_tsv_sha256':hashlib.sha256(capacity_bytes).hexdigest(),
        'scope':'The gap bound is a finite rigorous rational certificate for order four; no all-order connectivity or polynomial mixing claim.'
    }
    try:
        import numpy as np
        from scipy.sparse import csr_matrix
        from scipy.sparse.linalg import eigsh
        ii=[];jj=[];vv=[]
        for i,row in enumerate(kernel):
            for j,value in row.items():ii.append(i);jj.append(j);vv.append(float(value))
        mat=csr_matrix((vv,(ii,jj)),shape=(count,count))
        vals,vecs=eigsh(mat,k=5,which='LA',tol=1e-12)
        idx=np.argsort(vals)[::-1];vals=vals[idx];vecs=vecs[:,idx]
        residuals=[float(np.linalg.norm(mat@vecs[:,i]-vals[i]*vecs[:,i]))for i in range(len(vals))]
        result['numerical_spectrum_not_certificate']={'largest_eigenvalues':vals.tolist(),'approximate_gap':float(1-vals[1]),'residual_norms':residuals}
    except ImportError:
        pass
    (HERE/'semimagic4_congestion_certificate.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items()if 'histogram'not in k},indent=2))

if __name__=='__main__':main()

#!/usr/bin/env python3
"""Independently verify the saved exact kernel and explicit canonical paths.

The generator aggregates loads by BFS subtree sums. This verifier instead
walks every source-target path explicitly and compares every directed load.
Only Python's standard library and the saved certificate files are needed.
"""
from fractions import Fraction
import hashlib
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent

def main():
    summary=json.loads((HERE/'semimagic4_congestion_certificate.json').read_text())
    states=json.loads((HERE/'semimagic4_kernel_states.json').read_text())['states']
    n=len(states)
    data=(HERE/'semimagic4_kernel_capacities.tsv').read_bytes()
    assert hashlib.sha256(data).hexdigest()==summary['capacities_tsv_sha256']
    kernel=[{}for _ in range(n)]
    stored={}
    for line in data.decode().splitlines():
        i,j,num,den,load=map(int,line.split())
        assert j not in kernel[i] and num>0 and den>0
        kernel[i][j]=Fraction(num,den)
        if i!=j:stored[i,j]=load
        else:assert load==0
    for i,row in enumerate(kernel):
        assert sum(row.values())==1
        for j,value in row.items():assert value==kernel[j].get(i,Fraction())
    neighbors=[sorted(j for j in row if j!=i)for i,row in enumerate(kernel)]
    computed={edge:0 for edge in stored}
    pairs=0;length_sum=0;squared_length_sum=0;diameter=0
    for source in range(n):
        parent=[-1]*n;distance=[-1]*n;distance[source]=0
        queue=[source]
        for v in queue:
            for w in neighbors[v]:
                if distance[w]<0:distance[w]=distance[v]+1;parent[w]=v;queue.append(w)
        assert len(queue)==n
        for target in range(n):
            if target==source:continue
            length=distance[target]
            pairs+=1;length_sum+=length;squared_length_sum+=length*length;diameter=max(diameter,length)
            v=target;walked=0
            while v!=source:
                u=parent[v];computed[u,v]+=length;v=u;walked+=1
            assert walked==length
    assert computed==stored
    assert sum(computed.values())==squared_length_sum
    rho=max(Fraction(load,n)/kernel[i][j]for(i,j),load in computed.items())
    assert str(rho)==summary['congestion']['exact']
    assert str(1/rho)==summary['spectral_gap_lower_bound']['exact']
    assert pairs==summary['ordered_pairs']and diameter==summary['diameter']
    result={'validated':True,'quotient_states':n,'exact_stochasticity_and_symmetry':True,
            'all_directed_path_loads_recomputed_by_explicit_path_walks':True,
            'ordered_pairs':pairs,'diameter':diameter,'total_path_length':length_sum,
            'total_squared_path_length':squared_length_sum,'congestion':str(rho),
            'spectral_gap_lower_bound':str(1/rho),
            'numerical_eigenvalues_used':False}
    (HERE/'semimagic4_congestion_verification.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()

#!/usr/bin/env python3
"""Exact quotient graph and small-component escape checks at order four."""
import itertools
import json
from collections import Counter
from pathlib import Path

HERE=Path(__file__).resolve().parent
N=4
FULL=(1<<16)-1

def values(mask):
    return [i+1 for i in range(16) if mask&(1<<i)]

def partitions():
    blocks=[sum(1<<(v-1) for v in a) for a in itertools.combinations(range(1,17),4) if sum(a)==34]
    result=[]
    def extend(residual,prefix):
        if not residual:
            result.append(tuple(sorted(prefix)))
            return
        first=residual&-residual
        for block in blocks:
            if block&first and block&residual==block:
                extend(residual^block,prefix+[block])
    extend(FULL,[])
    return result

def matrix(p,q):
    return tuple((a&b).bit_length() for a in p for b in q)

def semimagic(a):
    return (sorted(a)==list(range(1,17))
            and all(sum(a[4*r:4*r+4])==34 for r in range(4))
            and all(sum(a[c::4])==34 for c in range(4)))

class DSU:
    def __init__(self,n):self.p=list(range(n))
    def root(self,a):
        while self.p[a]!=a:
            self.p[a]=self.p[self.p[a]]
            a=self.p[a]
        return a
    def join(self,a,b):
        a,b=self.root(a),self.root(b)
        if a!=b:self.p[b]=a
    def components(self):
        out={}
        for i in range(len(self.p)):out.setdefault(self.root(i),[]).append(i)
        return sorted(out.values(),key=lambda x:(len(x),x))

def build():
    parts=partitions();pidx={p:i for i,p in enumerate(parts)}
    adjacent=[[] for _ in parts]
    for i,p in enumerate(parts):
        for j in range(i+1,len(parts)):
            if all((a&b).bit_count()==1 for a in p for b in parts[j]):
                adjacent[i].append(j);adjacent[j].append(i)
    states=[(i,j) for i,a in enumerate(adjacent) for j in a]
    sidx={s:i for i,s in enumerate(states)}
    return parts,pidx,adjacent,states,sidx

def block_graph(parts,adjacent,states,sidx,k):
    result=DSU(len(states));sets=list(map(set,parts));edges=set()
    for fixed,a in enumerate(adjacent):
        for x,y in itertools.combinations(a,2):
            if len(sets[x]&sets[y])>=4-k:
                for u,v in ((sidx[x,fixed],sidx[y,fixed]),(sidx[fixed,x],sidx[fixed,y])):
                    result.join(u,v);edges.add(tuple(sorted((u,v))))
    return result,edges

def state_of(a,pidx,sidx):
    p=tuple(sorted(sum(1<<(v-1) for v in a[4*r:4*r+4]) for r in range(4)))
    q=tuple(sorted(sum(1<<(v-1) for v in a[c::4]) for c in range(4)))
    return sidx[pidx[p],pidx[q]]

def permute(a,rp,cp):
    return tuple(a[4*rp[r]+cp[c]] for r in range(4) for c in range(4))

def shear(a,orientation,amount):
    if orientation=='row':
        return tuple(a[4*r+(c+amount*r)%4] for r in range(4) for c in range(4))
    return tuple(a[4*((r+amount*c)%4)+c] for r in range(4) for c in range(4))

def main():
    parts,pidx,adjacent,states,sidx=build()
    graphs={k:block_graph(parts,adjacent,states,sidx,k) for k in (2,3,4)}
    three,edges=graphs[3];components=three.components();root_of={i:c for c,comp in enumerate(components) for i in comp};big=max(range(len(components)),key=lambda c:len(components[c]))
    small=[]
    for c,comp in enumerate(components):
        if c==big:continue
        item={'component':c,'states':[],'bridges_by_shear_amount':{}}
        for state in comp:
            p,q=states[state]
            a=matrix(parts[p],parts[q]);assert semimagic(a)
            item['states'].append({'state_index':state,'partition_indices':[p,q],
                                   'row_partition':[values(b)for b in parts[p]],
                                   'column_partition':[values(b)for b in parts[q]],
                                   'H_endpoint_degrees':[len(adjacent[p]),len(adjacent[q])],
                                   'representative':a})
        small.append(item)
    perms=list(itertools.permutations(range(4)))
    for item in small:
        c=item['component'];counts=Counter()
        for record in item['states']:
            a=record['representative']
            for rp in perms:
                for cp in perms:
                    original=permute(a,rp,cp)
                    for orientation in ('row','column'):
                        for amount in (1,2,3):
                            target=shear(original,orientation,amount)
                            if not semimagic(target):continue
                            target_state=state_of(target,pidx,sidx)
                            target_component=root_of[target_state]
                            if target_component==c:continue
                            counts[(amount,target_component)]+=1
                            key=str(amount)
                            item['bridges_by_shear_amount'].setdefault(key,{
                                'orientation':orientation,'amount':amount,
                                'from_state':record['state_index'],'to_state':target_state,
                                'to_component':target_component,'to_large_component':target_component==big,
                                'row_permutation':rp,'column_permutation':cp,
                                'input':original,'output':target})
        item['cross_component_shear_counts']=[{'amount':a,'target_component':c,'count':v}for(a,c),v in sorted(counts.items())]
    result={'balanced_partitions':len(parts),'H_edges':sum(map(len,adjacent))//2,
            'quotient_states':len(states),'block_component_size_histograms':{str(k):dict(sorted(Counter(map(len,g[0].components())).items()))for k,g in graphs.items()},
            'large_three_row_component':big,'small_three_row_components':small,
            'scope':'Exact order-four quotient computations only; no general mixing or connectivity claim.'}
    (HERE/'semimagic_enlargement4.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items()if k!='small_three_row_components'},indent=2))
    for item in small:
        print('component',item['component'],'states',[r['state_index']for r in item['states']],
              'Hdegrees',[r['H_endpoint_degrees']for r in item['states']],
              'shear_bridges',list(item['bridges_by_shear_amount']))
        for record in item['states']:print('representative',record['representative'])

if __name__=='__main__':main()

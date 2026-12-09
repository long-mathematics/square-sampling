#!/usr/bin/env python3
import itertools
import json
from pathlib import Path
from semimagic_enlargement4 import build,block_graph,matrix,semimagic,state_of,permute

HERE=Path(__file__).resolve().parent

def transpose(a):return tuple(a[4*c+r]for r in range(4)for c in range(4))

def rectangle_fiber(a,rows,columns):
    r0,r1=rows
    labels={a[4*r+c]for r in rows for c in columns}
    sums=[a[4*r0+c]+a[4*r1+c]for c in columns]
    target=sum(a[4*r0+c]for c in columns)
    output=[]
    def visit(j,remaining,first,second,total):
        if j==len(columns):
            if total==target:
                b=list(a)
                for c,u,v in zip(columns,first,second):b[4*r0+c]=u;b[4*r1+c]=v
                output.append(tuple(b))
            return
        for u in sorted(remaining):
            v=sums[j]-u
            if u==v or v not in remaining:continue
            if total+u>target:continue
            visit(j+1,remaining-{u,v},first+[u],second+[v],total+u)
    visit(0,labels,[],[],0)
    assert a in output and len(output)==len(set(output))
    return output

def main():
    parts,pidx,adjacent,states,sidx=build()
    graph,_=block_graph(parts,adjacent,states,sidx,3)
    comps=graph.components();which={s:c for c,comp in enumerate(comps)for s in comp};big=max(which.values())
    data=[]
    for c,comp in enumerate(comps):
        if len(comp)>2:continue
        result={'component':c,'independent_cyclic_shift_bridges':[],
                'rectangle_bridges':{},'rectangle_bridges_by_target':{}}
        for s in comp:
            p,q=states[s];a=matrix(parts[p],parts[q])
            for orientation in ('row','column'):
                oriented=a if orientation=='row' else transpose(a)
                for cp in itertools.permutations(range(4)):
                    source=permute(oriented,range(4),cp)
                    for tail in itertools.product(range(4),repeat=3):
                        shifts=(0,)+tail
                        b=tuple(source[4*r+(j+shifts[r])%4]for r in range(4)for j in range(4))
                        if orientation=='column':b=transpose(b)
                        if not semimagic(b):continue
                        t=state_of(b,pidx,sidx)
                        if which[t]!=c and not result['independent_cyclic_shift_bridges']:
                            result['independent_cyclic_shift_bridges'].append({'from_state':s,'to_state':t,'target_component':which[t],
                                'orientation':orientation,'column_order_of_oriented_input':cp,'shifts':shifts,'input':a,'output':b})
                for width in (2,3,4):
                    for rows in itertools.combinations(range(4),2):
                        for columns in itertools.combinations(range(4),width):
                            for target in rectangle_fiber(oriented,rows,columns):
                                b=target if orientation=='row'else transpose(target)
                                t=state_of(b,pidx,sidx)
                                if which[t]!=c:
                                    witness={'from_state':s,'to_state':t,'target_component':which[t],
                                        'to_large_component':which[t]==big,'orientation':orientation,'selected_rows_of_oriented_input':rows,
                                        'selected_columns_of_oriented_input':columns,'input':a,'output':b}
                                    result['rectangle_bridges'].setdefault(str(width),witness)
                                    result['rectangle_bridges_by_target'].setdefault(str(width),{}).setdefault(str(which[t]),witness)
        data.append(result)
    output={'scope':'All four small three-row/column-heatbath quotient components at order four.',
            'components':data}
    (HERE/'semimagic_enlargement_bridges.json').write_text(json.dumps(output,indent=2)+'\n')
    for d in data:print('component',d['component'],'cyclic_bridges',len(d['independent_cyclic_shift_bridges']),
        'rectangles',{w:list(x)for w,x in d['rectangle_bridges_by_target'].items()})

if __name__=='__main__':main()

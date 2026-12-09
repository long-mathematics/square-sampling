#!/usr/bin/env python3
"""Create and independently validate the compact order-five path certificate."""
import json
from pathlib import Path
from analyze import magic

HERE=Path(__file__).resolve().parent

def relative_cycles(a,b):
    permutation=dict(zip(a,b))
    seen=set()
    cycles=[]
    for value in sorted(permutation):
        if value in seen:
            continue
        cycle=[]
        x=value
        while x not in seen:
            seen.add(x)
            cycle.append(x)
            x=permutation[x]
        if len(cycle)>1:
            cycles.append(cycle)
    return cycles

def distance(a,b):
    return sum(len(c)-1 for c in relative_cycles(a,b))

def swap_values(a,uv):
    u,v=uv
    return [v if x==u else u if x==v else x for x in a]

def matrix(a):
    return [a[i:i+5] for i in range(0,25,5)]

def flat(a):
    return [x for row in a for x in row]

def validate(cert):
    states=[flat(a) for a in cert['states']]
    assert cert['order']==5 and cert['edge_count']==len(states)-1
    assert all(magic(a,5) for a in states)
    siam=[17,24,1,8,15,23,5,7,14,16,4,6,13,20,22,10,12,19,21,3,11,18,25,2,9]
    affine=[5*((i+2*j)%5)+((i+3*j)%5)+1 for i in range(5) for j in range(5)]
    assert states[0]==siam and states[-1]==affine
    for i,t in enumerate(cert['transitions']):
        a,b=states[i:i+2]
        assert t['from_state']==i and t['to_state']==i+1
        assert 1<=distance(a,b)==t['cayley_distance']<=4
        assert sum(x!=y for x,y in zip(a,b))==t['changed_cells']
        current=a
        for uv in t['transpositions_of_values']:
            current=swap_values(current,uv)
        assert current==b
        assert len(t['transpositions_of_values'])==distance(a,b)
        middle=flat(t['repair_intermediate'])
        assert sorted(middle)==list(range(1,26))
        assert distance(a,middle)==t['first_repair_leg_distance']<=2
        assert distance(middle,b)==t['second_repair_leg_distance']<=2
    return states

def main():
    states=[list(map(int,line.split())) for line in (HERE/'n5_connection_path.txt').read_text().splitlines()]
    transitions=[]
    for i,(a,b) in enumerate(zip(states,states[1:])):
        cycles=relative_cycles(a,b)
        swaps=[(c[0],x) for c in cycles for x in c[1:]]
        middle=a
        for uv in swaps[:2]:
            middle=swap_values(middle,uv)
        transitions.append({'from_state':i,'to_state':i+1,
                            'cayley_distance':distance(a,b),
                            'changed_cells':sum(x!=y for x,y in zip(a,b)),
                            'relative_value_cycles':cycles,
                            'transpositions_of_values':swaps,
                            'repair_intermediate':matrix(middle),
                            'first_repair_leg_distance':distance(a,middle),
                            'second_repair_leg_distance':distance(middle,b)})
    cert={'order':5,'target':'normal magic squares with both principal diagonals',
          'start':'standard Siamese square',
          'end':'A[i,j]=5*((i+2*j)%5)+((i+3*j)%5)+1, i,j=0,...,4',
          'edge_count':len(states)-1,'repair_radius':2,
          'states':[matrix(a) for a in states],
          'state_permutation_parities':[sum(a[i]>a[j] for i in range(25) for j in range(i+1,25))%2 for a in states],
          'transitions':transitions,
          'scope':'An explicit path between these two seeds; no claim of connectivity for all order-five magic squares.'}
    validate(cert)
    path=HERE/'n5_connection_certificate.json'
    path.write_text(json.dumps(cert,indent=2)+'\n')
    validate(json.loads(path.read_text()))
    print(json.dumps({'validated':True,'states':len(states),'edges':len(states)-1,
                      'distances':[t['cayley_distance'] for t in transitions],
                      'changed_cells':[t['changed_cells'] for t in transitions],
                      'parities':cert['state_permutation_parities']},indent=2))

if __name__=='__main__':
    main()

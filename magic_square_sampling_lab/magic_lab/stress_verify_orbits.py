#!/usr/bin/env python3
"""Verify closed symmetry orbits of the two isolated order-seven seeds."""
import hashlib
import json
from pathlib import Path
from analyze import magic

HERE=Path(__file__).resolve().parent
N=7

def orbit(a):
    result=set()
    for complement in (False,True):
        for reflection in (False,True):
            for rotation in range(4):
                b=[0]*(N*N)
                for r in range(N):
                    for c in range(N):
                        u,v=r,N-1-c if reflection else c
                        for _ in range(rotation):
                            u,v=v,N-1-u
                        b[u*N+v]=N*N+1-a[r*N+c] if complement else a[r*N+c]
                result.add(tuple(b))
    return result

def main():
    seeds={}
    orbits={}
    hashes={}
    for name in ('affine','siamese'):
        path=HERE/f'stress_n7_{name}_seed.txt'
        seed=tuple(map(int,path.read_text().split()))
        assert magic(seed,N)
        seeds[name]=seed
        hashes[name]=hashlib.sha256(path.read_bytes()).hexdigest()
        orbits[name]=orbit(seed)
        assert all(magic(a,N) for a in orbits[name])
        certificate=json.loads((HERE/f'stress_n7_{name}_independent.json').read_text())
        assert certificate['input']==list(seed)
        assert certificate['candidate_count']==32693094
        assert certificate['semimagic_neighbor_count']==certificate['magic_neighbor_count']==0
    assert not (orbits['affine']&orbits['siamese'])
    assert len(orbits['affine'])==16 and len(orbits['siamese'])==8
    result={
        'order':N,'validated':True,'symmetries':'D4 board symmetries and value complementation A -> 50-A',
        'seed_file_sha256':hashes,
        'affine_orbit_size':16,'siamese_orbit_size':8,'orbits_disjoint':True,
        'reason_closed':'Board symmetries and value complementation preserve normal magic squares and Cayley distance, so images of a distance-four-isolated square are also isolated. These symmetry moves stay in the listed finite orbits.',
        'affine_orbit':[list(a) for a in sorted(orbits['affine'])],
        'siamese_orbit':[list(a) for a in sorted(orbits['siamese'])]
    }
    (HERE/'stress_n7_symmetry_orbits.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if not k.endswith('_orbit')},indent=2))

if __name__=='__main__':
    main()

#!/usr/bin/env python3
"""Compare independently emitted abstract templates with the rank-audit set."""
from collections import Counter
import hashlib
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent

def read(path):
    return [tuple(map(int,line.split())) for line in path.read_text().splitlines() if line.strip()]

def canonical_hash(rows):
    content=''.join(' '.join(map(str,row))+'\n' for row in sorted(rows))
    return hashlib.sha256(content.encode()).hexdigest()

def main():
    reference=HERE/'distance4_templates.txt'
    independent=HERE/'stress_distance4_templates_independent.txt'
    a,b=read(reference),read(independent)
    sa,sb=set(a),set(b)
    result={
        'validated':sa==sb and len(a)==len(sa) and len(b)==len(sb),
        'reference_file':reference.name,'independent_file':independent.name,
        'reference_count':len(a),'independent_count':len(b),
        'reference_duplicates':len(a)-len(sa),'independent_duplicates':len(b)-len(sb),
        'missing_from_independent':len(sa-sb),'extra_in_independent':len(sb-sa),
        'reference_file_sha256':hashlib.sha256(reference.read_bytes()).hexdigest(),
        'independent_file_sha256':hashlib.sha256(independent.read_bytes()).hexdigest(),
        'reference_canonical_sha256':canonical_hash(a),
        'independent_canonical_sha256':canonical_hash(b),
        'case_counts':[{'rows':k[0],'columns':k[1],'support_size':k[2],'cayley_distance':k[3],'count':v}
                       for k,v in sorted(Counter(row[:4] for row in b).items())],
        'independence':'Standalone C++ enumerator uses direct subsets, permutations, cycle counting, and std::set_difference; it does not include magic_trade_graph.hpp or reuse its catalogue.'
    }
    (HERE/'stress_distance4_template_comparison.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='case_counts'},indent=2))
    if not result['validated']:
        raise SystemExit('Template sets differ or contain duplicates.')

if __name__=='__main__':
    main()

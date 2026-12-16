"""Regenerate the order-five graph and compare both component computations."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import sys

with TemporaryDirectory() as tmp:
    folder = Path(tmp)
    for name in ('five', 'graph', 'incidence'):
        run(['g++', '-std=c++20', '-O3', '-march=native', '-Wall', '-Wextra',
             name+'.cpp', '-o', folder/name], check=True)
    files = [folder/('p'+str(i)) for i in range(16)]

    def shard(i):
        # The last shard runs to exhaustion even if the partition count changes.
        first = i*202854 + 1
        last = 0 if i == 15 else (i+1)*202854
        run([folder/'five', str(first), str(last), files[i]], check=True)

    with ThreadPoolExecutor(max_workers=int(sys.argv[1])) as pool:
        list(pool.map(shard, range(16)))
    order = sorted(files)
    result = run([folder/'graph', *order], check=True, text=True, capture_output=True)
    print(result.stdout, end='', flush=True)
    assert result.stdout == Path('five.txt').read_text()
    run([folder/'incidence', *order], check=True)

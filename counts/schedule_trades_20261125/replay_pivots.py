"""Prepare native graphs and expected certificates for a separate C++ verifier."""
import csv
import json
import gzip
import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from catalogue import adjacency
from decompose import here, source
from extensions import encode


def table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def replay(executable, with_deck=False):
    graphs = (source / 'srg1029_affine_80.g6').read_bytes().splitlines()
    schedules = json.loads((here / 'new_starters.json').read_text())
    representatives = {}
    for r in table(here / 'placements.tsv'):
        representatives.setdefault(int(r['class']), r)
    for i in sorted(representatives):
        r = representatives[i]
        graph = adjacency(schedules[int(r['schedule'])-1], tuple(map(int,r['assignment'])))
        graphs.append(encode(graph).strip())
    assert len(graphs) == 134
    expected = {}
    for r in table(source / 'pivot_certificates.tsv'):
        i,q,v,k = map(int,(r[key] for key in ('class','old_vertex','witness_vertex','odd_5_sets_through_pair')))
        expected[i,q] = v,k
    for r in table(here / 'pivot_witnesses.tsv'):
        i,q,v,k = map(int,(r[key] for key in ('class','pivot','witness','four_cliques')))
        if r['series'] == 'new':
            i += 80
            assert (i,q) not in expected
        else:
            assert r['series'] == 'old' and (i,q) in expected
        expected[i,q] = v,k
    with TemporaryDirectory() as directory:
        p = Path(directory)
        (p/'graphs.g6').write_bytes(b'\n'.join(graphs)+b'\n')
        (p/'pivots.txt').write_text(''.join(f'{i} {q} {v} {k}\n' for (i,q),(v,k) in sorted(expected.items())))
        args=[executable,p/'graphs.g6',p/'pivots.txt']
        if with_deck:
            with gzip.open(here/'graphs'/'all_1134_1029.g6.gz','rb') as records:
                with subprocess.Popen(args+['--deck'],stdin=subprocess.PIPE) as process:
                    shutil.copyfileobj(records,process.stdin)
                    process.stdin.close()
                    if process.wait():raise RuntimeError("Failed graph6 deck audit")
        else:
            subprocess.run(args,check=True)


if __name__ == '__main__':
    replay(sys.argv[1],sys.argv[2:]==['--deck'])

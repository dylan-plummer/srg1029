"""Export the 54 new affine seed graphs (one per class of placements.tsv, in class order) as graph6."""
import csv
import json
from catalogue import adjacency
from decompose import here
from extensions import encode


def main():
    starters = json.loads((here / 'new_starters.json').read_text())
    reps = {}
    for row in csv.DictReader((here / 'placements.tsv').open(), delimiter='\t'):
        reps.setdefault(int(row['class']), row)
    assert sorted(reps) == list(range(1, 55))
    with (here / 'graphs' / 'srg1029_affine_new54.g6').open('wb') as out:
        for c in sorted(reps):
            r = reps[c]
            A = adjacency(starters[int(r['schedule']) - 1], tuple(map(int, r['assignment'])))
            out.write(encode(A))
    print('wrote 54 seed graphs')


if __name__ == '__main__':
    main()

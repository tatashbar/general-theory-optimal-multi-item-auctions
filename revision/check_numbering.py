"""Compare a compiled paper with the release source snapshot hashes.

The snapshots describe code as released. They do not validate the mathematics.
Run with --aux path/to/paper.aux after a fresh pdflatex build to test fresh labels.
The default label file is the extracted subset stored with the revision.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
if not __debug__:
    raise RuntimeError("Run without -O")


def parsed(s):
    entries = {}
    for types in ('theorem|proposition|lemma|corollary','equation|align'):
      for m in re.finditer(r'\\begin\{('+types+r')\}.*?\\end\{\1\}',s,re.S):
        tag = {'theorem':'thm','proposition':'prop','corollary':'cor','lemma':'lem'}.get(m[1],'eq')
        labels = re.findall(r'\\label\{('+tag+r':[^}]+)\}',m[0])
        assert len(labels)==1,(tag,labels)
        assert labels[0] not in entries
        entries[labels[0]]=hashlib.sha256(m[0].encode()).hexdigest()
    return entries


def counter(s):
    rows = re.findall(r'\\newlabel\{((?:thm|lem|prop|cor|eq):[^}]+)\}\{\{(?:\{)?([0-9E.]+)\}',s)
    assert len(dict(rows))==len(rows)
    return dict(rows)


if __name__ == '__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--aux',type=Path)
    args=p.parse_args()
    source=next((BASE/'paper').glob('*.tex')).read_text()
    entries=parsed(source)
    numbers=counter((args.aux or (HERE/'compiled_labels.txt')).read_text())
    assert set(entries)==set(numbers)
    versions=json.loads((HERE/'versions.json').read_text())
    names={'thm':'T','prop':'P','lem':'L','cor':'C','eq':'E'}
    old=set()
    for ver,data in versions.items():
        expected=data['numbers']
        assert set(expected)==set(data['hashes'])
        for name,number in expected.items():
            assert numbers[name]==number,(ver,name,number,numbers[name])
            if name=='prop:excl' and ver=='v1.0':
                # Original inclusion was strengthened to equality by v1.1.
                altered=source.replace(r'\ =\ [0,a]^m .',r'\ \supseteq\ [0,a]^m .')
                assert parsed(altered)[name]==data['hashes'][name]
            else:
                assert entries[name]==data['hashes'][name],(ver,name)
            if ver not in ('v1.3','v1.4') and not name.startswith('eq:'):
                old.add(names[name.split(':')[0]]+number)
        eq=sum(k.startswith('eq:') for k in expected)
        print(ver, len(expected)-eq, 'statement numbers and', eq, 'equation numbers preserved')
    assert len(old)==44
    with (HERE/'Scope.csv').open() as fp:
        table=list(csv.DictReader(fp))
    assert len(table)==44 and {row['Statement'] for row in table}==old
    for row in table:
        code={'Modified':'M','As stated':'S','Uniform only':'U'}[row['Status']]
        assert ' & '.join([row['Statement'],code,row['Formula or reason (LaTeX)']]) in source
    for group,n in (('thm',16),('lem',18),('prop',16),('cor',12)):
        assert sorted(int(v) for k,v in numbers.items() if k.startswith(group+':'))==list(range(1,n+1))
    assert len(entries)==82
    # Appendix F: one counter for 138 statements and 83 tagged equations
    kinds=re.findall(r'\\begin\{f(theorem|lemma|corollary)\}',source)
    assert len(kinds)==138
    assert re.findall(r'\\tag\{F\.(\d+)\}',source)==[str(i) for i in range(1,86) if i not in (64,65)]
    print("Appendix F: 138 statements and equations (F.1) to (F.85) without (F.64) and (F.65)")
    # Appendix G: one counter for 19 statements and 10 tagged equations
    kinds=re.findall(r'\\begin\{g(theorem|lemma|proposition|corollary)\}',source)
    assert len(kinds)==19
    assert re.findall(r'\\tag\{G\.(\d+)\}',source)==[str(i) for i in range(1,11)]
    print("Appendix G: 19 statements and equations (G.1) to (G.10)")
    print("All 44 scope entries match. The current paper has 62 results and 20 tagged equations outside Appendices F and G.")

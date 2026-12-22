"""Index the complete extracted v1.3 source tree. This is a structural check."""
from pathlib import Path
import re,sys,ast,hashlib,csv
root=Path(sys.argv[1]).resolve()
here=Path(__file__).resolve().parent
src=next((root/'paper').glob('*.tex')).read_text()
pattern=r'\\begin\{(theorem|lemma|proposition|corollary)\}'
beg=list(re.finditer(pattern,src));assert len(beg)==287
labels=set(re.findall(r'\\label\{([^}]+)\}',src))
with (here/'source_results.csv').open('w',encoding='utf-8',newline='') as f:
 w=csv.writer(f);w.writerow(['number','kind','line','heading in source','label','references in statement and following block'])
 for j,M in enumerate(beg):
    body=src[M.end():(beg[j+1].start() if j+1<len(beg) else src.index(r'\subsection{Proof audit and outstanding questions}',M.end()))]
    s=body.split(r'\end{'+M[1]+'}')[0]
    heading=re.search(r'^\[([^\]]+)\]',s);label=re.search(r'\\label\{(.*?)\}',s)
    refs=sorted(set(re.findall(r'\\(?:eq)?ref\{(.*?)\}',body)))
    w.writerow([j+1,M[1],1+src.count('\n',0,M.start()),' '.join(heading[1].split()) if heading else '',label[1] if label else '',' '.join(refs)])
count=0;py=0
with (here/'source_inventory.tsv').open('w',encoding='utf-8') as f:
 f.write('relative path\tbytes\tSHA256\tPython functions and classes\n')
 for p in sorted(root.rglob('*')):
    if not p.is_file() or '__pycache__' in p.parts or '.git' in p.parts:continue
    data=p.read_bytes();defs=''
    if p.suffix=='.py':
        tree=ast.parse(data);py+=1
        defs=' '.join(k.name for k in ast.walk(tree) if isinstance(k,(ast.ClassDef,ast.FunctionDef)))
    f.write(f'{p.relative_to(root)}\t{len(data)}\t{hashlib.sha256(data).hexdigest()}\t{defs}\n');count+=1
print(len(beg),'numbered statements',src.count(r'\begin{proof}'),'proof environments',count,'files',py,'parsed Python sources')

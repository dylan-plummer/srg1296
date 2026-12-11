"""Identify the permutation groups verified independently from the ten graph6 files."""
from pathlib import Path
import json,subprocess,sys
D=Path(__file__).resolve().parent
ev=json.loads((D/'four_cliques.json').read_text())
cmd=[];names=[]
for name,r in ev.items():
    gen=','.join('PermList('+str([i+1 for i in s])+')' for s in r['generators'])
    names.append(name);cmd+=['g:=Group('+gen+');;', 'Print(IdGroup(g),"|",StructureDescription(g),"\\n");']
proc=subprocess.run([Path(sys.executable).with_name('gap'),'-q','-b'],input='\n'.join(cmd+['QUIT;']),text=True,capture_output=True,check=True)
assert 'Error' not in proc.stdout+proc.stderr
out={}
for name,line in zip(names,proc.stdout.strip().splitlines(),strict=True):
    idx,description=line.split('|');out[name]={'id':json.loads(idx),'description':description}
    print(name,idx,description)
(D/'groups.json').write_text(json.dumps(out,indent=2)+'\n')

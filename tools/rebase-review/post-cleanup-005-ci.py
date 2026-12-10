#!/usr/bin/env python3
from pathlib import Path
import copy, re, subprocess, yaml
p=Path('.github/workflows/opencl-experimental-native-isai.yml')
original=p.read_text(); w=yaml.safe_load(original); steps=w['jobs']['native']['steps']
assert len(steps)==68 and sum('run' in s for s in steps)==66
assert all('run' not in s or '\x24{{' not in s['run'] for s in steps)
root=Path('tools/ci/opencl'); assert not root.exists();root.mkdir(parents=True)
groups=[(1,2,'prepare'),(3,17,'isai'),(18,21,'block-primitives'),(22,32,'adaptive-pilot'),(33,39,'adaptive-retention'),(40,46,'block-factors'),(47,58,'benchmark-composition'),(59,66,'tns-fsai')]
commands={}
for first,last,name in groups:
    script=root/(name+'.sh')
    body='#!/usr/bin/env bash\n# One original CI step per invocation; preserves independent shell state.\ncase "'+'$'+'{1:-}" in\n'
    for i in range(first,last+1):
        code=steps[i]['run'];assert code.endswith('\n')
        assert not re.search(r'\$[0-9@*#]|\$\{[0-9@*#]|BASH_SOURCE',code)
        body+=f'{i:02d}) # {steps[i]["name"]}\nshift\n'+code+';;\n'
        commands[i]=f'bash --noprofile --norc -e -o pipefail {script} {i:02d}'
    body+='*) echo "unknown qualification step" >&2; exit 2;;\nesac\n'
    script.write_text(body);subprocess.run(['bash','-n',str(script)],check=True)
assert len(commands)==66
lines=original.splitlines(keepends=True); new=[];i=0;number=0
while i<len(lines):
    if lines[i]=='        run: |\n':
        number+=1;assert number in commands
        j=i+1
        while j<len(lines) and (not lines[j].strip() or lines[j].startswith('          ')):j+=1
        reconstructed=''.join(l[10:] if l.startswith('          ') else l for l in lines[i+1:j]).rstrip('\n')+'\n'
        assert reconstructed==steps[number]['run'],(number,steps[number]['name'])
        new.append('        run: '+commands[number]+'\n');i=j
    else:new.append(lines[i]);i+=1
assert number==66
text=''.join(new)
expected=copy.deepcopy(w)
for i in commands:expected['jobs']['native']['steps'][i]['run']=commands[i]
assert yaml.safe_load(text)==expected
p.write_text(text)
core={'opencl-native','opencl-fp32-smoke','opencl-distribution'}
for name in sorted(core|{'opencl-experimental-native-isai'}):
    q=Path('.github/workflows')/(name+'.yml');s=q.read_text()
    m=re.search(r'^    branches: \[([^\n]+)\]$',s,re.M);assert m
    old=m.group(1).split(', ')
    if name in core:
        branches=['develop','main','master','feature/opencl-*','feature/native-cpu-policy-validation','opencl-*','upstream/opencl-*','upstream/sell-fp64-opt-in']
    else:branches=['opencl-experimental-v9-v15','feature/opencl-*']
    from fnmatch import fnmatchcase
    assert all(any(fnmatchcase(x,b) for b in branches) for x in old),(name,old)
    s=s[:m.start()]+ '    branches: ['+', '.join("'"+b+"'" for b in branches)+']'+s[m.end():]
    if name in core:
        start=s.index('  pull_request:\n');end=s.index('  workflow_dispatch:',start)
        paths=s[start+len('  pull_request:\n'):end];assert paths.startswith('    paths:\n')
        s=s[:start]+paths+s[start:]
    else:
        anchor="      - '.github/workflows/opencl-experimental-native-isai.yml'\n"
        assert s.count(anchor)==2;s=s.replace(anchor,"      - 'tools/ci/opencl/**'\n"+anchor,1)
    q.write_text(s)
refs={'actions/checkout@v4':'actions/checkout@11d5960a326750d5838078e36cf38b85af677262 # v4',
      'actions/upload-artifact@v4':'actions/upload-artifact@ea165f8d65b6e75b540449e92b4886f43607fa02 # v4',
      'actions/setup-python@v5':'actions/setup-python@a26af69be951a213d495a4c3e4e4022e16d87065 # v5'}
changed=subprocess.check_output(['git','diff','--name-only','9191db1ce9bc0775963acfd06074dc3950c524ac','--','.github/workflows'],text=True).splitlines()
assert len(changed)==12
for name in changed:
    q=Path(name);s=q.read_text()
    for old,newref in refs.items():s=s.replace('uses: '+old+'\n','uses: '+newref+'\n')
    d=yaml.safe_load(s);assert isinstance(d,dict)
    assert all(re.fullmatch(r'actions/[^@]+@[0-9a-f]{40}',step['uses']) for job in d['jobs'].values() for step in job['steps'] if 'uses' in step)
    q.write_text(s)
print('PASS: all 66 original shell bodies preserved, 8 scripts syntax checked, all 12 changed workflows pinned')
p=Path('.github/workflows/opencl-distribution.yml');s=p.read_text();old='''          expected -= historical
          missing = sorted(expected - names)
          assert not missing, missing
          print(f'PASS: all {len(expected)} OpenCL distribution files present; {len(historical)} historical research files retained in Git only')''';new='''          ci_scripts = {p for p in tracked if p.startswith('tools/ci/opencl/')}
          assert ci_scripts == {'tools/ci/opencl/'+name+'.sh' for name in (
              'prepare','isai','block-primitives','adaptive-pilot','adaptive-retention',
              'block-factors','benchmark-composition','tns-fsai')}, ci_scripts
          assert ci_scripts <= expected, ci_scripts - expected
          assert not ci_scripts & names, sorted(ci_scripts & names)
          expected -= historical | ci_scripts
          missing = sorted(expected - names)
          assert not missing, missing
          print(f'PASS: all {len(expected)} OpenCL distribution files present; {len(historical)} historical research files and {len(ci_scripts)} checkout-only CI scripts retained in Git only')''';assert s.count(old)==1;p.write_text(s.replace(old,new))

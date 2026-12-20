"""Keep real sector numbers (the service returns a code 1751 for some stars) and the pre-registered controls only.
usage: select.py <data_dir> <dir with 2105.13274v1.txt>"""
import json,sys,re,collections
D,R=sys.argv[1:3]
t=json.load(open(D+'/targets.json'));c=json.load(open(D+'/controls.json'))
print(collections.Counter(s for x in t for s in x['sectors'] if s>130).most_common(8))
for x in t: x['sectors']=[s for s in x['sectors'] if s<=130]
txt=open(R+'/2105.13274v1.txt',encoding='utf8').read()
ok={m[1] for m in re.finditer(r'^\s*4\.[13]\.\d+\s+TIC\s+(\d+)',txt,re.M)}
print('sections 4.1+4.3',len(ok),'in table',len(ok&set(c)),'not used',sorted(set(c)-ok))
c={k:[s for s in v if s<=130] for k,v in c.items() if k in ok}
json.dump(t,open(D+'/targets.json','w'),indent=0);json.dump(c,open(D+'/controls.json','w'))
print('target files',sum(len(x['sectors']) for x in t),'stars',sum(bool(x['sectors']) for x in t),'cool',sum(bool(x['sectors']) and x['cool'] for x in t),'>=2 sectors',sum(len(x['sectors'])>1 for x in t),'max',max(max(x['sectors'],default=0) for x in t),'control files',sum(map(len,c.values())))

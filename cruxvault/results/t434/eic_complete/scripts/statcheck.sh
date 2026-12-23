python3 - "$1" <<'PY'
import csv,os,sys,collections
r=csv.DictReader(open(sys.argv[1]),delimiter='\t')
c=collections.Counter(); bad=[]
for x in r:
    p=x['counts_path'].split(':',1)[1]
    ok=os.path.exists(p); c[(x['in_eic'],ok)]+=1
    if not ok: bad.append(x['measurement_id'])
print(dict(c)); print('MISSING',bad[:50])
PY

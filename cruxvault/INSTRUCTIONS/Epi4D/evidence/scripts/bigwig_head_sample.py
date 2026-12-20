import gzip, random, sys, time, urllib.request, csv
src, out = sys.argv[1], sys.argv[2]
rows = list(csv.DictReader(gzip.open(src, 'rt'), delimiter='\t'))
random.seed(20261220)
s = random.sample(rows, 400)
with open(out, 'w') as f:
    f.write('exp_id\tassay\tband\tkept\tstatus\tbytes\tlast_modified\n')
    for r in s:
        u = 'https://chip-atlas.dbcls.jp/data/hg38/eachData/bw/' + r['exp_id'] + '.bw'
        req = urllib.request.Request(u, method='HEAD', headers={'User-Agent': 'research-client/1.0'})
        try:
            with urllib.request.urlopen(req, timeout=30) as h:
                st, b, lm = h.status, h.headers.get('Content-Length', ''), h.headers.get('Last-Modified', '')
        except Exception as e:
            st, b, lm = 'ERR:' + type(e).__name__, '', ''
        f.write('\t'.join([r['exp_id'], r['assay'], r['band'], r['kept'], str(st), b, lm]) + '\n'); f.flush()
        time.sleep(0.3)

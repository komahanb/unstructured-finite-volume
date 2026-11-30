"""Compares two runs' records kind by kind: every record of the old run must appear unchanged in the new,
the setup record excepted for the entries the new program adds; new kinds are listed."""
import json, sys
def recs(p):
    out = {}
    for line in open(p):
        r = json.loads(line)
        out.setdefault(r.get('record'), []).append(r)
    return out
a, b = recs(sys.argv[1]), recs(sys.argv[2])
added = set(sys.argv[3].split(',')) if len(sys.argv) > 3 else set()
for kind in a:
    ra, rb = a[kind], b.get(kind, [])
    if kind == 'setup':
        ra = [{k: v for k, v in r.items()} for r in ra]
        rb = [{k: v for k, v in r.items() if k not in added} for r in rb]
    same = ra == rb
    if not same and len(ra) == len(rb):
        diffs = []
        for x, y in zip(ra, rb):
            for k in set(x) | set(y):
                if x.get(k) != y.get(k):
                    diffs.append(k)
        print('%-12s %3d records  DIFFER in %s' % (kind, len(ra), sorted(set(diffs))[:12]))
    else:
        print('%-12s %3d records  %s' % (kind, len(ra), 'identical' if same else 'DIFFER (count %d vs %d)' % (len(ra), len(rb))))
print('new kinds:', sorted(set(b) - set(a)))

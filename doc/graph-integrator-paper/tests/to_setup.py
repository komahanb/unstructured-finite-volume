"""Write setup.txt from a service-style JSON setup: keys starting with '_' dropped, points as
'c1 c2, c1 c2, ...' (a point a group, its coordinates separated by spaces), overrides as name=value."""
import sys, json
src, out = sys.argv[1], sys.argv[2]
d = json.load(open(src)) if src != '-' else {}
for kv in sys.argv[3:]:
    k, v = kv.split('=', 1)
    try: d[k] = json.loads(v)
    except json.JSONDecodeError: d[k] = v
def text(v):
    if isinstance(v, list):
        return ', '.join(' '.join(str(c) for c in (p if isinstance(p, list) else [p])) for p in v)
    return str(v)
with open(out, 'w') as f:
    for k, v in d.items():
        if not k.startswith('_'): f.write(f"{k} = {text(v)}\n")
print(open(out).read(), end='')

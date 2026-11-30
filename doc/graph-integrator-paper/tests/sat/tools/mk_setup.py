"""Write a setup.txt from a base setup with entries replaced or added: key=value, underscores in values are spaces."""
import sys
src, dst, kv = sys.argv[1], sys.argv[2], {}
for a in sys.argv[3:]:
    k, v = a.split('=', 1)
    kv[k] = v.replace('_', ' ') if k not in ('study',) else v
out, assigned = [], set()
for line in open(src).read().splitlines():
    k = line.split('=')[0].strip()
    if k in kv:
        line = f'{k} = {kv[k]}'
        assigned.add(k)
    out.append(line)
out += [f'{k} = {v}' for k, v in kv.items() if k not in assigned]
open(dst, 'w').write('\n'.join(out) + '\n')

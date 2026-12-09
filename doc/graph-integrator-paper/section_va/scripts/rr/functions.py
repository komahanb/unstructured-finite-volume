import json, sys
# functions.py run.jsonl ... : per maneuver, the aggregate, the largest failure index, the least mean thrust
for path in sys.argv[1:]:
    for l in open(path):
        r = json.loads(l)
        if r['record'] == 'functions':
            print(f"{path.split('/')[-2]:22s} {r['scenario'][:12]:12s} ks {r['ks']:.6f} peak {r['peak']:.6f} least thrust {min(r['thrust']):.3f} mass {r['mass']:.6f}")

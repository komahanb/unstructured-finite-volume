"""The reference model in the program's configuration (hart_beam_model.program) at the fan plot's speeds: each mode in
rad/s and per revolution of the run's own speed, with the mass moments and with the radii of gyration.

    python3 -I hart_fan_reference.py hart_reference.json hart_fan_reference.json
"""
import json, sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hart_beam_model as hb
st = json.load(open(sys.argv[1]))['hart2']['structure']
out = {}
for radii in (False, True):
    tag = 'radii' if radii else 'moments'
    for frac in (0.2, 0.4, 0.6, 0.8, 1.0, 1.1):
        speed = round(109.0 * frac, 4)
        res = hb.program(st, radii=radii, Omega=speed)
        out['%s %.4g' % (tag, speed)] = {n: f * speed for n, f in res.items()}
        print('%-7s %6.4g rad/s: ' % (tag, speed) + ', '.join('%s %.5f' % (n, f) for n, f in list(res.items())[:8]),
              flush=True)
json.dump(out, open(sys.argv[2], 'w'), indent=1)

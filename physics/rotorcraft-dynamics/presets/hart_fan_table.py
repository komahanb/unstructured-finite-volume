"""The fan of HART-II's blade: the program's modes at each speed against the reference model's (mass moments), by
name; and the data of the fan plot as JSON. RUNS has one directory a speed, each with the modes.json that
fan_reference/extract_natural_frequencies.py wrote from its ringing record (hart2_in_vacuo_setup.txt at the speed).

    python3 -I hart_fan_table.py hart_fan_reference.json RUNS hart_fan.json > hart_fan.txt
"""
import json, os, sys
S = sys.argv[2]
ref = json.load(open(sys.argv[1]))
runs = [('hart_fan_020', 21.8), ('hart_fan_040', 43.6), ('hart_fan_060', 65.4), ('hart_fan_080', 87.2),
        ('hart_100', 109.0), ('hart_fan_110', 119.9)]
data = {'speeds': [], 'program': {}, 'model': {}, 'nominal': 109.0}
largest = 0.0
for run, speed in runs:
    out = json.load(open(os.path.join(S, run, 'modes.json')))[0]
    model = ref['moments %.4g' % speed]
    data['speeds'].append(speed)
    line = []
    for m in out['modes']:
        name, w = m['name'], m['omega']
        if w / 109.0 > 6.0:
            continue
        data['program'].setdefault(name, []).append([speed, w])
        if name in model:
            d = 100 * (w / model[name] - 1)
            largest = max(largest, abs(d))
            line.append('%s %.3f (%+.3f%%)' % (name, w / 109.0, d))
        else:
            line.append('%s %.3f (no model mode of this name)' % (name, w / 109.0))
    for name, w in model.items():
        if w / 109.0 <= 6.0:
            data['model'].setdefault(name, []).append([speed, w])
    print('%6.1f rad/s: ' % speed + ', '.join(line))
print('the largest difference from the model among the modes below 6 per revolution of 109.0 rad/s: %.3f%%' % largest)
json.dump(data, open(sys.argv[3], 'w'), indent=1)

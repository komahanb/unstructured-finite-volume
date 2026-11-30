"""The benchmark's setup for rotorcraft_dynamics at one speed: one flexible beam at azimuth 0, clamped at the
shaft, the strip of 0.1 m by 0.01 m and 2 m of aluminium, no air, no gravity, kicked so that it rings.
    python3 -I write_benchmark_setup.py ratio revolutions steps [kick] > setup.txt"""
import sys
ratio, revs, steps = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
perturbation = sys.argv[4] if len(sys.argv) > 4 else '1e-4'
nu = 0.43819855358316917
lines = {
    'blade_0': 'beam', 'method_0': 'isogeometric', 'degree_0': '0',
    'blade_90': 'rigid', 'blade_180': 'rigid', 'blade_270': 'rigid',
    'laws': 'generated', 'span_points': '33', 'thickness': '0.01', 'chord': '0.1',
    'root': '0.0', 'tip': '2.0',
    'speed': repr(round(ratio * 109.12, 10)), 'gravity': '0.0',
    'hover': 'yes', 'collective': 'no', 'longitudinal': 'no', 'lateral': 'no', 'custom': 'no',
    'intervals': 'bdf 2 %d %d' % (revs, steps), 'kick': perturbation,
    'density': '2700.0', 'modulus': '70000000000.0', 'poisson': repr(nu),
    'aerodynamics': 'lift_coefficient', 'lift_coefficient': '0.0',
    'strips': '1', 'monitors': 'no',
}
for k, v in lines.items():
    print('%s = %s' % (k, v))

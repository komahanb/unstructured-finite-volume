"""Figure 2's specs and the page's strings for the weighted run, from finish_005's JSON."""
import sys, json
S = sys.argv[1]; info = json.load(open(sys.argv[2]))
ref05 = [x / 100 for x in [20.00]*11 + [19.29,18.29,17.29,16.29,15.37,14.59,13.88,13.23,12.64,12.10,11.60,11.14,10.70,10.30,9.92,9.55,9.20,8.87,8.54,8.23,7.91]]
p05 = json.load(open(f'{S}/tests/rotor/aero_rate_0.05/design.json'))['chord']
specs = [{'label': 'uniform blade | 12.1 cm', 'cls': 'pu', 'chord': [0.121] * 32},
         {'label': '0.005 kg/W | program and reference', 'cls': 'pp', 'chord': info['chord'], 'overlay': info['ref_chord']},
         {'label': '0.05 kg/W | program and reference', 'cls': 'pp', 'chord': p05, 'overlay': ref05}]
json.dump(specs, open(f'{S}/gp/figs/planform_specs.json', 'w'))
fill = json.load(open(f'{S}/gp/fill.json', encoding='utf-8'))
c = info['chord']; P0 = 13127.3855
conv = info['ended'] == 'tolerance'
pill = '<span class="pill ok">converged</span>' if conv else '<span class="pill part">at its cap</span>'
fill['ROW_005'] = (f'<tr><td>\\(r_P = 0.005\\) kg/W, the physical weighting</td><td class="num">power {info["power"]:.3f} W '
                   f'({100 * (info["power"] / P0 - 1):+.2f}%), J/T<sub>rev</sub> {info["J_prog"]:.4f} kg</td>'
                   f'<td class="num">stress-blind, J/T<sub>rev</sub> {info["J_ref"]:.4f} kg</td>'
                   f'<td class="num">program ≥ reference {pill}</td></tr>')
open(f'{S}/gp/final_info.txt', 'w').write(json.dumps({k: info[k] for k in ('ended', 'mu_ks', 'mu_thrust', 'thrust', 'power', 'J_prog', 'J_ref', 'max_dc', 'max_dc_outboard', 't_min', 't_max', 'ks', 'peak')}, indent=1))
json.dump(fill, open(f'{S}/gp/fill.json', 'w', encoding='utf-8'), ensure_ascii=False)
print('specs and row written; the finding is written by hand from final_info.txt')

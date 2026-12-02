"""Page v52 of the rotorcraft page (artifact 66hxo7cbsbL6m3eXBFrhYY), from the live page of v51 (version 60): the hub
receives the air's loads.

- Set up records the declaration of the program installed on 2026-12-02 at 11:49:28 EST, the build of commit 29dc3c1,
  which declares the same entries as the program of v51. The two presets of HART-II are the setups the service wrote
  with the monitors on, and their notes say what the shaft, the airframe and the drivers receive.
- The caption of the blade element in Set up says that with the monitors on the shaft, the airframe and the drivers
  receive its loads, and that in a scenario that moves the swashplate the load turns with the caps' pitch.
- The HART-II tab: its overview, Section 5 and what the study suggests state the closure of the hub's loads, the
  monitors against the prediction from a run made before it, the acceptance numbers corrected, and the defect that
  remains, the load turning with the cap's pitch. Its numbers are read from presets/hart_checks.txt.
- The recorded run of the blade element (Results) is service run 20261202-120704-5eb684 of the same setup by the
  program of 29dc3c1, its records as the service's run_results gives them (service_results.py), so that its shaft
  bears the air; the versions table, the Results header and the note on versions name it.

    python3 -I -B build_page_v52.py <live page> <out page> <describe.json> <installed> <commit> <recorded run> \
        <recorded results.json>
"""
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import build_page_v51 as v51  # noqa: E402  (its helpers: once, esc, blob, signed, sci, setup_values, check_preset)

once, esc, blob = v51.once, v51.esc, v51.blob
OLD_INSTALLED = '2026-12-02 10:06:05 EST'
OLD_COMMIT = '0ba7b08'
RECORDED_BEFORE = '20261130-004612-59553a'


def section(t, head):
    return t.split('== ' + head, 1)[1].split('\n== ', 1)[0]


def monitors(part):
    """Each monitor's line of a run's part of hart_checks.txt: its least, the least's azimuth, its mean, its greatest and
    the greatest's azimuth."""
    out = {}
    for name in ('shaft torque', 'shaft power', 'shaft force z', 'airframe force z', "drivers' power"):
        line = [s for s in part.splitlines() if s.strip().startswith(name)]
        assert len(line) == 1, name
        f = line[0].split()
        out[name] = {'least': float(f[-5]), 'mean': float(f[-3]), 'greatest': float(f[-2])}
    return out


def checks():
    """The presets' runs with their monitors, the prediction and the runs before the closure (hart_checks.txt)."""
    t = v51.read('hart_checks.txt')
    c = {}
    p = section(t, 'the presets, four beams')
    for key, file in (('dlr', 'hart2_rotor_setup.txt'), ('radii', 'hart2_rotor_radii_setup.txt')):
        part = p.split(file + ', service run ', 1)[1].split('\n\n', 1)[0]
        assert 'its setup.txt is the committed file, byte for byte' in part, file
        m = re.match(r'(\d{8}-\d{6}-\w+), ([\d.]+) s, the program installed ([\d-]+ [\d:]+ EST):', part)
        c['run_' + key], c['seconds_' + key], c['installed_' + key] = m.group(1), float(m.group(2)), m.group(3)
        c['T_' + key] = [float(x) for x in re.search(r'mean thrust of each flexible beam, N +(.*)', part).group(1).split()]
        c['P_' + key] = [float(x) for x in re.search(r'mean power of each flexible beam, W +(.*)', part).group(1).split()]
        assert len(set(c['T_' + key])) == 1 and len(set(c['P_' + key])) == 1, key
        c['mon_' + key] = monitors(part)
    q = section(t, 'the loads the air gives the hub, predicted')
    c['run_before'] = re.search(r'run (\d{8}-\d{6}-\w+): precone', q).group(1)
    c['precone'] = float(re.search(r'precone ([\d.]+) deg', q).group(1))
    c['speed'] = float(re.search(r'speed ([\d.]+) rad/s', q).group(1))
    c['beams_thrust'] = float(re.search(r"the beams' thrust ([\d.]+) N", q).group(1))
    c['beams_power'] = float(re.search(r"the beams' power ([\d.]+) W", q).group(1))
    c['frame_predicted'] = float(re.search(r"the frame's vertical force predicted (-?[\d.]+) N", q).group(1))
    m = re.search(r"the shaft's torque predicted ([\d.]+) N m: lag \(root \+ x cos b\) ([\d.]+), lag u cos b ([\d.]+), "
                  r"-lag w sin b (-?[\d.]+), -lift v sin b (-?[\d.]+)", q)
    c['torque_air'], c['torque_terms'] = float(m.group(1)), [float(m.group(i)) for i in range(2, 6)]
    m = re.search(r"were the caps pitched by the collective, ([\d.]+) deg, ([\d.]+) per cent of the lift, ([\d.]+) N, "
                  r"would act in the plane, a torque of ([\d.]+) N m", q)
    c['defect'] = {'collective': m.group(1), 'per_cent': float(m.group(2)), 'force': float(m.group(3)),
                   'torque': float(m.group(4))}
    b = section(t, 'before the closure').split('service run ')[1:]
    assert len(b) == 2 and ', the blade element, ' in b[0] and ', no air: ' in b[1]
    assert b[0].startswith(c['run_before'])
    c['mon_before'] = monitors(b[0])
    c['torque_predicted'] = c['torque_air'] + c['mon_before']['shaft torque']['mean']
    c['power_predicted'] = c['speed'] * c['torque_predicted']
    return c


def presets(s, describe, c):
    """The presets' blob: the setups the service wrote with the monitors on, and their notes."""
    m = re.search(r'(<script type="application/json" id="rotor-presets">)(.*?)(</script>)', s, re.S)
    pre = json.loads(m.group(2))
    for key, file in (('hart2_dlr', 'hart2_rotor_setup.txt'), ('hart2_radii', 'hart2_rotor_radii_setup.txt')):
        values = v51.setup_values(describe, file)
        v51.check_preset(describe, values, file)
        old = pre[key]['values']
        assert sorted(k for k in values if values[k] != old.get(k)) == ['monitors'] and values['monitors'] == 'yes', key
        short = 'dlr' if key == 'hart2_dlr' else 'radii'
        note = pre[key]['note']
        note = once(note, 'The monitors are off: the shaft, the airframe and the drivers do not yet receive the air\'s loads '
                    '(the HART-II tab, Section 5).',
                    'The monitors are on: the airframe bears %s N, cos %g° times the blades\' thrust, and the drivers need '
                    '%.2f kW (the HART-II tab, Section 5).' % (
                        v51.signed(c['mon_' + short]['airframe force z']['mean'], 3), c['precone'],
                        c['mon_' + short]["drivers' power"]['mean'] / 1000))
        note = once(note, 'which the service ran as run %s:' % pre[key]['run'], 'which the service ran as run %s:' % c['run_' + short])
        pre[key].update(values=values, run=c['run_' + short], note=note)
    return s[:m.start(2)] + blob(pre) + s[m.end(2):]


def recorded(s, run, results_path, installed, commit):
    """The recorded run of the blade element, again by the service with the installed program: its records as
    run_results gives them, its setup and the tail of its log."""
    m = re.search(r'(<script type="application/json" id="rotor-recorded">)(.*?)(</script>)', s, re.S)
    raw = m.group(2)
    cases = json.loads(raw)
    be = next(x for x in cases if x['case'] == 'blade_element')
    assert RECORDED_BEFORE in be['provenance']
    new = json.load(open(results_path))
    old = be['rotor']
    assert sorted(new) == sorted(old) and sorted(new['records']) == sorted(old['records'])
    assert new['records']['scene'] == old['records']['scene'] and new['records']['loads'] == old['records']['loads']
    added = set(new['records']['setup'][0]) - set(old['records']['setup'][0])
    assert added == {'precone', 'section', 'shares', 'zero_lift'}, added
    assert all(new['records']['setup'][0][k] == v for k, v in old['records']['setup'][0].items())
    fo, fn = old['records']['functions'][0], new['records']['functions'][0]
    assert fo['thrust'] == fn['thrust'] and fo['power'] == fn['power']
    mon = {r['name']: r for r in new['records']['monitor']}
    mon_old = {r['name']: r for r in old['records']['monitor']}
    rid = os.path.basename(os.path.normpath(run))
    state = json.load(open(os.path.join(run, 'run.json')))
    assert state['state'] == 'finished' and state['exit_code'] == 0 and state['installed'] == installed
    tip_old, tip_new = old['records']['march'][0]['tip_phi'][-1], new['records']['march'][0]['tip_phi'][-1]
    be['rotor'] = new
    be['setup'] = open(os.path.join(run, 'setup.txt')).read()
    log = open(os.path.join(run, 'rotorcraft_dynamics.log')).read().rstrip('\n').split('\n')
    be['tail'] = log[-len(be['tail']):]
    be['provenance'] = (
        'Service run <code>%s</code> of the program installed %s, the build of commit <code>%s</code>, from the setup '
        'of the run it replaces, service run <code>%s</code> of the program installed 2026-11-30 00:45:06 EST, with the '
        'entries declared since at their defaults. Its thrust and power are that run\'s to every digit, and its shaft '
        'now bears the air: a torque of %.4f N m and the drivers\' %.2f W, against %.4f N m and %.2f W before, and the '
        'airframe %.3f N upward against %.2f N. Its fields differ from that run\'s by the programs installed between, '
        'not by the closure of the hub\'s loads: the tip\'s twist is %s rad against %s.' % (
            rid, installed, commit, RECORDED_BEFORE, float(mon['shaft torque']['mean']),
            float(mon["drivers' power"]['mean']), float(mon_old['shaft torque']['mean']),
            float(mon_old["drivers' power"]['mean']), float(mon['airframe force z']['mean']),
            float(mon_old['airframe force z']['mean']), v51.sci(float(tip_new), 2), v51.sci(float(tip_old), 2)))
    ascii_only = all(ord(ch) < 128 for ch in raw)
    text = json.dumps(cases, ensure_ascii=ascii_only, separators=(',', ':')).replace('</', '<\\/')
    return s[:m.start(2)] + text + s[m.end(2):], rid


def hart_tab(s, c, installed, commit):
    d, r = c['mon_dlr'], c['mon_radii']
    frame, torque, power = d['airframe force z'], d['shaft torque'], d["drivers' power"]
    lift_moment, defect = c['torque_terms'][3], c['defect']
    for key in ('dlr', 'radii'):
        assert abs(c['mon_' + key]['airframe force z']['mean'] - c['frame_predicted']) < 1e-3
        assert abs(c['mon_' + key]['shaft torque']['mean'] - c['torque_predicted']) < 1e-3
    # the overview
    s = once(s, '<div class="vf-find bad"><b>The air\'s loads do not yet reach the hub.</b><p>Each blade bears its lift and '
             'drag, but the shaft, the airframe and the drivers receive neither (Section 5). The frequencies and the blades\' '
             'thrust and power do not depend on this.</p></div>',
             '<div class="vf-find good"><b>The hub receives the air\'s loads as the blades\' own loads predict.</b><p>The '
             'airframe bears %s N, cos %g° times the blades\' thrust, and the drivers need %.2f kW, the shaft\'s torque about '
             'its axis times the speed (Section 5). The frequencies and the blades\' thrust and power are unchanged.</p></div>'
             '\n<div class="vf-find note"><b>The load turns with the cap\'s pitch.</b><p>The presets\' caps do not pitch, so '
             'their results do not depend on it; forward flight, whose cyclic pitch comes from the swashplate, needs it '
             'closed first (Section 5).</p></div>' % (v51.signed(frame['mean'], 3), c['precone'], power['mean'] / 1000))
    s = once(s, '<p class="vf-meta">Program installed %s (commit <span class="vf-src">%s</span>)' % (OLD_INSTALLED, OLD_COMMIT),
             '<p class="vf-meta">Program installed %s (commit <span class="vf-src">%s</span>)' % (installed, commit))
    # Section 5: the presets' run, and the hub
    s = once(s, 'each of the four beams bears 804.45 N and needs 12490 W (service run 20261202-102818-f8ea78, 59 s)',
             'each of the four beams bears %.2f N and needs %.0f W (service run %s, %.0f s)' % (
                 c['T_dlr'][0], c['P_dlr'][0], c['run_dlr'], c['seconds_dlr']))
    start = s.index('<div class="vf-find bad"><b>The air\'s loads reach neither the airframe nor the drivers.</b>')
    end = s.index('how the blade deflects when its cap also bears the loads is not yet computed.</p></div>', start)
    end += len('how the blade deflects when its cap also bears the loads is not yet computed.</p></div>')
    new5 = (
        '<div class="vf-find good"><b>The hub bears the air\'s loads as the blades\' own loads predict.</b><p>Each blade\'s '
        'lift and drag are a force on its placement, at the elastic axis, that turns with its cap. Its work on a virtual '
        'motion of the cap and the blade together joins the variation with the force frozen (Lagrange and d\'Alembert), '
        'so the cap\'s equations, and through them the hub, the shaft and the drivers, receive it. From the loads and the '
        'deformation of run %s, made before this closure, the airframe\'s vertical force should be −cos %g° times the '
        'blades\' thrust, and the shaft\'s torque the moment of the loads about its axis, of which %.6f N m is the '
        'lift\'s moment through the lag deflection. With the monitors on, the preset gives the airframe %s N against the '
        'predicted %s N, the shaft %.4f N m against %.6f N m, and the drivers %.2f W against %.2f W (service run %s); '
        'the preset of CAMRAD II\'s inputs gives the same three to their printed digits (run %s). The '
        'blades\' fields agree with the run before the closure within 5 × 10<sup>−14</sup> of their largest values, and '
        'their thrust and power are unchanged to every printed digit.</p></div>\n'
        '<div class="vf-find note"><b>The drivers need %.2f per cent more than the blades\' power.</b><p>The blades\' '
        'power takes the radius along the coned span, whereas the torque about the shaft takes the arm from its axis, the '
        'radius times cos %g°, with the stretch and the flap and lag deflections: %.2f kW against %.2f kW. The '
        'acceptance numbers I named at v51, %.0f N, %.2f kW and %.0f N m, omitted the precone\'s cosine and the deformed '
        'arm.</p></div>\n'
        '<div class="vf-find bad"><b>The load turns with the cap\'s pitch.</b><p>The blade element states its lift and '
        'drag in axes that do not pitch, normal to the coned span and along the rotation, whereas the load turns with the '
        'cap, its pitch included. The presets\' caps pitch by less than 10<sup>−6</sup>°, since the setting\'s pitch '
        'belongs to the blade element alone, so they do not see it. Were the swashplate to give the presets\' %s° as the '
        'caps\' pitch, %.2f per cent of the lift would act in the plane of rotation, against it, a torque of %.1f N m '
        'about the shaft against the rotor\'s %.1f N m.</p></div>' % (
            c['run_before'], c['precone'], lift_moment, v51.signed(frame['mean'], 3),
            v51.signed(c['frame_predicted'], 4), torque['mean'], c['torque_predicted'], power['mean'],
            c['power_predicted'], c['run_dlr'],
            c['run_radii'], 100 * (power['mean'] / c['beams_power'] - 1), c['precone'], c['beams_power'] / 1000,
            power['mean'] / 1000, c['beams_thrust'], c['beams_power'] / 1000, c['beams_power'] / c['speed'],
            defect['collective'], defect['per_cent'], defect['torque'], torque['mean']))
    s = s[:start] + new5 + s[end:]
    # what this suggests
    s = once(s, 'I am satisfied with the blade; I am uneasy that the hub does not yet feel the air.</p>',
             'I am satisfied with the blade, and relieved that the hub now receives the air as the blades\' own loads '
             'predict; I am uneasy that the load turns with the cap\'s pitch, since forward flight needs the swashplate\'s '
             'pitch.</p>')
    a = s.index('<ul class="vf-open"><li><b>The air\'s work on the hub.</b>')
    b = s.index('</li><li><b>DLR\'s hub.</b>', a)
    s = (s[:a] + '<ul class="vf-open"><li><b>The load and the cap\'s pitch.</b> The lift and the drag stated in the axes '
         'of the air rather than the cap\'s would leave the presets unchanged and give a cap pitched by the swashplate its '
         'true torque.</li><li><b>The section\'s speed at a precone.</b> The blade element takes the section\'s speed as Ω '
         'times the radius along the coned span rather than the distance from the shaft\'s axis, so its dynamic pressure '
         'is 0.19 per cent high at 2.5°.' + s[b:])
    s = once(s, '<li><b>Forward flight.</b> The test\'s condition, an advance ratio of 0.15, needs the blade element of '
             'forward flight, and with it the hub\'s loads.</li>',
             '<li><b>Forward flight.</b> The test\'s condition, an advance ratio of 0.15, needs the blade element of '
             'forward flight, an inflow and a trim; the hub\'s loads it reads are now in place.</li>')
    # how the numbers were computed
    s = once(s, '<h4>The program and the service</h4><p class="body">The program is the one installed on %s, the build of '
             'commit %s. A short run through the service reproduced a local run of the same build record for record. The '
             'presets\' files are the setups the service wrote for runs 20261202-102818-f8ea78 and 20261202-103344-878521; '
             '<code>hart_checks.py</code> copies the runs\' lines into <code>hart_checks.txt</code>.</p>' % (
                 OLD_INSTALLED, OLD_COMMIT),
             '<h4>The program and the service</h4><p class="body">The program is the one installed on %s, the build of '
             'commit %s. The service\'s run of DLR\'s preset reproduced a local run of the same build and setup byte for '
             'byte in its records. The presets\' files are the setups the service wrote for runs %s and %s, with the '
             'monitors on; <code>hart_checks.py</code> copies the runs\' lines into <code>hart_checks.txt</code>, with '
             'the prediction of <code>hart_hub_prediction.py</code> from the records of run %s.</p>' % (
                 installed, commit, c['run_dlr'], c['run_radii'], c['run_before']))
    return s


def build(s, describe, installed, commit, run, results_path):
    c = checks()
    for key in ('dlr', 'radii'):
        assert c['installed_' + key] == installed, (key, c['installed_' + key])
    assert float(c['defect']['collective']) == float(v51.setup_values(describe, 'hart2_rotor_setup.txt')['pitch'])
    when = installed.replace(' EST', '').replace(' ', ' at ', 1) + ' EST'
    old_when = OLD_INSTALLED.replace(' EST', '').replace(' ', ' at ', 1) + ' EST'

    # ---- the declaration recorded in the page: the installed program's, unchanged but for its time ----
    m = re.search(r'(<script type="application/json" id="rotor-schema">)(.*?)(</script>)', s, re.S)
    schema = json.loads(m.group(2))
    assert schema['entries'] == describe['entries'] and schema['installed'] == OLD_INSTALLED
    schema['installed'] = installed
    s = s[:m.start(2)] + blob(schema) + s[m.end(2):]
    s = once(s, 'those recorded in this page, declared by the program installed on %s, the build of commit %s' % (
        old_when, OLD_COMMIT), 'those recorded in this page, declared by the program installed on %s, the build of '
        'commit %s' % (when, commit))
    s = once(s, 'the declaration recorded in this page, of the program installed on %s;' % old_when,
             'the declaration recorded in this page, of the program installed on %s;' % when)

    # ---- the versions and the recorded runs ----
    s, rid = recorded(s, run, results_path, installed, commit)
    s = once(s, '<td>the program installed 2026-11-29 19:30:41 EST: the rotor\'s source with its entry <code>chord</code>, '
             'not yet committed, built against the library of <code>c388fc5</code></td>',
             '<td>the program installed %s, the build of commit <code>%s</code></td>' % (installed, commit))
    s = once(s, '<td>three, <code>3531cc9</code>; the blade element in hover, service run <code>20261129-220407-1f6971</code> '
             'of the program installed 2026-11-29 19:30:41 EST</td>',
             '<td>three, <code>3531cc9</code>; the blade element in hover, service run <code>%s</code> of the program '
             'installed %s</td>' % (rid, installed))
    s = once(s, 'three by the program of commit <code>3531cc9</code> and one by the program installed on 2026-11-29;',
             'three by the program of commit <code>3531cc9</code> and one by the program installed on %s;' % when)
    s = once(s, 'and the fourth recorded run and the recorded declaration from the program installed on 2026-11-29, whose '
             'entry <code>chord</code> is not yet committed; each is named where it is used.',
             'and the fourth recorded run and the recorded declaration from the program installed on %s, the build of '
             'commit <code>%s</code>; each is named where it is used.' % (when, commit))

    # ---- the presets ----
    s = presets(s, describe, c)

    # ---- the caption of the blade element in Set up ----
    s = once(s, "      (setup.monitors === 'yes' ? ' With the monitors on, the shaft, the airframe and the drivers do not "
             "receive these loads, since the program writes them as work on each blade\\'s displacement relative to its cap "
             "(the HART-II tab, Section 5).' : '') +",
             "      (setup.monitors === 'yes' ? ' With the monitors on, the shaft, the airframe and the drivers receive these "
             "loads, a force on each blade\\'s placement that turns with its cap (the HART-II tab, Section 5).' : '') +\n"
             "      (['collective', 'longitudinal', 'lateral', 'custom'].some(k => setup[k] === 'yes') ? ' In a scenario that "
             "moves the swashplate the caps pitch, and the load turns with the cap\\'s pitch, which tilts the lift into the "
             "plane of rotation by that pitch; the HART-II tab names this defect in Section 5.' : '') +")

    # ---- the HART-II tab ----
    s = hart_tab(s, c, installed, commit)
    for old in (OLD_INSTALLED, old_when, '20261202-102818-f8ea78', '20261202-103344-878521', 'The monitors are off'):
        assert old not in s, old
    return s


if __name__ == '__main__':
    live, out, describe_path, installed, commit, run, results_path = sys.argv[1:8]
    s = open(live, encoding='utf-8').read()
    assert s.startswith('<!DOCTYPE html>')
    describe = json.load(open(describe_path))
    open(out, 'w', encoding='utf-8').write(build(s, describe, installed, commit, run, results_path))
    print('wrote', out)

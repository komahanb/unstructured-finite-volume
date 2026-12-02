"""Page v49 of the rotorcraft page (artifact 66hxo7cbsbL6m3eXBFrhYY), from the live page of v48: the Fan plot tab
stops presenting its recorded sweep as HART-II's blade, and states that the sweep predates the warping found.

- The recorded blade is a uniform solid blade of HART-II's planform (radius 2.0 m, root cut-out 0.44 m, chord 0.121 m,
  DLR's rotor definition data), not HART-II's blade, which is bolted to its hub at 0.15 m and whose section, mass and
  stiffness differ: the lede (fan_sweep_panel.html), and the figure's title and caption (fan_real_life.json, from
  assemble_real_fan.py).
- The speeds are fractions of the reference speed, 109.12 rad/s, not of HART-II's, which is 109.0 rad/s.
- The Verification tab's clamp at 0.44 m is at HART-II's root cut-out, not on HART-II's hub (build_page_v45.py).
- The caption: since commit 1bdfaf0 the generated laws find the section's warping by its stationarity, which in the
  model lowers both torsion frequencies of the recorded blade by 5.2 to 5.4 per cent.

The page's copy of the program's setup is the installed program's, and stays so: the program's own statement of the
root (rotorcraft_dynamics.f90) is corrected in the source, and its copy here follows at the next install, as do the
blade designer's and the user's sweep's statements of the thin strip's torsion constant.

    python3 -I build_page_v49.py <live page> <out page> <fan_real_life.json of v48>
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def once(s, old, new):
    assert s.count(old) == 1, 'expected once: %r (%d)' % (old[:90], s.count(old))
    return s.replace(old, new)


def recorded(path):
    return json.dumps(json.load(open(path, encoding='utf-8')), ensure_ascii=False, separators=(',', ':'))


def build(s, before):
    s = once(s, "It opens on a recorded sweep of a blade with the HART-II planform, clamped at its cap's outer face.</p>",
             "It opens on a recorded sweep of a uniform solid blade of HART-II's planform, clamped at its cap's outer face at "
             "HART-II's root cut-out.</p>")
    s = once(s, "<p class=\"hint\">Fractions of HART-II's speed, separated by commas.",
             "<p class=\"hint\">Fractions of the reference speed, Ω_ref = 109.12 rad/s, separated by commas.")
    old, new = recorded(before), recorded(os.path.join(HERE, 'fan_real_life.json'))
    assert '</' not in new
    s = once(s, '<script type="application/json" id="fan-sweep-recorded">' + old + '</script>',
             '<script type="application/json" id="fan-sweep-recorded">' + new + '</script>')
    s = once(s, "outer face, 0.44 m from the axis, as on the HART-II hub, so it no longer runs this benchmark.",
             "outer face, 0.44 m from the axis, HART-II's root cut-out, so it no longer runs this benchmark.")
    return s


if __name__ == '__main__':
    live, out, before = sys.argv[1:4]
    s = open(live, encoding='utf-8').read()
    assert s.startswith('<!DOCTYPE html>')
    open(out, 'w', encoding='utf-8').write(build(s, before))
    print('wrote', out)

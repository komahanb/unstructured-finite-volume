"""Page v45 of the rotorcraft page (artifact 66hxo7cbsbL6m3eXBFrhYY), from the live page of version 52:

- the page's copy of the program's setup is the program installed at 22:51:03 EST on 2026-11-30 (commit 998632f),
  whose root is the caps' outer face, 0.44 m;
- the Verification tab states that this program no longer runs the benchmark, whose strip is clamped at the axis,
  and that the tab's installed program is the one installed at 17:40:51 EST;
- the scene zooms by narrowing the field of view: the camera stays where the view placed it, outside the blades'
  reach, so that a blade passing near the camera is not magnified by perspective into a wedge.

    python3 -I build_page_v45.py <live page> <out page>

The live page is the text a read of the artifact returns, from its first <!DOCTYPE html> to its last </body></html>.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SETUP = os.path.join(HERE, 'program_setup_2026-11-30_225103.json')
INSTALLED = '2026-11-30 22:51:03 EST'


def once(s, old, new):
    assert s.count(old) == 1, 'expected once: %r (%d)' % (old[:80], s.count(old))
    return s.replace(old, new)


def build(s):
    # the page's copy of the program's setup
    tag = '<script type="application/json" id="rotor-schema">'
    a = s.index(tag) + len(tag)
    b = s.index('</script>', a)
    recorded = json.loads(s[a:b])
    setup = json.load(open(SETUP, encoding='utf-8'))
    assert recorded['installed'] == '2026-11-30 17:40:51 EST' and setup['installed'] == INSTALLED
    old = {e['name']: e for e in recorded['entries']}
    new = {e['name']: e for e in setup['entries']}
    assert list(old) == list(new) and [k for k in new if old[k] != new[k]] == ['root', 'tip']
    assert new['root']['low'] == new['root']['high'] == 0.44
    text = json.dumps(setup, ensure_ascii=False, separators=(',', ':'))
    assert '</' not in text
    s = s[:a] + text + s[b:]

    # the Verification tab: the benchmark and the program that ran it
    s = once(s, '<p class="body">The program models the strip as one of the four blades of the rotor, ',
             '<p class="body">The program installed on 2026-11-30 at 22:51:03 EST clamps every blade at its cap\'s '
             'outer face, 0.44 m from the axis, as on the HART-II hub, so it no longer runs this benchmark. On this '
             'tab, the installed program is the program installed at 17:40:51 EST, which admitted the clamp at the '
             'axis. The two programs have the same laws, and at the cap\'s face they write the same records byte for '
             'byte.</p>\n'
             '<p class="body">The program models the strip as one of the four blades of the rotor, ')

    # the scene: zoom by the field of view, the camera outside the blades' reach
    s = once(s, "          controls.addEventListener('change', render);\n",
             "          controls.addEventListener('change', render);\n"
             "          // zoom narrows the field of view: the camera stays where camera0 placed it, outside the blades'\n"
             "          // reach, so that a blade passing near the camera is not magnified by perspective into a wedge\n"
             "          controls.enableZoom = false;\n"
             "          const zoomBy = f => {\n"
             "            camera.zoom = Math.min(40, Math.max(1, camera.zoom * f));\n"
             "            camera.updateProjectionMatrix();\n"
             "            controls.rotateSpeed = 1 / camera.zoom;\n"
             "            controls.panSpeed = 1 / camera.zoom;\n"
             "            render();\n"
             "          };\n"
             "          const canvas = renderer.domElement, touches = new Map();\n"
             "          let spread = 0;\n"
             "          canvas.addEventListener('wheel', ev => { ev.preventDefault(); zoomBy(Math.exp(-ev.deltaY * 0.0015)); }, { passive: false });\n"
             "          canvas.addEventListener('pointerdown', ev => { if (ev.pointerType === 'touch') touches.set(ev.pointerId, [ev.clientX, ev.clientY]); });\n"
             "          canvas.addEventListener('pointermove', ev => {\n"
             "            if (!touches.has(ev.pointerId)) return;\n"
             "            touches.set(ev.pointerId, [ev.clientX, ev.clientY]);\n"
             "            if (touches.size !== 2) return;\n"
             "            const [p, q] = [...touches.values()], d = Math.hypot(p[0] - q[0], p[1] - q[1]);\n"
             "            if (spread > 0) zoomBy(d / spread);\n"
             "            spread = d;\n"
             "          });\n"
             "          const lift = ev => { touches.delete(ev.pointerId); spread = 0; };\n"
             "          canvas.addEventListener('pointerup', lift);\n"
             "          canvas.addEventListener('pointercancel', lift);\n")
    s = once(s, "      camera.position.set(target[0] + 0.62 * dist, target[1] - 0.62 * dist, target[2] + 0.48 * dist);\n"
                "      controls.target.set(target[0], target[1], target[2]);\n",
             "      camera.position.set(target[0] + 0.62 * dist, target[1] - 0.62 * dist, target[2] + 0.48 * dist);\n"
             "      camera.zoom = 1;\n"
             "      camera.updateProjectionMatrix();\n"
             "      controls.rotateSpeed = 1;\n"
             "      controls.panSpeed = 1;\n"
             "      controls.target.set(target[0], target[1], target[2]);\n")
    s = once(s, '<p class="hint">Drag to turn the view, scroll or pinch to zoom, and drag with the right button or two '
                'fingers to move it. ',
             '<p class="hint">Drag to turn the view, scroll or pinch to zoom, and drag with the right button or two '
             'fingers to move it. Zooming narrows the field of view, so that the camera stays outside the blades\' '
             'reach. ')
    return s


if __name__ == '__main__':
    live, out = sys.argv[1:3]
    s = open(live, encoding='utf-8').read()
    assert s.startswith('<!DOCTYPE html>') and s.rstrip().endswith('</body></html>')
    open(out, 'w', encoding='utf-8').write(build(s))
    print('wrote', out)

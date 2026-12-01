"""Page v48 of the rotorcraft page (artifact 66hxo7cbsbL6m3eXBFrhYY), from the live page of v47: the blade designer
of Set up gains the section, a browser preview.

- A section is a solid region between a lower and an upper NURBS curve along the chord (section_core.js), scaled
  to each strip's chord and greatest thickness. Its constants: the area, the centroid, the second moments, and
  Saint-Venant's torsion constant from the warping function on linear triangles, by Richardson's extrapolation from
  two meshes; checked against Saint-Venant's series for the rectangle and the closed form of the ellipse
  (check_section_core.js beside this script).
- Presets: the program's rectangle, an exact ellipse, NACA 0012 and NACA 23012, the base of the HART-II blade's
  airfoil (section_presets.json, fitted by fit_sections.js beside it); a section of one's own in its form in JSON.
- A run receives the rectangle still: the preview states it, and names what the program needs to receive a section.

    python3 -I build_page_v48.py <live page> <out page>
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def once(s, old, new):
    assert s.count(old) == 1, 'expected once: %r (%d)' % (old[:90], s.count(old))
    return s.replace(old, new)


def piece(name):
    return open(os.path.join(HERE, name), encoding='utf-8').read()


CSS_AFTER = '.bd-nurbs .bd-save { margin-bottom: 4px; }\n'
CSS = """.bd-sec { border-top: 1px solid var(--rule); margin-top: 14px; padding-top: 6px; }
.bd-sec .sc-sec { fill: var(--accent); fill-opacity: 0.2; stroke: var(--accent); stroke-width: 1.4; }
.bd-sec .sc-rect { fill: none; stroke: var(--ink-2); stroke-width: 1.1; stroke-dasharray: 6 4; }
.bd-sec .sc-chord { stroke: var(--ink-2); stroke-width: 1; stroke-dasharray: 2 4; }
.bd-sec .sc-poly { fill: none; stroke: var(--c3); stroke-width: 1; stroke-dasharray: 3 3; }
.bd-sec .sc-pt { fill: var(--surface); stroke: var(--c3); stroke-width: 1.4; }
.bd-sec .sc-c { fill: none; stroke: var(--ink); stroke-width: 1.6; }
.bd-sec input[type="range"] { width: 14rem; max-width: 60%; accent-color: var(--accent); }
.bd-sec-t { border-collapse: collapse; font-size: 12.5px; margin: 6px 0; }
.bd-sec-t th, .bd-sec-t td { padding: 3px 8px; text-align: right; border-bottom: 1px solid var(--rule); font-variant-numeric: tabular-nums; vertical-align: top; white-space: nowrap; }
.bd-sec-t thead th { font-weight: 600; color: var(--ink-2); }
.bd-sec-t tbody th { font-weight: 500; text-align: left; }
.bd-sec-t .bd-ratio { display: block; color: var(--ink-2); font-size: 11px; }
"""


def build(s):
    s = once(s, CSS_AFTER, CSS_AFTER + CSS)
    section = piece('section_core.js') + piece('designer_section.js').replace('__SECTION_PRESETS__', piece('section_presets.json').strip())
    assert '__SECTION_PRESETS__' not in section and '</script' not in section
    s = once(s, '  // the hover blade element of the program on the undeformed beam', section + '  // the hover blade element of the program on the undeformed beam')
    s = once(s, "      '<p class=\"reason\" id=\"bd-reason\" hidden></p>' +\n    '</div>';", "      scRow() +\n      '<p class=\"reason\" id=\"bd-reason\" hidden></p>' +\n    '</div>';")
    s = once(s, "    else if (!bdActive) byId('bd-readout').textContent = bdM + ' control points; ' + s.n + (s.n === 1 ? ' strip' : ' strips') + ' sent';\n  }\n",
             "    else if (!bdActive) byId('bd-readout').textContent = bdM + ' control points; ' + s.n + (s.n === 1 ? ' strip' : ' strips') + ' sent';\n    scSchedule();\n  }\n")
    s = once(s, "        if (again && document.activeElement !== again) again.focus({ preventScroll: true });\n      });\n    });\n  }\n",
             "        if (again && document.activeElement !== again) again.focus({ preventScroll: true });\n      });\n    });\n    scMount();\n  }\n")
    return s


if __name__ == '__main__':
    live, out = sys.argv[1:3]
    s = open(live, encoding='utf-8').read()
    assert s.startswith('<!DOCTYPE html>')
    open(out, 'w', encoding='utf-8').write(build(s))
    print('wrote', out)

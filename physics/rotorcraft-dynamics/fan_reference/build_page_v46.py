"""Page v46 of the rotorcraft page (artifact 66hxo7cbsbL6m3eXBFrhYY), from the live page of version 53 (v45):

- a tab Fan plot, between Results and Verification: the recorded sweep of a blade of HART-II's planform clamped at
  its cap's outer face (fan_real_life.json, assembled by assemble_real_fan.py), and a sweep of the reader's own,
  one run a speed through the connector, the natural frequencies of each run read by the service from its
  ringing record (run_results, modes). Its markup, styles and script are fan_sweep_panel.html, fan_sweep.css and
  fan_sweep.js beside this script;
- the Guide's list of the tabs names the new tab;
- the page ends with one </body></html>: each earlier read-back added the service wrapper's closing tags to the
  page, and they are removed.

    python3 -I build_page_v46.py <live page> <out page>

The live page is the text a read of the artifact returns from its first <!DOCTYPE html> on, without the wrapper's
last line.
"""
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def once(s, old, new):
    assert s.count(old) == 1, 'expected once: %r (%d)' % (old[:80], s.count(old))
    return s.replace(old, new)


def piece(name):
    return open(os.path.join(HERE, name), encoding='utf-8').read()


def build(s):
    # one closing of the page
    s = s.rstrip()
    while s.endswith('</body></html>\n</body></html>'):
        s = s[:-len('\n</body></html>')]
    assert s.endswith('</body></html>') and s.count('</body></html>') == 1, s.count('</body></html>')

    # the styles of the tab
    s = once(s, '</head>', '<style>\n' + piece('fan_sweep.css') + '</style>\n</head>')

    # the tab, between Results and Verification
    s = once(s, '<button type="button" role="tab" id="tab-verify"',
             '<button type="button" role="tab" id="tab-fan" aria-controls="panel-fan" aria-selected="false" tabindex="-1">Fan plot</button>'
             '<button type="button" role="tab" id="tab-verify"')
    recorded = json.load(open(os.path.join(HERE, 'fan_real_life.json'), encoding='utf-8'))
    text = json.dumps(recorded, ensure_ascii=False, separators=(',', ':'))
    assert '</' not in text
    s = once(s, '<section role="tabpanel" id="panel-verify"',
             piece('fan_sweep_panel.html') + '<script type="application/json" id="fan-sweep-recorded">' + text + '</script>\n'
             '<section role="tabpanel" id="panel-verify"')
    s = once(s, "'tab-results': 'results', 'tab-verify': 'verification',",
             "'tab-results': 'results', 'tab-fan': 'fan', 'tab-verify': 'verification',")
    s = once(s, "  if (tab.id === 'tab-verify') document.dispatchEvent(new CustomEvent('verify-shown'));\n",
             "  if (tab.id === 'tab-verify') document.dispatchEvent(new CustomEvent('verify-shown'));\n"
             "  if (tab.id === 'tab-fan') document.dispatchEvent(new CustomEvent('fan-shown'));\n")

    # the Guide names the tab
    s = once(s, '<li><b>Proposals</b> keeps the history of settings once proposed on this page; nothing there is sent.</li>',
             '<li><b>Fan plot</b> draws the natural frequencies of a blade against the rotor speed. It opens on a recorded '
             'sweep, with the model of the program\'s terms for that blade dashed beneath it. Run the sweep starts one run '
             'of the program a speed, for the blade of its fields or the blade of Set '
             'up, and Continue the sweep resumes a sweep after the page was closed.</li>\n'
             '<li><b>Proposals</b> keeps the history of settings once proposed on this page; nothing there is sent.</li>')

    # the script of the tab, last, after every element it reads
    k = s.rindex('</body></html>')
    s = s[:k] + '<script>\n' + piece('fan_sweep.js') + '</script>\n' + s[k:]
    assert len(re.findall(r'id="panel-fan"', s)) == 1
    return s


if __name__ == '__main__':
    live, out = sys.argv[1:3]
    s = open(live, encoding='utf-8').read()
    assert s.startswith('<!DOCTYPE html>')
    open(out, 'w', encoding='utf-8').write(build(s))
    print('wrote', out)

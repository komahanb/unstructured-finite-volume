"""A test copy of a page: errors collected from the start, then a script that opens one view and writes the position
of the element to shoot and every error to the end of the body.
    python3 -I write_page_test_copy.py page.html out.html mode [dark]"""
import sys
page, out, mode = sys.argv[1:4]
dark = len(sys.argv) > 4 and sys.argv[4] == 'dark'
s = open(page, encoding='utf-8').read()
head = "<script>window.__errs=[];addEventListener('error',e=>__errs.push(String(e.message)+' @'+e.lineno+':'+e.colno));addEventListener('unhandledrejection',e=>__errs.push('rejection '+(e.reason&&e.reason.message||e.reason)));</script>"
i = s.index('<head>') + len('<head>')
s = s[:i] + head + s[i:]
test = r"""<script>
(async function () {
  const wait = ms => new Promise(r => setTimeout(r, ms)), $ = q => document.querySelector(q);
  if (DARK) document.documentElement.setAttribute('data-theme', 'dark');
  await wait(2500);
  let el, info = '';
  try {
    if (MODE === 'verify') {
      $('#tab-verify').click(); await wait(1500);
      el = $('#panel-verify');
      info = 'fan svgs ' + document.querySelectorAll('#fan-plot svg').length + ', ref circles ' + document.querySelectorAll('#fan-plot .fan-ref circle').length +
        ', diff svgs ' + document.querySelectorAll('#fan-diff svg').length + ', tor svgs ' + document.querySelectorAll('#fan-tor svg').length;
    } else if (MODE.startsWith('fig')) {
      $('#tab-verify').click(); await wait(1500);
      el = $('#' + MODE.slice(3));
      if (MODE === 'figfan-fig2b') { $('#panel-verify .vf-tabs button[data-ref="model"]').click(); await wait(400); el = $('#fan-fig2'); }
    } else {
      $('#tab-results').click(); await wait(400);
      const sel = $('#rv-run'), opt = [...sel.options].find(o => /blade element/.test(o.textContent));
      sel.value = opt.value; sel.dispatchEvent(new Event('change', { bubbles: true })); await wait(1200);
      if (MODE === 'stress') { $('#rv-views [data-view="stress"]').click(); await wait(800); el = $('#rv-stress'); }
      else { $('#rv-views [data-view="scene"]').click(); await wait(4000); const c = $('#rv-colour'); c.value = 'stress'; c.dispatchEvent(new Event('change', { bubbles: true })); await wait(1500); el = $('#rv-scene'); }
      info = 'stress figures ' + document.querySelectorAll('#rv-stress figure').length + ', key hidden ' + ($('#rv-colour-key') ? $('#rv-colour-key').hidden : 'none');
    }
  } catch (e) { __errs.push('test: ' + e.message); el = document.body; }
  const r = el.getBoundingClientRect();
  const pre = document.createElement('pre'); pre.id = 'pos'; pre.textContent = Math.round(r.top + window.scrollY) + ',' + Math.round(r.height) + ',' + document.documentElement.scrollWidth + ',' + window.innerWidth;
  document.body.appendChild(pre);
  const er = document.createElement('pre'); er.id = 'errs'; er.textContent = 'INFO ' + info + ' ERRORS ' + JSON.stringify(window.__errs);
  document.body.appendChild(er);
})();
</script>
""".replace('MODE', repr(mode)).replace('DARK', 'true' if dark else 'false')
i = s.rindex('</body>')
s = s[:i] + test + s[i:]
open(out, 'w', encoding='utf-8').write(s)

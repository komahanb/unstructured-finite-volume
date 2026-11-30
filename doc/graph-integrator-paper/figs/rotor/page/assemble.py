"""Assemble the rotor page: the template with each <!--FIG name--> replaced by its fragment, or a pending note when
the fragment is absent; then scan the visible text for the banned words.
    python3 -I assemble.py <template> <fragment dir> <banned words file> <out>"""
import html, os, re, sys
tpl, frag, banned, out = sys.argv[1:5]
s = open(tpl).read()
PENDING = ('<p><span class="pill pend">pending</span> The run that prints these derivatives has not finished, so '
           'the figure is not drawn yet.</p>')
def put(m):
    f = os.path.join(frag, m.group(1) + '.html')
    return open(f).read() if os.path.exists(f) else PENDING
s = re.sub(r'<!--FIG (\w+)-->', put, s)
open(out, 'w').write(s)
text = re.sub(r'<script.*?</script>|<style.*?</style>', ' ', s, flags=re.S)
text = html.unescape(re.sub(r'<[^>]+>', ' ', text))
words = set()
for line in open(banned):
    words.update(w.strip().lower() for w in re.split(r'[,\s]+', line) if w.strip() and not w.startswith('#'))
words.update(['battery', 'story', 'bring', 'brought', 'spelling', 'readings', 'delivered'])
hits = sorted({w for w in re.findall(r"[A-Za-z']+", text) if w.lower() in words})
print('bytes', len(s.encode()), '| figures', len(re.findall(r'<figure', s)), '| pending', s.count('pill pend'),
      '| banned words:', hits or 'none')

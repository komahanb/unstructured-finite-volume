"""Crop the renders of rotor_render.py to their drawn content, the same box for the light and dark variants of a view,
and express the label positions in per cent of the cropped image.
    python3 -I rotor_crop.py <renders dir> <out dir>"""
import json, os, sys
from PIL import Image
SRC, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
labels = json.load(open(os.path.join(SRC, 'labels.json')))
out, union = {}, {}
for key in labels:                                  # one box per view, the same for every design and both modes
    name, view = key.split('_')
    for m in ('light', 'dark'):
        im = Image.open(os.path.join(SRC, f'rotor_{name}_{view}_{m}.png')).convert('RGBA')
        bb = im.getchannel('A').point(lambda a: 255 if a > 8 else 0).getbbox()
        u = union.get(view, bb)
        union[view] = (min(u[0], bb[0]), min(u[1], bb[1]), max(u[2], bb[2]), max(u[3], bb[3]), im.size)
for key, marks in labels.items():
    name, view = key.split('_')
    ims = {m: Image.open(os.path.join(SRC, f'rotor_{name}_{view}_{m}.png')).convert('RGBA') for m in ('light', 'dark')}
    W, H = ims['light'].size
    pad = 18
    l = max(0, union[view][0] - pad); t = max(0, union[view][1] - pad)
    r = min(W, union[view][2] + pad); btm = min(H, union[view][3] + pad)
    for m, im in ims.items():
        im.crop((l, t, r, btm)).save(os.path.join(OUT, f'rotor_{name}_{view}_{m}.png'), optimize=True)
    out[key] = dict(size=[r - l, btm - t], **{k: [round(100.0 * (x - l) / (r - l), 2), round(100.0 * (y - t) / (btm - t), 2)]
                                              for k, (x, y) in marks.items()})
json.dump(out, open(os.path.join(OUT, 'labels.json'), 'w'), indent=1)
print({k: v['size'] for k, v in out.items()})

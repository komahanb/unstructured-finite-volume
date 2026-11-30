# Headset

A program's drawings in a headset (a Meta Quest or any headset with a
WebXR browser), with no application installed in it: the drawings that
`src/view_paraview_writer.f90` writes, as a series of glTF frames, and
a page that plays them in the room.

| file | what it states |
|---|---|
| `series_to_gltf.py` | a `.pvd` collection, one `.vtu` or a pattern of them, ascii or binary, as one `.glb` per instant and `series.json`: the surface as triangles (a volume by the faces on its boundary), each field a custom attribute of the vertices, each field's range over every instant |
| `viewer.html` | the page: the frames in the room at 60 cm, z up, coloured by any field, played; turned by the mouse on the desktop, by the controllers in the headset |
| `serve.py` | the page and one series on this machine's localhost alone, and `adb reverse` so that the headset's localhost is this machine's, over USB |

## Use

    python3 series_to_gltf.py '../../application/taylor_green_3d_bdf2_r2_*.vtu' ~/headset/taylor_green
    python3 serve.py ~/headset/taylor_green
    # in the headset's browser: http://localhost:8000/

A program's `.pvd` collection is read the same way, its instants from
the collection, for example `rotor.pvd` after a run of the rotor that
writes its drawings.

WebXR opens in a secure context alone, https or `http://localhost`.
`serve.py` serves on localhost only and forwards the headset's
localhost over the USB cable, so no certificate is needed and nothing
is reachable from the network. Once, in the headset: developer mode on
(in the Meta Horizon app on the phone), and USB debugging allowed for
this machine when the cable is first connected; `adb devices` then
lists the headset as `device`.

In the headset, after Enter VR:

- right trigger: play or pause
- left trigger: the next field
- either grip, pressed: the drawing follows the hand until the grip is released
- right stick, across: a frame back or forward when paused, slower or faster when playing
- right stick, along: larger or smaller

## Limits

- The headset draws on its own processor: keep a frame under about
  500 000 triangles (the converter warns above it). A volume is drawn
  by its boundary alone; the inside of a volume is not drawn.
- Every frame is loaded into the memory of one browser tab, and every
  field is written at every vertex of every frame, so that the size of
  a series grows as frames × vertices × (3 + fields). The converter
  prints the size written and warns above 1 GB, a rough guard. Write
  the fields you will look at with `--fields q,q2`, and every n-th
  instant with `--every n`.
- The page loads three.js from a CDN: the headset needs the internet
  on its own Wi-Fi.
- The positions are written relative to the centre of the first frame,
  in single precision; the manifest records that origin.
- Lines and vertices are not drawn; the manifest counts them.
- A cell field is drawn constant on its cell; a field of three
  components is coloured by its magnitude.

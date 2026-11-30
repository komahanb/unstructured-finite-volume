"""Serves the headset viewer and one converted series on localhost, and forwards the headset's localhost to it.

WebXR opens in a secure context alone, and http://localhost is one. So the page is served on this machine's
localhost only, never on the network, and adb reverse makes the headset's localhost:<port> this machine's,
over the USB cable. No certificate is made, and nothing is reachable from another machine.

    python3 serve.py out/                  the series that series_to_gltf.py wrote into out/
    python3 serve.py out/ --port 8000

Then, in the headset's browser: http://localhost:8000/

The page is viewer.html beside this script, at /. The series' directory is served at /series/, and / opens the
page on /series/series.json. The headset needs its developer mode on and this machine's USB debugging allowed
once, in the headset, when the cable is first connected.
"""
import argparse
import functools
import http.server
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


class Handler(http.server.SimpleHTTPRequestHandler):
    """The page at /, the series beneath /series/, and nothing else."""

    def __init__(self, *args, series=None, **kwargs):
        self.series = series
        super().__init__(*args, directory=series, **kwargs)

    def send_head(self):
        # GET and HEAD alike: the page at /, the series beneath /series/, a 404 elsewhere
        path, _, query = self.path.partition('?')
        if path == '/' and not query:
            self.send_response(302)
            self.send_header('Location', '/?series=series/series.json')
            self.end_headers()
            return None
        if path != '/' and not path.startswith('/series/'):
            self.send_error(404)
            return None
        return super().send_head()

    def list_directory(self, path):
        self.send_error(404)
        return None

    def translate_path(self, path):
        path = path.split('?', 1)[0]
        if path == '/':
            return os.path.join(HERE, 'viewer.html')
        return super().translate_path('/' + path[len('/series/'):])

    def end_headers(self):
        # the frames change with each conversion: the headset reads them again
        self.send_header('Cache-Control', 'no-store')
        super().end_headers()


def forward(port):
    """adb reverse for every headset connected; a line on what was done."""
    adb = shutil.which('adb')
    if not adb:
        return 'adb is not installed: the headset cannot reach localhost:%d' % port
    listed = subprocess.run([adb, 'devices'], capture_output=True, text=True).stdout.splitlines()[1:]
    devices = [line.split()[0] for line in listed if line.strip().endswith('device')]
    unauthorized = [line.split()[0] for line in listed if line.strip().endswith('unauthorized')]
    if not devices:
        if unauthorized:
            return 'the headset is connected but has not allowed USB debugging: allow it in the headset, then start again'
        return 'no headset is connected by USB (adb devices lists none): connect it and start again'
    for d in devices:
        subprocess.run([adb, '-s', d, 'reverse', 'tcp:%d' % port, 'tcp:%d' % port], check=True,
                       capture_output=True)
    return 'the headset%s %s reach%s localhost:%d' % ('s' if len(devices) > 1 else '', ', '.join(devices),
                                                     '' if len(devices) > 1 else 'es', port)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('series', help='the directory that series_to_gltf.py wrote, with its series.json')
    parser.add_argument('--port', type=int, default=8000)
    args = parser.parse_args()
    series = os.path.abspath(args.series)
    if not os.path.exists(os.path.join(series, 'series.json')):
        sys.exit('serve: %s has no series.json; convert a series into it first with series_to_gltf.py' % series)
    server = http.server.ThreadingHTTPServer(('127.0.0.1', args.port), functools.partial(Handler, series=series))
    print(forward(args.port), flush=True)
    print('the viewer: http://localhost:%d/  (on this machine, and in the headset\'s browser)' % args.port, flush=True)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == '__main__':
    main()

#!/bin/bash
# draw_contours.sh runs_dir initial_run optimized_run out.png work_dir
# Fig. 21: the scene of both designs at the instant of the optimized design's greatest stress in the longitudinal
# maneuver (extract.py), one screenshot of render.html per panel (shoot.js, three.js in Chrome by Playwright), and
# the panels with their colour bars (compose.py). work_dir holds node_modules, scene.js and the panels.
set -e
here=$(cd "$(dirname "$0")" && pwd); runs=$1; initial=$2; optimized=$3; target=$4; work=$5
mkdir -p "$work"; cp "$here"/{render.html,lut.js,shoot.js,package.json,package-lock.json} "$work"/
[ -d "$work/node_modules/three" ] && [ -d "$work/node_modules/playwright" ] || \
  (cd "$work" && PLAYWRIGHT_SKIP_BROWSER_DOWNLOAD=1 npm install --no-audit --no-fund --silent && \
   PLAYWRIGHT_SKIP_BROWSER_DOWNLOAD=1 npm install --no-save --no-audit --no-fund --silent playwright)
python3 -I "$here/extract.py" "$runs" "$initial" "$optimized" "$work"
export CHROME=${CHROME:-/usr/bin/google-chrome}
for d in initial optimized; do
  node "$work/shoot.js" "design=$d&field=sig&lo=0&hi=0.55&cmap=viridis&view=full" 1200 900 "$work/rv_${d}_sig.png"
  node "$work/shoot.js" "design=$d&field=sig&lo=0&hi=0.55&cmap=viridis&view=root" 1200 900 "$work/rv_${d}_root.png"
  node "$work/shoot.js" "design=$d&field=w&lo=0&hi=0.11&cmap=cividis&view=full" 1200 900 "$work/rv_${d}_w.png"
done
python3 -I "$here/compose.py" "$work" "$target"

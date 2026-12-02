"""The service's own results of a rotor run (rotor_service.rotor_results), as run_results returns them, written to a file.

    python3 -I -B service_results.py RUN_DIR OUT.json

It imports the module of the rotor service from ~/rotor-service, which is not part of this repository, so that the
packing of the series is the service's own; build_page_v52.py reads its output as the recorded run of the blade element.
"""
import json
import os
import site
import sys

sys.path.insert(0, site.getusersitepackages())
sys.path.insert(0, os.path.expanduser('~/rotor-service'))
import rotor_service  # noqa: E402

run = sys.argv[1]
out = rotor_service.rotor_results(os.path.join(run, 'rotorcraft_dynamics.jsonl'), os.path.join(run, 'rotorcraft_dynamics.log'))
json.dump(out, open(sys.argv[2], 'w'), separators=(',', ':'))
print('keys', sorted(out), 'records', sorted(out['records']))

"""Build and check every cluster of expected.txt.   usage: python run_all.py      needs Python 3.10 or newer and numpy, takes about a minute

Each row: make_harp.py writes the points, check_harp.py judges them from the points alone and asks check_rigid.py for a second opinion.
"""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
KINDS = ('harp', 'short_string', 'strut_is_string', 'one_contact', 'block', 'ten_balls')
rows = [w for w in (line.split() for line in (HERE / 'expected.txt').read_text(encoding='utf-8').splitlines()) if len(w) >= 5 and w[0] in KINDS]
good = 0
with tempfile.TemporaryDirectory() as folder:
    for kind, wanted, balls, contacts, state, *_ in rows:
        cluster = str(Path(folder, f'{kind}_{wanted}.json'))
        subprocess.run([sys.executable, str(HERE / 'make_harp.py'), wanted, cluster, kind], check=True, capture_output=True)
        o = subprocess.run([sys.executable, str(HERE / 'check_harp.py'), cluster, kind, wanted], capture_output=True, text=True)
        said = json.loads(o.stdout) if o.stdout else {'verdict': 'CRASH', 'why': o.stderr[-300:]}
        good += said['verdict'] == 'PASS'
        print(f"{said['verdict']:5} {said['why']}; second program: {str(said.get('second_opinion'))[:40]}", flush=True)
print(f'{good} of {len(rows)} as foretold')
sys.exit(good != len(rows))

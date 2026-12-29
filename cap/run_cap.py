"""Regenerate the B1 whole-line certificate and audit the exported numbers."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

if not __debug__:
    raise AssertionError('Python assertions must be enabled')
root=Path(__file__).resolve().parent
os.chdir(root)
os.environ.update(OMP_NUM_THREADS='4',OPENBLAS_NUM_THREADS='4',PYTHONDONTWRITEBYTECODE='1')
os.environ.pop('PYTHONOPTIMIZE',None)
verifier=root.parent/'verification'/'verify_certificate.py'
certificate=root/'b1_cap_certificate.json'
expected='88bd23978d2c2751eaf3c716f9a7a505ee82c814747b13f3d00d3a0cebeaba38'
assert hashlib.sha256(verifier.read_bytes()).hexdigest()==expected
start=time.perf_counter()
times={}
with Path('replay.log').open('w') as replay:
    def report(s):
        print(s,flush=True)
        print(s,file=replay,flush=True)
    def stage(name,*args):
        t=time.perf_counter()
        with Path(name+'.log').open('w') as fp:
            proc=subprocess.run([sys.executable,'-B',*args],stdout=fp,stderr=subprocess.STDOUT)
        if proc.returncode:
            report(Path(name+'.log').read_text())
            raise RuntimeError(name+' failed')
        times[name]=time.perf_counter()-t
        report(f'{name} completed in {times[name]:.3f} s')
    report('Arb whole-line B1 proof, 4 threads, verifier SHA256 '+expected)
    for name in ('constants','center','margins','matrix','bounds','radius'):
        stage(name,name+'.py')
    stage('verifier',str(verifier),'--track-a',str(certificate))
    report(Path('verifier.log').read_text().strip())
    assert json.loads(Path('verifier.log').read_text())['passed'] is True
    times['total']=time.perf_counter()-start
    Path('timings.json').write_text(json.dumps(times,indent=2)+'\n')
    report(f"PASS in {times['total']:.3f} s")

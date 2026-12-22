"""Regenerate all numerical tables, symbolic checks, and all manuscript figures."""
from pathlib import Path
from importlib.metadata import version
import csv
import os
import subprocess
import sys
from statistics import median

here = Path(__file__).resolve().parent
target = here / 'results'
target.mkdir(exist_ok=True)
if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
    raise SystemExit('Run with Python assertions enabled.')
env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
           OMP_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
def read(file):
    with (target / (file+'.csv')).open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream))

def check_tables():
    samples = read('random_triangles')
    assert len(samples)==160
    errors=[float(r['abs_relative']) for r in samples]
    print('Random shapes. Median, max, worst sample',median(errors),max(errors),errors.index(max(errors)))
    assert abs(median(errors)/8.11e-6-1) < .002
    assert abs(max(errors)-.1293) < .0001
    assert len(read('sweep'))==88
    assert len(read('network'))==152
    assert min(float(x['sigma_relative_min']) for x in read('network'))>1e-5
    cases=read('transition')
    assert len(cases)==55
    assert max(float(x['independent_relative_check']) for x in cases)<1e-7
    values=read('precise')
    assert len(values)==12
    assert max(abs(float(x['relative_difference'])) for x in values if x['t']=='1e-6')<5e-13
    noise=read('noise_metric')
    assert len(noise)==75
    assert max(float(x['relative']) for x in noise if x['t']=='0.001')<1e-6
    assert len(read('scalar_checks'))==48 and len(read('scalar_random'))==50
    assert len(read('scalar_angles'))==8
    assert len(read('mixtures'))==21 and len(read('mixture_precision'))==18
    print('Table checks passed.')

if __name__=='__main__':
    header=['Python '+sys.version.split()[0]]
    for dependency in (here/'requirements.txt').read_text().splitlines():
        mod=dependency.split('==')[0]
        header.append(mod+' '+version(mod))
    with (target/'run_log.txt').open('w',encoding='utf-8') as log:
        log.write('\n'.join(header)+'\n')
        for step in ['geometry','network','algebra','transition','precise','covariance','scalars','mixture','mixture_precision','figures']:
            print('Running '+step,flush=True)
            result=subprocess.run([sys.executable,step+'.py'],cwd=here,env=env,capture_output=True,text=True)
            log.write('\n'+step+'\n'+result.stdout+result.stderr)
            log.flush()
            if result.returncode:
                print(result.stdout,result.stderr,file=sys.stderr)
                result.check_returncode()
        check_tables()
        log.write('\nTable checks passed.\n')
    print('All calculations complete. See reproduce/results/run_log.txt.')

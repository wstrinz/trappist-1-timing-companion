import sys,os,json,hashlib
from pathlib import Path
for k in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS']:os.environ[k]='1'
if not __debug__:raise RuntimeError('Enable assertions')
ROOT=Path(__file__).resolve().parent
O=Path(os.environ.get('OBS',ROOT.parent/'trappist-observations')).resolve()
ARCHIVES=Path(os.environ.get('ARCHIVES',O)).resolve()
sys.path[:0]=[str(O/'checks'),str(O/'views'),str(O)]
def save(n,v): (ROOT/n).write_text(json.dumps(v,default=str,allow_nan=False,indent=1,sort_keys=True)+'\n')


def digest_record(v):return hashlib.sha256(json.dumps(json.loads(json.dumps(v,default=str,allow_nan=False)),sort_keys=True,separators=(',',':'),default=str).encode()).hexdigest()

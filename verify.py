"""Offline reader replay. The native enclosures are inputs."""
import tempfile,os,sys,hashlib,subprocess,zipfile,shutil,json,re
from pathlib import Path
if not __debug__:raise RuntimeError('Assertions required')
base=Path(__file__).resolve().parent
def pin(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def run():
    mode=sys.argv[1:]
    local=None
    if mode[:1] in (['--all'],['--proof']):
        if len(mode)!=3 or mode[1]!='--spitzer':
            raise SystemExit('Use --all --spitzer PATH or --proof --spitzer PATH after prepare_spitzer.py')
        local=Path(mode[2]).read_bytes()
        if hashlib.sha256(local).hexdigest()!='38c1bf9922a0437c2b3439035f9cdf06851b0d0818347cffd7a2b4f270fff71c':
            raise ValueError('Spitzer digest mismatch')
        mode=mode[:1]
    assert mode in ([],['--proof'],['--assembly'],['--all'])
    pins={}
    for line in (base/'SHA256SUMS').read_text().splitlines():
        h,n=line.split('  ')
        assert n not in pins and re.fullmatch('[0-9a-f]{64}',h) and re.fullmatch('[a-zA-Z0-9._+/-]+',n)
        f=base/n
        assert f.resolve().is_relative_to(base) and not f.is_symlink() and pin(f)==h,n
        pins[n]=h
    print('PASS inventory',len(pins),flush=True)
    if not mode:return
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp)
        for n in pins:
            if n.startswith('records-') and n.endswith('.zip'):
                if mode==['--proof']:continue
                with zipfile.ZipFile(base/n) as z:
                    for k in z.namelist():
                        assert k.endswith('.json') and (root/k).resolve().is_relative_to(root) and not (root/k).exists()
                        z.extract(k,root)
            else:
                dest=root/n
                dest.parent.mkdir(exist_ok=True,parents=True)
                assert not dest.exists()
                shutil.copyfile(base/n,dest)
        obs=root/'trappist-observations'
        if local is not None:
            with (obs/'inputs/spitzer.json').open('xb') as f:f.write(local)
        env=dict(os.environ,TRAPPIST_ARCHIVE=str(root/'archive'),OBS=str(obs),PYTHONNOUSERSITE='1',
            OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',OMP_NUM_THREADS='1')
        def call(folder,*args):
            print(folder,*args,flush=True)
            subprocess.run([sys.executable,'-B',*args],env=env,cwd=root/folder,check=True)
        if mode!=['--proof']:
            origins=json.loads((root/'origins.json').read_bytes())['files']
            for k,(_,h) in origins.items():
                assert pin(root/k)==h,k
            call('trappist-full-orbit','../assembly.py')
        if mode!=['--assembly']:
            native=json.loads((root/'nine/streams.json').read_bytes())
            for k,s in native.items():
                if isinstance(s,str):assert pin(obs/k)==s,k
                else:
                    b=(obs/k).read_bytes()
                    assert pin(obs/k)==s['hash'] and b.splitlines()[0].decode()==s['header']
                    assert b.count(b'\nG ')==s['G'] and b.count(b'\nR ')==s['R'] and b.rstrip().split(b'\n')[-1].startswith(b'Z ')
                    if 'xy_hash' in s:assert pin(obs/(k+'.xy'))==s['xy_hash']
            print('PASS stream identities and counts. Native enclosure inequalities assumed.',flush=True)
            call('injections','check_cells.py')
            call('rc2','gaussian.py')
            call('nine','historical.py','--check')
            call('nine','verify.py')
            call('rc2','verify_repeat.py')
            call('rc2','verify_arc.py')
            print('PASS conditional proof replay')
if __name__=='__main__':run()

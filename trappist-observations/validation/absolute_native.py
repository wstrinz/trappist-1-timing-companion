"""Build a diagnostic of the absolute equations. No FLINT or graph inputs."""
from pathlib import Path
import sys,os,subprocess,tempfile,hashlib
H=Path(__file__).resolve().parent
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    name=sys.argv[1]
    assert name in ('pilot','forward','reverse','ray','jac','compact','profile','widths')
    src=H/'absolute.cpp'
    data=H/('absolute-'+name+'.in')
    dest=Path(sys.argv[2])
    assert not dest.exists()
    dest.parent.mkdir(exist_ok=True,parents=True)
    step=sys.argv[3] if len(sys.argv)>3 else '0.25'
    assert step in ('0.25','0.125')
    with tempfile.TemporaryDirectory() as d:
        compiler=os.environ.get('CXX','g++')
        exe=Path(d)/'absolute'
        path=Path(d)/'output.txt'
        print('solver and input',digest(src),digest(data),flush=True)
        subprocess.run([compiler,'--version'],check=True)
        subprocess.run([compiler,'-std=c++17','-O3','-fno-fast-math','-ffp-contract=off',
                        '-Wall',str(src),'-o',str(exe)],check=True)
        subprocess.run([str(exe),str(data),str(path),step],check=True)
        assert path.read_bytes().endswith(b'complete\n')
        with dest.open('xb') as f:f.write(path.read_bytes())
        print(name,'absolute numerical trajectory',digest(dest))

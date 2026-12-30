"""Build an isolated native replay, then run a single explicitly sized job.

On Linux set FLINT_PREFIX to a prepared FLINT installation.
On Apple silicon use the three pinned conda-forge archives in validation/dist.
They are read only in the temporary directory of this job. No system install.
"""
from pathlib import Path,PurePosixPath
from hashlib import sha256
import tempfile,subprocess,sys,os,platform,json
here=Path(__file__).resolve().parent
source=here.parent.parent/'trappist-full-orbit'
LIBS={
    'libflint-3.6.0-hd22ca97_0.conda':'590765c1baa86fc4f0c59e48d8936b3b1eb5ffb45401dced63942bec85a695ef',
    'mpfr-4.2.2-h72846b0_1.conda':'6a86fe9c09d708d71508c601dec53fb7a4fbfb23e6f57a590ef832afdca738c4',
    'gmp-6.3.0-hf5e55b1_3.conda':'980cb1bbc3656d6f923d44297a2c4ab75f20482b8930c70537fd7f1ef2378894'}
def digest(p):return sha256(p.read_bytes()).hexdigest()
def unpack(d):
    import zipfile,tarfile,zstandard
    for n,sha in LIBS.items():
        p=here/'dist'/n
        assert digest(p)==sha
        with zipfile.ZipFile(p) as package:
            f=next(k for k in package.namelist() if k.startswith('pkg-'))
            with package.open(f) as file,zstandard.ZstdDecompressor().stream_reader(file) as src,tarfile.open(fileobj=src,mode='r|') as tar:
                for item in tar:
                    name=PurePosixPath(item.name)
                    assert not name.is_absolute() and '..' not in name.parts
                    if not item.isfile():continue
                    if name.parts[0]=='include' or (name.parts[0]=='lib' and name.name.endswith('.dylib')):
                        q=d/name
                        q.parent.mkdir(exist_ok=True,parents=True)
                        q.write_bytes(tar.extractfile(item).read())
    return [str(d/'lib'/k) for k in ['libflint.24.0.dylib','libmpfr.6.dylib','libgmp.10.dylib']]

def run(name,args):
    assert __debug__
    assert digest(source/'interval_flow.cpp')=='6f7634a37a51bad7edb425b1913658c09a2cedf07d794ecf09f47e913cb2487d'
    graph=source/'adm-3.graph'
    assert digest(graph)=='c338585b97fe73ee1c3875169c479c859153cd21772e813b026133dde77a135e'
    assert name in ('pilot','test','solve','checkstep')
    with tempfile.TemporaryDirectory() as temp:
        temp=Path(temp)
        if platform.system()=='Darwin':
            assert platform.machine()=='arm64'
            include=temp
            libs=unpack(temp)
        else:
            include=Path(os.environ.get('FLINT_PREFIX',Path.home()/'local'))
            libs=['-L'+str(include/'lib'),'-lflint','-lmpfr','-lgmp']
        compiler=os.environ.get('CXX','c++')
        flags=['-std=c++17','-O3','-march=native','-fno-fast-math','-ffp-contract=off','-Wall']
        print(platform.platform(),flags,flush=True)
        subprocess.run([compiler,'--version'],check=True)
        cmd=[compiler,*flags,'-I'+str(include/'include'),str(here/(name+'.cpp')),'-Wl,-rpath,'+str(include/'lib'),*libs,'-o',str(temp/name)]
        subprocess.run(cmd,check=True)
        print('Native executable built',flush=True)
        if name=='solve':
            path=Path(args[-1])
            path.parent.mkdir(exist_ok=True,parents=True)
            print('trajectory',digest(Path(args[0])),str(args[1:]),flush=True)
        subprocess.run([str(temp/name),str(graph),*args],check=True)
        if name=='solve':print('Result',digest(path),flush=True)
if __name__=='__main__':run(sys.argv[1],sys.argv[2:])

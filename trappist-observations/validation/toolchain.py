"""Local prerequisites of the optional compiled observation-window replay."""
import shutil,platform,sys
from pathlib import Path
print(platform.platform(),shutil.which('c++'),shutil.which('pkg-config'))
for p in ['/usr','/usr/local','/opt/homebrew',str(Path.home()/'local'),sys.prefix]:
    P=Path(p)
    print(p,[(n,(P/'include'/n).exists()) for n in ['flint/arb.h','mpfr.h','gmp.h']],
        [x.name for x in (P/'lib').glob('libflint*')])
try:
    import flint
    p=Path(flint.__file__).resolve().parent
    print(flint.__version__,flint.__FLINT_VERSION__)
    print([str(q.relative_to(p)) for q in p.rglob('arb.h')])
    print([q.name for q in p.parent.rglob('*.dylib') if any(n in q.name.lower() for n in ('gmp','flint','mpfr'))])
except ImportError:print("No local python-flint")

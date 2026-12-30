"""Optional reconstruction of the isolated build inputs on arm64 macOS only."""
from native import LIBS,here,digest
from urllib.request import urlopen
from hashlib import sha256
if not __debug__:raise RuntimeError('Assertions required')
d=here/'dist'
d.mkdir(exist_ok=True)
for name,expected in LIBS.items():
    f=d/name
    if not f.exists():
        url='https://conda.anaconda.org/conda-forge/osx-arm64/'+name
        with urlopen(url,timeout=120) as response:body=response.read()
        assert sha256(body).hexdigest()==expected
        with f.open('xb') as out:out.write(body)
    assert digest(f)==expected
    print(name,expected)


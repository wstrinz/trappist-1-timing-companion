"""Use the pinned Arb time integrator over independent first-order directions."""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess, hashlib, json, os

root=Path(__file__).resolve().parent
source=(root/"interval_flow.cpp").read_bytes()
assert hashlib.sha256(source).hexdigest()==json.loads((root/"native-controls.json").read_bytes())["source"]
text=source.decode()
# The auxiliary algebra has e_i*e_j=0 for every pair of tangent directions.
# Time-series products and the real Picard enclosure stay exactly as pinned.
changes=[
    ("for(int e=0;e<=d;e++)conv(at(i,d,k),a,e,b,d-e,k,0,k+1,e!=0);",
     "{conv(at(i,d,k),a,0,b,d,k,0,k+1);conv(at(i,d,k),a,d,b,0,k,0,k+1,true);}"),
    ("for(int e=1;e<d;e++)conv(dy,i,e,i,d-e,k,0,k+1,true,true);",""),
    ("for(int e=1;e<=d;e++)conv(dy,a,e,i,d-e,k,0,k+1,e!=1);",
     "conv(dy,a,d,i,0,k,0,k+1);"),
    ("degree>16","degree>44")]
for before,after in changes:
    assert text.count(before)==1
    text=text.replace(before,after)
prefix=Path(os.environ.get("FLINT_PREFIX",Path.home()/"local"))
with TemporaryDirectory() as folder:
    src=Path(folder)/"columns.cpp";src.write_text(text)
    subprocess.run(["g++","-std=c++17","-O3","-I"+str(prefix/"include"),str(src),"-L"+str(prefix/"lib"),
                    "-Wl,-rpath,"+str(prefix/"lib"),"-lflint","-lmpfr","-lgmp","-o",str(root/"column-flow")],check=True)
from node_tapes import controls
controls()

"""Reader assembly with an explicit, narrower control premise than the archived check."""
import sys,os,json
from pathlib import Path
sys.path.insert(0,str(Path.cwd()))
import verify_record as v
import full_certificate as full
if not __debug__:raise RuntimeError('Assertions required')
root=v.root
control_hash='125d70f0ea526f74dbd4b0eace396cc945809f00c6d7e0ecd26e351d9432eb08'
def source_control():
    # Mirror verify_record.mixed_solver_control except that the historical
    # executable itself is absent. Require its documented digest in the record.
    path=root/'binary64-wide-column-controls.json'
    rec=v.load(path)
    assert rec['columns']==30 and rec['normal']['columns']==14 and rec['rectangles']==4000
    assert rec['binary']==control_hash
    sources={'builder':'binary64_columns.py','extended_control':'directed-column-controls.json',
        'arithmetic_test':'directed_arithmetic_check.cpp','graph':'adm-2.graph',
        'model':'node-models/06.json','polynomial':'family-polynomial.json',
        'reference':'family-columns/planar-13-1e-16-16-40/71/006.json'}
    for key,file in sources.items():assert rec[key]==v.digest(root/file)
    assert rec['normal']['reference']==v.digest(root/'family-columns/normal-13-1e-16-14-32/71/006.json')
    assert rec['normal']['odd_graph']==v.digest(root/'odd-graph-controls.json')
    return v.digest(path)
print('PREMISE historical binary control, digest recorded only:',control_hash,flush=True)
full.mixed_solver_control=source_control
target=root/'full-range-certificate.json'
expected=target.read_bytes()
assert v.digest(target)=='b24ffcde6bfff2e3e9c1994adcf59cc3e11c67b3d0dc47a8dce32a9c42102a5d'
target.rename(root/'original.full')
full.run()
if os.name=='nt':target.write_bytes(target.read_bytes().replace(b'\r\n',b'\n'))
assert target.read_bytes()==expected
print('PASS conditional range assembly',v.digest(target))

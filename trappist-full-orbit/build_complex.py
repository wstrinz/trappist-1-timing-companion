"""Build the complex-rectangle variant of the pinned Taylor and Picard engine."""
from pathlib import Path
from tempfile import TemporaryDirectory
import hashlib, json, os, subprocess

root=Path(__file__).resolve().parent
source=(root/"interval_flow.cpp").read_bytes()
assert hashlib.sha256(source).hexdigest()==json.loads((root/"native-controls.json").read_bytes())["source"]
t=source.decode()
head,body=t.split("struct Ball {",1)
engine,tail=body.split("bool read_ball(",1)
real_io,main=tail.split("int main(",1)
engine=("struct Ball {"+engine).replace("arb_abs(","complex_abs(").replace("arb_sqrt(","analytic_sqrt(").replace("arb_add_error(","complex_pad(").replace("arb_","acb_")
helpers="""
#include <flint/acb.h>
void complex_abs(acb_ptr out,acb_srcptr value) {
    acb_abs(acb_realref(out),value,160);arb_zero(acb_imagref(out));
}
void complex_pad(acb_ptr out,acb_srcptr amount) {
    acb_add_error_arb(out,acb_realref(amount));
}
void analytic_sqrt(acb_ptr out,acb_srcptr value,slong prec) {
    if (!arb_is_positive(acb_realref(value)) && arb_contains_zero(acb_imagref(value))) {
        acb_indeterminate(out);return;
    }
    acb_sqrt(out,value,prec);
}
"""
real_io=("bool read_ball("+real_io).replace("Ball lo,hi;","RealBall lo,hi;")
bridge="""
struct RealBall {
    arb_t x; RealBall(){arb_init(x);} ~RealBall(){arb_clear(x);}
};
"""
io="""
bool read_complex(acb_ptr out,int prec){
    if(!read_ball(acb_realref(out),prec))return false;
    if(!read_ball(acb_imagref(out),prec))throw std::runtime_error("missing imaginary part");
    return true;
}
void print_complex(acb_srcptr x){print_ball(acb_realref(x));print_ball(acb_imagref(x));}
"""
main=("int main("+main).replace("arb_","acb_").replace("read_ball(","read_complex(").replace("print_ball(","print_complex(")
prefix=Path(os.environ.get("FLINT_PREFIX",Path.home()/"local"))
with TemporaryDirectory() as folder:
    path=Path(folder)/"complex.cpp";path.write_text(head+helpers+engine+bridge+real_io+io+main)
    subprocess.run(["g++","-std=c++17","-O3","-I"+str(prefix/"include"),str(path),
                    "-L"+str(prefix/"lib"),"-Wl,-rpath,"+str(prefix/"lib"),"-lflint","-lmpfr","-lgmp",
                    "-o",str(root/"complex-flow")],check=True)
from complex_domain import fixture
fixture()

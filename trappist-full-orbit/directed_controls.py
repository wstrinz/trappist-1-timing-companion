"""Record independent sharp-endpoint arithmetic checks of the directed solver."""
from native_flow import *
from tempfile import TemporaryDirectory
import os

def run():
    ctrl=read(ROOT/"directed-column-controls.json")
    assert ctrl["header"]==sha(ROOT/"directed_columns.hpp") and ctrl["binary"]==sha(ROOT/"directed-column-flow")
    src=ROOT/"directed_arithmetic_check.cpp"
    prefix=Path(os.environ.get("FLINT_PREFIX",Path.home()/"local"))
    with TemporaryDirectory() as folder:
        exe=Path(folder)/"check"
        subprocess.run(["g++","-std=c++17","-O3","-fno-fast-math","-frounding-math","-ffp-contract=off",
                        "-I"+str(prefix/"include"),str(src),"-L"+str(prefix/"lib"),"-Wl,-rpath,"+str(prefix/"lib"),
                        "-lflint","-lmpfr","-lgmp","-o",str(exe)],check=True)
        subprocess.run([str(exe)],check=True)
    path=ROOT/"directed-arithmetic-controls.json"
    path.write_text(json.dumps(dict(physical_control=sha(ROOT/"directed-column-controls.json"),test=sha(src),
                                   binary=ctrl["binary"],header=ctrl["header"],rectangles=4000),indent=2))
if __name__=="__main__":run()

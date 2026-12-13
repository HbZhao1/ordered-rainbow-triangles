"""Cross-check Appendix A by testing each j explicitly in the linear test."""
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
base = Path(__file__).resolve().parent
code = (base / "unified.cpp").read_text()
start = code.index("                Int limit=i+")
end = code.index("\n            }", start)
code = code[:start] + """                if (i == 0) {
                    if (5*j > p*J) return false;
                } else if ((5*(j-i)-p*J)*R >= P*i) return false;
                ++j;""" + code[end:]
with TemporaryDirectory() as folder:
    out=Path(folder)
    (out/"paths.cpp").write_text(code)
    run(["g++","-O3","-std=c++17",str(out/"paths.cpp"),"-o",str(out/"check")],check=True)
    result=run([str(out/"check")],check=True,stdout=-1).stdout
    if result!=(base/"unified.log").read_bytes():
        raise RuntimeError("The unskipped computation differs from unified.log")
    print(result.decode().strip())
    print("All Appendix A results match without jumps in j.")


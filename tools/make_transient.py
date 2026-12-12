"""Make a transient (URANS) continuation of a converged steady/LTS boiler case.

python tools/make_transient.py <steady_case> <new_case> [--end 60] [--avg_start 20] [--dt 0.005] [--max_co 2]
                               [--n_outer 2] [--write 5] [--np 4]

- copies constant/ and system/, the latest reconstructed time becomes time 0 of the new case;
- ddt backward, PIMPLE (nOuter, no under-relaxation), adjustable time step by maxCo;
- probes (thermocouples etc.) written every time step -> history for the DCS comparison;
- fieldAverage of U, T, p_rgh (mean + prime2Mean) from --avg_start;
- all field files ascii (views read them directly).
Steam temperatures / sprays stay as in the steady case (heat exchange model is unchanged).
"""
import argparse
import re
import shutil
from pathlib import Path

ap = argparse.ArgumentParser()
ap.add_argument("src")
ap.add_argument("dst")
ap.add_argument("--end", type=float, default=60.0)
ap.add_argument("--avg_start", type=float, default=20.0)
ap.add_argument("--dt", type=float, default=0.005)
ap.add_argument("--max_co", type=float, default=2.0)
ap.add_argument("--n_outer", type=int, default=2)
ap.add_argument("--write", type=float, default=5.0)
ap.add_argument("--np", type=int, default=4)
a = ap.parse_args()
src, dst = Path(a.src), Path(a.dst)
times = [p for p in src.iterdir() if p.is_dir() and re.fullmatch(r"[0-9.e+-]+", p.name) and float(p.name) > 0]
last = max(times, key=lambda p: float(p.name))
dst.mkdir(parents=True)
shutil.copytree(src / "constant", dst / "constant")
shutil.copytree(src / "system", dst / "system")
shutil.copy(src / "case_info.txt", dst / "case_info.txt")
shutil.copytree(last, dst / "0", ignore=shutil.ignore_patterns("uniform", "rDeltaT", "C", "Ccx", "Ccy", "Ccz", "Vc",
                                                                   "wallHeatFlux"))
(dst / "case_info.txt").open("a").write(f"transient_from {src}/{last.name}\n")

# ---- fvSchemes: time derivative
fs = (dst / "system/fvSchemes").read_text()
fs = re.sub(r"ddtSchemes\s*\{[^}]*\}", "ddtSchemes\n{\n    default         backward;\n}", fs)
(dst / "system/fvSchemes").write_text(fs)

# ---- fvSolution: PIMPLE without LTS keys, no under-relaxation (Final everywhere)
fv = (dst / "system/fvSolution").read_text()
fv = re.sub(r"PIMPLE\s*\{[^}]*\}",
            "PIMPLE\n{\n    momentumPredictor yes;\n    nNonOrthogonalCorrectors 1;\n"
            f"    nOuterCorrectors {a.n_outer};\n    nCorrectors     2;\n}}", fv)
fv = re.sub(r"relaxationFactors\s*\{.*\}\s*$",
            "relaxationFactors\n{\n    equations\n    {\n        \".*\"            1;\n    }\n}\n", fv, flags=re.S)
(dst / "system/fvSolution").write_text(fv)

# ---- controlDict
cd = (dst / "system/controlDict").read_text()
rep = {"startFrom": "startTime", "startTime": "0", "endTime": f"{a.end:g}", "deltaT": f"{a.dt:g}",
       "writeControl": "adjustableRunTime", "writeInterval": f"{a.write:g}", "purgeWrite": "0"}
head, func = cd.split("functions", 1)
for k, v in rep.items():
    head = re.sub(rf"^{k}\s+[^;]+;", f"{k:<16}{v};", head, flags=re.M)
head = head.rstrip() + f"\n\nadjustTimeStep  yes;\nmaxCo           {a.max_co:g};\nmaxDeltaT       0.05;\n\n"
# probes every time step; surface monitors every 5 steps
func = re.sub(r"(tc\s*\{[^}]*?writeInterval\s+)\d+", r"\g<1>1", func, flags=re.S)
func = re.sub(r"writeInterval   10;", "writeInterval   5;", func)
avg = f"""
    fieldAverage1
    {{
        type            fieldAverage;
        libs            ("libfieldFunctionObjects.so");
        writeControl    writeTime;
        timeStart       {a.avg_start:g};
        fields
        (
            U {{ mean on; prime2Mean on; base time; }}
            T {{ mean on; prime2Mean on; base time; }}
            p_rgh {{ mean on; prime2Mean off; base time; }}
        );
    }}
"""
func = func.replace("{", "{" + avg, 1)
(dst / "system/controlDict").write_text(head + "functions" + func)

dp = (dst / "system/decomposeParDict").read_text()
dp = re.sub(r"numberOfSubdomains\s+\d+;", f"numberOfSubdomains {a.np};", dp)
(dst / "system/decomposeParDict").write_text(dp)
print("transient case:", dst, "from", last)

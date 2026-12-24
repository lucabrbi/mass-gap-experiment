"""Helpers shared by the drivers: build and call the C simulator, jackknife errors."""
import json, os, subprocess
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BIN = os.path.join(HERE, "bin", "lgt")
RES = os.path.join(HERE, "results")

def build():
    src = os.path.join(HERE, "src", "lgt.c")
    os.makedirs(os.path.dirname(BIN), exist_ok=True)
    if not os.path.exists(BIN) or os.path.getmtime(BIN) < os.path.getmtime(src):
        subprocess.run(["clang", "-O3", "-ffast-math", "-mcpu=native", "-Wall", "-o", BIN, src, "-lm"], check=True)

def run(**kw):
    """run(L=8, beta=2.3, bc='cold', u1=True, ...) -> dict of the simulator's JSON output."""
    a = [BIN]
    for k, v in kw.items():
        if v is True: a.append("-" + k)
        elif v is False or v is None: pass
        elif isinstance(v, (tuple, list)): a += ["-" + k] + [str(x) for x in v]
        else: a += ["-" + k, str(v)]
    r = subprocess.run(a, capture_output=True, text=True)
    if r.returncode: raise RuntimeError(r.stderr)
    return json.loads(r.stdout)

def pmap(jobs, workers=5):
    with ThreadPoolExecutor(workers) as ex:
        return list(ex.map(lambda j: run(**j), jobs))

def err(x):
    x = np.asarray(x, float)
    return x.mean(), x.std(ddof=1) / np.sqrt(len(x))

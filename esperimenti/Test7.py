import tarfile
import numpy as np
import hashlib
import json
from pathlib import Path

archive = Path("dati/KiDS/rar.tar")
name = "Fig-4-C1_RAR-GAMA-isolated"

with tarfile.open(archive) as t:
    d = np.loadtxt(t.extractfile(
        name + "_Nobins.txt"))
    c = np.loadtxt(t.extractfile(
        name + "_covmatrix.txt"))

x = d[:,0]
bias = d[:,4]

assert np.all(x > 0)
assert np.all(bias > 0)

K = 4 * 6.67430e-11 * 1.98847e30 / (
    3.085677581e16**2
)

y = K*d[:,1]/bias
err = K*d[:,3]/bias

n = len(x)
C = np.full((n,n),np.nan)

z = np.unique(c[:,2:4])
assert len(z) == n

order = np.argsort(x)
xs = x[order]

tol = 0.50001 * 10.0**(
    np.floor(np.log10(xs))-4
)

assert np.all(abs(xs-z) <= tol)

lookup = dict(zip(z,order))

for row in c:
    i,j = lookup[row[2]],lookup[row[3]]
    assert np.isnan(C[i,j])
    assert row[6] > 0
    C[i,j] = K*K*row[4]/row[6]

assert np.all(np.isfinite(C))
x[order] = z

print("15 coordinate validate")
print("225 covarianze validate")

C = np.where(np.isnan(C),C.T,C)

assert np.all(np.isfinite(C))
assert np.allclose(C,C.T,rtol=1e-5,atol=0)

C = (C+C.T)/2
L = np.linalg.cholesky(C)

a0 = 1.2e-10
rar = x/(-np.expm1(-np.sqrt(x/a0)))

def whiten(v):
    return np.linalg.solve(L,v)

def chi2(model):
    z = whiten(y-model)
    return float(z@z)

u = whiten(rar)
v = whiten(y)

A = float((u@v)/(u@u))
sigma = float(1/np.sqrt(u@u))

report = {
    "dataset": name,
    "sha256": hashlib.sha256(
        archive.read_bytes()).hexdigest(),
    "h70": 1.0,
    "punti": n,
    "a0": a0,
    "chi2_Newton": chi2(x),
    "chi2_RAR": chi2(rar),
    "chi2_modello_A": chi2(A*rar),
    "A": A,
    "errore_statistico_A": sigma,
    "scostamento_sigma": (A-1)/sigma,
    "scarto_errori_covarianza": float(
        np.max(abs(np.sqrt(np.diag(C))/err-1))
    )
}

Path("risultati").mkdir(exist_ok=True)

Path("risultati/Test7.json").write_text(
    json.dumps(report,indent=2)
)

print("=== EINSTEIN GRAVITY LAB ===")
print(json.dumps(report,indent=2))
print("TEST 7 COMPLETATO")

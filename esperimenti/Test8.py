import numpy as np
import runpy
import math

t = runpy.run_path("Test7.py")

x,y,C = t["x"],t["y"],t["C"]
a0 = t["a0"]
chi2 = t["chi2"]
whiten = t["whiten"]

def model(dex):
    g = x*10**dex
    return g/(-np.expm1(-np.sqrt(g/a0)))

print("\n=== TEST 8 ===")
print("Chi2 RAR ridotto:",chi2(model(0))/len(x))
print("Chi2 deep MOND ridotto:",
      chi2(np.sqrt(a0*x))/len(x))
print("Chi2 RAR solo diagonale:",
      np.sum((y-model(0))**2/np.diag(C))/len(x))

v = whiten(y)

for dex in [-0.2,-0.1,0,0.1,0.2]:
    m = model(dex)
    u = whiten(m)
    A = (u@v)/(u@u)
    sigma = 1/np.sqrt(u@u)
    print("DEX:",dex,
          "A:",round(A,6),
          "Sigma:",round((A-1)/sigma,6),
          "Chi2:",round(chi2(m),6))

grid = np.linspace(-0.2,0.2,401)
best = min(grid,key=lambda d:chi2(model(d)))

print("Correzione massa migliore:",best,"dex")
print("Fattore massa:",10**best)
print("Chi2 minimo:",chi2(model(best)))
print("TEST 8 COMPLETATO")

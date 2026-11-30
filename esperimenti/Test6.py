import runpy
import random
import math
import io
import contextlib
from statistics import mean

with contextlib.redirect_stdout(io.StringIO()):
    t = runpy.run_path("Test5.py")

galaxies = t["galaxies"]
fit = t["fit"]
mse = t["mse"]

names = sorted(
    n for n in galaxies if n != "NGC3198"
)

random.Random(42).shuffle(names)

errors_rar = []
errors_h5 = []

for i in range(5):
    test = names[i::5]
    train = [n for n in names if n not in test]

    if "NGC3198" in galaxies:
        train.append("NGC3198")

    fit.__globals__["train"] = train

    rar = fit(False)
    h5 = fit(True)

    e1 = [mse(n,rar) for n in test]
    e2 = [mse(n,h5) for n in test]

    errors_rar.extend(e1)
    errors_h5.extend(e2)

    print("Gruppo",i+1,
          "RAR:",round(math.sqrt(mean(e1)),6),
          "H5:",round(math.sqrt(mean(e2)),6),
          "Beta:",round(h5[1],6))

r1 = math.sqrt(mean(errors_rar))
r2 = math.sqrt(mean(errors_h5))

print("\n=== TEST 6 ===")
print("Galassie:",len(errors_rar))
print("RMSE RAR:",round(r1,6))
print("RMSE H5:",round(r2,6))
print("Miglioramento %:",round(100*(1-r2/r1),4))
print("TEST 6 COMPLETATO")

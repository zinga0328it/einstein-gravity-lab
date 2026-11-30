import runpy
import io
import contextlib
import numpy as np

with contextlib.redirect_stdout(io.StringIO()):
    t = runpy.run_path("Test30.py")

A = t["A"]
a0 = t["a0"]
mid = np.where(abs(A)<=0.400001)[0]
tau = np.array([0,.025,.05,.075,.1,.15,.2,.3,.4])

W = np.zeros((len(mid),len(tau),len(A)))

for i,j in enumerate(mid):
    W[i,0,j] = 1

    for k,s in enumerate(tau[1:],1):
        w = np.exp(-0.5*((A-A[j])/s)**2)
        W[i,k] = w/w.sum()

with np.errstate(divide="ignore"):
    logW = np.log(W)

def score(item,nu):
    L,pred,base,P,pm,obs = item

    Z = np.linalg.solve(L,obs-base)

    Q = np.maximum(
        np.sum(P*P,axis=1)-2*(P@Z)+Z@Z,0
    )

    if nu is None:
        ll = -0.5*Q
    else:
        ll = -(nu+len(obs))/2*np.log1p(Q/(nu-2))

    ll = ll.reshape(len(A),len(pm))

    ll = np.logaddexp.reduce(
        ll+np.log(pm)[None,:],axis=1
    )

    return np.logaddexp.reduce(
        logW+ll[None,None,:],axis=2
    )

for label,nu in [
    ("Gaussiano",None),
    ("Student 10",10),
    ("Student 4",4)
]:
    cal = np.array([
        score(x,nu) for x in t["sample"]
    ]).sum(axis=0)

    i = np.argmax(cal[:,0])
    j,k = np.unravel_index(
        np.argmax(cal),cal.shape
    )

    d = []

    for item in t["validation"]:
        s = score(item,nu)
        d.append(s[j,k]-s[i,0])

    d = np.array(d)
    rng = np.random.default_rng(42)

    boot = rng.choice(
        d,(10000,len(d))
    ).mean(axis=1)

    print("\nMODELLO:",label)
    print("a0 fisso:",a0*10**A[mid[i]])
    print("Dispersione:",tau[k])
    print("Vantaggio medio:",d.mean())
    print("Vantaggio mediano:",np.median(d))
    print("Galassie favorevoli:",sum(d>0))
    print("Senza i 5 maggiori vantaggi:",
          np.sort(d)[:-5].mean())
    print("Bootstrap 95%:",
          np.quantile(boot,[.025,.975]))

print("\nSUPER TEST 31 COMPLETATO")

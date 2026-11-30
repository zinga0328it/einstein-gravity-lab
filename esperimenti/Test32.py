import runpy
import io
import contextlib
import numpy as np

with contextlib.redirect_stdout(io.StringIO()):
    t = runpy.run_path("Test30.py")

A,a0 = t["A"],t["a0"]
mid = np.where(abs(A)<=0.400001)[0]
tau = np.array([0,.025,.05,.075,.1,.15,.2,.3,.4])

N = 499
nu = 4
rng = np.random.default_rng(2032)

W = np.zeros((len(mid),len(tau),len(A)))

for i,j in enumerate(mid):
    W[i,0,j] = 1

    for k,s in enumerate(tau[1:],1):
        w = np.exp(-0.5*((A-A[j])/s)**2)
        W[i,k] = w/w.sum()

def score(item,Z):
    L,pred,base,P,pm,obs = item

    Q = np.maximum(
        np.sum(P*P,axis=1)[:,None]
        -2*(P@Z)
        +np.sum(Z*Z,axis=0),0
    )

    ll = -(nu+len(obs))/2*np.log1p(Q/(nu-2))
    ll = ll.reshape(len(A),len(pm),-1)

    ll = np.logaddexp.reduce(
        ll+np.log(pm)[None,:,None],axis=1
    )

    peak = ll.max(axis=0)

    p = W.reshape(-1,len(A))@np.exp(ll-peak)
    out = np.log(np.maximum(p,1e-300))+peak

    with np.errstate(divide="ignore"):
        for i,j in zip(*np.where(p<1e-280)):
            out[i,j] = np.logaddexp.reduce(
                np.log(W.reshape(-1,len(A))[i])
                +ll[:,j]
            )

    out = out.reshape(len(mid),len(tau),-1)
    out[:,0] = ll[mid]

    return out

def observed(items):
    total = 0

    for item in items:
        L,pred,base,P,pm,obs = item
        Z = np.linalg.solve(L,obs-base)
        total += score(item,Z[:,None])

    return total

cal = observed(t["sample"])
val = observed(t["validation"])

i = np.argmax(cal[:,0,0])
j,k = np.unravel_index(
    np.argmax(cal[:,:,0]),cal.shape[:2]
)

center = mid[i]
real = (
    val[j,k,0]-val[i,0,0]
)/len(t["validation"])

print("=== SUPER TEST 32 ===",flush=True)
print("Galassie verifica:",len(t["validation"]))
print("Vantaggio reale:",real)
print("Dispersione reale candidata:",tau[k])

def simulate(items,scatter):
    total = 0

    for item in items:
        L,pred,base,P,pm,obs = item

        if scatter==0:
            ia = np.full(N,center)
        else:
            p = np.exp(
                -0.5*((A-A[center])/scatter)**2
            )
            p /= p.sum()
            ia = rng.choice(len(A),N,p=p)

        im = rng.choice(len(pm),N,p=pm)

        mu = P[ia*len(pm)+im].T

        noise = rng.normal(size=(len(obs),N))
        noise *= np.sqrt(
            (nu-2)/rng.chisquare(nu,N)
        )

        total += score(item,mu+noise)

    return total

def experiment(scatter):
    C = simulate(t["sample"],scatter)
    V = simulate(t["validation"],scatter)

    col = np.arange(N)
    i = np.argmax(C[:,0,:],axis=0)
    j = np.argmax(C.reshape(-1,N),axis=0)

    return (
        V.reshape(-1,N)[j,col]-V[i,0,col]
    )/len(t["validation"])

null = experiment(0)
threshold = np.quantile(null,.95)

print("Soglia 95%:",threshold,flush=True)
print("p-value Monte Carlo:",
      (1+sum(null>=real))/(N+1),flush=True)

alt = experiment(.2)

print("Capacita di rilevamento:",
      100*np.mean(alt>threshold),"%")

print("SUPER TEST 32 COMPLETATO")

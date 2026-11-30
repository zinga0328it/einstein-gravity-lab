import runpy
import io
import contextlib
import numpy as np
import zipfile

with contextlib.redirect_stdout(io.StringIO()):
    t = runpy.run_path("Test34.py")

p = t["p"]
m,pm = t["m"],t["pm"]
scales,pa = t["scales"],t["pa"]
KPC,nu,amp = t["KPC"],t["nu"],t["amp"]

center = np.argmin(abs(np.log(
    scales/p["a0_variabile_centrale"]
)))

N = 999
rng = np.random.default_rng(2036)
total = np.zeros((2,1+3*N))

def score(P,Z):
    out = []

    for start in range(0,Z.shape[1],128):
        y = Z[:,start:start+128]

        Q = np.maximum(
            np.sum(P*P,axis=1)[:,None]
            -2*(P@y)
            +np.sum(y*y,axis=0),0
        )

        ll = -(nu+P.shape[1])/2*np.log1p(
            Q/(nu-2)
        )

        ll = ll.reshape(len(scales),len(m),-1)

        ll = np.logaddexp.reduce(
            ll+np.log(pm)[None,:,None],axis=1
        )

        var = np.logaddexp.reduce(
            ll+np.log(pa)[:,None],axis=0
        )

        out.extend(var-ll[center])

    return np.array(out)

count = 0

with zipfile.ZipFile("dati/ATLAS3D/rotmod.zip") as z:
    for file in sorted(z.namelist()):
        if not file.endswith("_rotmod.dat"):
            continue

        name = file.split("_")[0]

        r,v,e,gas,disk,bulge = np.loadtxt(
            io.BytesIO(z.read(file))
        ).T

        dist,ed,_,inc,ei = t["meta"][name][:5]

        star = 0.8*(disk**2+bulge**2)

        gb = (
            gas*abs(gas)+10**m[:,None]*star
        )*1e6/(r*KPC)

        lr = np.log(r)

        C = np.diag((e/v)**2)
        C += amp**2*np.exp(
            -abs(lr[:,None]-lr[None,:])
        )
        C += (0.5*ed/dist)**2

        si = np.deg2rad(ei)/np.tan(np.deg2rad(inc))
        C[1,1] += si**2

        L = np.linalg.cholesky(C)

        pred = 0.5*np.log(
            t["rar"](gb[None,:,:],scales[:,None,None])
            *r*KPC/1e6
        )

        def simulate(variable):
            ia = (
                rng.choice(len(scales),N,p=pa)
                if variable else np.full(N,center)
            )

            im = rng.choice(len(m),N,p=pm)

            noise = L@rng.normal(size=(2,N))
            noise *= np.sqrt(
                (nu-2)/rng.chisquare(nu,N)
            )

            return pred[ia,im].T+noise

        Y = np.column_stack((
            np.log(v),
            simulate(False),
            simulate(False),
            simulate(True)
        ))

        base = pred[center,len(m)//2]
        P = pred.reshape(-1,2)-base
        Y = Y-base[:,None]

        total[0] += score(
            np.linalg.solve(L,P.T).T,
            np.linalg.solve(L,Y)
        )

        D = np.array([-1.,1.])
        sd = np.sqrt(D@C@D)

        total[1] += score(
            (P@D/sd)[:,None],
            (D@Y/sd)[None,:]
        )

        count += 1

assert count==16

total /= count

print("=== SUPER TEST 36 ===")
print("Galassie:",count)
print("Cataloghi simulati:",3*N)

for label,d in zip(
    ["Velocita assolute","Forma della curva"],total
):
    real = d[0]
    null = d[1:N+1]
    check = d[N+1:2*N+1]
    alt = d[2*N+1:]

    threshold = np.quantile(null,.95)

    print("\nMETODO:",label)
    print("Vantaggio reale:",real)
    print("Soglia 95%:",threshold)
    print("p-value:",(1+sum(null>=real))/(N+1))
    print("Falsi positivi %:",100*np.mean(check>threshold))
    print("Sensibilita %:",100*np.mean(alt>threshold))

print("\nSUPER TEST 36 COMPLETATO")

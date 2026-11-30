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
individual = []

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

        absolute = score(
            np.linalg.solve(L,P.T).T,
            np.linalg.solve(L,Y)
        )

        D = np.array([-1.,1.])
        sd = np.sqrt(D@C@D)

        shape = score(
            (P@D/sd)[:,None],
            (D@Y/sd)[None,:]
        )

        individual.append([absolute,shape])
        count += 1

assert count==16



z = np.array(individual)
rng = np.random.default_rng(2038)
B = 5000

def draw(method,n,start,end):
    g = rng.integers(0,count,(B,n))
    k = rng.integers(start,end,(B,n))
    return z[g,method,k].mean(axis=1)

print("=== SUPER TEST 38 ===")

for n in [16,128,192,256,512]:
    print("\nGALASSIE:",n)

    for method,label in enumerate(
        ["Assolute","Forma"]
    ):
        a = draw(method,n,1,N+1)
        b = draw(method,n,N+1,2*N+1)

        c = draw(method,n,1,2*N+1)
        d = draw(method,n,1,2*N+1)

        alt = draw(method,n,2*N+1,3*N+1)

        qa = np.quantile(a,.95)
        qb = np.quantile(b,.95)
        qc = np.quantile(c,.95)

        print(label)
        print("Falsi positivi A-B:",
              100*np.mean(b>qa))
        print("Falsi positivi B-A:",
              100*np.mean(a>qb))
        print("Falsi positivi aggregati:",
              100*np.mean(d>qc))
        print("Sensibilita aggregata:",
              100*np.mean(alt>qc))

print("SUPER TEST 38 COMPLETATO")

# === IFAC revision: exact verification of the INTEGER Lyapunov certificates (Proposition 3, Table A.2) ===
# Pure exact rational arithmetic (Python fractions). Output: JSON + this script, saved on Drive and downloaded as ZIP.
import os, json, zipfile
from fractions import Fraction as F
from google.colab import drive, files
drive.mount('/content/drive')
OUT = '/content/drive/MyDrive/IFAC_revision/memory3_integer'
os.makedirs(OUT, exist_ok=True)

q = F(9, 10); r = 1 - q
H = [F(1977, 1000), F(143, 125), F(741, 250)]   # h_0, h_1, h_2
L = [F(21, 100), F(179, 1000), F(9, 200)]       # ell_0, ell_1, ell_2
CERTS = {'6/5': (F(6, 5), [[22, 5], [5, 2]]),
         '3':   (F(3),    [[50, -37], [-37, 33]])}

def moments(a):
    al, be, A, B = F(1), F(0), [], []
    for j in range(3):                      # alpha_{g+1} = a alpha_g - h_g, beta_{g+1} = a beta_g - ell_g
        al = a*al - H[j]; be = a*be - L[j]; A.append(al); B.append(be)
    w = [q*r**g for g in range(3)]          # Pr(G = g+1) = q r^g, g = 0,1,2
    t2 = q*r**3*a**2/(1 - r*a**2)           # geometric tails for G >= 4 (alpha_G = a^{G-3} alpha_3)
    t1 = q*r**3*a/(1 - r*a)
    m = dict(A2=sum(w[i]*A[i]**2 for i in range(3)) + t2*A[2]**2,
             AB=sum(w[i]*A[i]*B[i] for i in range(3)) + t2*A[2]*B[2],
             B2=sum(w[i]*B[i]**2 for i in range(3)) + t2*B[2]**2,
             A1=sum(w[i]*A[i] for i in range(3)) + t1*A[2],
             B1=sum(w[i]*B[i] for i in range(3)) + t1*B[2])
    return A, B, m

report = {}
for name, (a, Pint) in CERTS.items():
    assert r*a**2 < 1
    A, B, m = moments(a)
    p, s, t = F(Pint[0][0]), F(Pint[0][1]), F(Pint[1][1])
    TP = [[p*m['A2'] + 2*s*m['A1'] + t, p*m['AB'] + s*m['B1']],
          [p*m['AB'] + s*m['B1'],       p*m['B2']]]          # E[C_G^T P C_G]
    Q = [[p - TP[0][0], s - TP[0][1]], [s - TP[1][0], t - TP[1][1]]]
    detP = p*t - s*s; detQ = Q[0][0]*Q[1][1] - Q[0][1]*Q[1][0]
    trP = p + t; trQ = Q[0][0] + Q[1][1]
    delta = detQ/(trQ*trP)
    ok = p > 0 and detP > 0 and Q[0][0] > 0 and detQ > 0 and delta > 0
    print(f'a = {name}:  P = {Pint}  detP = {detP}  |  Q = [[{float(Q[0][0]):.4f}, {float(Q[0][1]):.4f}], '
          f'[{float(Q[1][0]):.4f}, {float(Q[1][1]):.4f}]]  detQ = {float(detQ):.4f}  delta = {float(delta):.4f}  ->  certified: {ok}')
    assert ok
    report[name] = dict(a=str(a), q=str(q), P=Pint, detP=str(detP),
                        Q=[[str(x) for x in row] for row in Q], detQ=str(detQ), delta=str(delta),
                        Q_decimal=[[float(x) for x in row] for row in Q], detQ_decimal=float(detQ),
                        delta_decimal=float(delta), certified_exact=ok)

jpath = os.path.join(OUT, 'memory3_integer_certificates.json')
json.dump(report, open(jpath, 'w'), indent=2)
spath = os.path.join(OUT, 'verify_memory3_integer.py')
try:
    open(spath, 'w').write(_ih[-1])        # the source of this cell (Colab/IPython input history)
except Exception as e:
    print('could not save cell source:', e)
zpath = os.path.join(OUT, 'memory3_integer_certificates.zip')
with zipfile.ZipFile(zpath, 'w') as z:
    z.write(jpath, os.path.basename(jpath))
    if os.path.exists(spath): z.write(spath, os.path.basename(spath))
files.download(zpath)
print('Saved to', OUT)
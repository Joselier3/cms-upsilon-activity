"""Toy: probability that a transition pion (Y(nS)->Y(mS) pi+ pi-) lands inside a muon isolation cone, vs Upsilon pT."""
import numpy as np, json
rng = np.random.default_rng(5)
MPI, MMU = 0.13957, 0.105658
MS = {1: 9.4603, 2: 10.02326, 3: 10.3552}
def boost(p, bx, by, bz):
    """p: (E,px,py,pz) arrays in rest frame of parent, boost with parent velocity (bx,by,bz)"""
    b2 = bx**2 + by**2 + bz**2; g = 1 / np.sqrt(1 - b2); bp = bx * p[1] + by * p[2] + bz * p[3]
    g2 = np.where(b2 > 0, (g - 1) / b2, 0)
    return np.array([g * (p[0] + bp), p[1] + g2 * bp * bx + g * bx * p[0], p[2] + g2 * bp * by + g * by * p[0], p[3] + g2 * bp * bz + g * bz * p[0]])
def iso(n):
    c = rng.uniform(-1, 1, n); s = np.sqrt(1 - c * c); f = rng.uniform(0, 2 * np.pi, n); return s * np.cos(f), s * np.sin(f), c
def two(M, m1, m2, n):
    p = np.sqrt(np.maximum((M**2 - (m1 + m2)**2) * (M**2 - (m1 - m2)**2), 0)) / (2 * M); x, y, z = iso(n)
    return np.array([np.sqrt(p * p + m1 * m1), p * x, p * y, p * z]), np.array([np.sqrt(p * p + m2 * m2), -p * x, -p * y, -p * z])
def run(hi, lo, n=3000000, mpipi_power=2):
    M, m = MS[hi], MS[lo]
    # parent kinematics
    pt = rng.uniform(7, 32, n); y = rng.uniform(-1.4, 1.4, n); ph = rng.uniform(0, 2 * np.pi, n)
    mt = np.sqrt(M * M + pt * pt); E = mt * np.cosh(y); P = np.array([E, pt * np.cos(ph), pt * np.sin(ph), mt * np.sinh(y)])
    # 3-body: sample m_pipi with phase space x matrix-element weight
    mpp = rng.uniform(2 * MPI, M - m, n)
    q = np.sqrt(np.maximum((M**2 - (mpp + m)**2) * (M**2 - (mpp - m)**2), 0)) / (2 * M); k = np.sqrt(np.maximum(mpp**2 / 4 - MPI**2, 0))
    w = q * k * (mpp**2 - 2 * MPI**2)**mpipi_power if mpipi_power else q * k
    x, yy, z = iso(n); ups = np.array([np.sqrt(q * q + m * m), q * x, q * yy, q * z]); pp = np.array([np.sqrt(q * q + mpp**2), -q * x, -q * yy, -q * z])
    x, yy, z = iso(n); a = np.array([mpp / 2, k * x, k * yy, k * z]); b = np.array([mpp / 2, -k * x, -k * yy, -k * z])
    a = boost(a, *(pp[1:] / pp[0])); b = boost(b, *(pp[1:] / pp[0]))
    x, yy, z = iso(n); pm = np.sqrt(m * m / 4 - MMU**2); m1 = np.array([np.full(n, m / 2), pm * x, pm * yy, pm * z]); m2 = np.array([np.full(n, m / 2), -pm * x, -pm * yy, -pm * z])
    m1 = boost(m1, *(ups[1:] / ups[0])); m2 = boost(m2, *(ups[1:] / ups[0]))
    L = lambda v: boost(v, *(P[1:] / P[0]))
    ups, a, b, m1, m2 = L(ups), L(a), L(b), L(m1), L(m2)
    kin = lambda v: (np.hypot(v[1], v[2]), np.arcsinh(v[3] / np.hypot(v[1], v[2])), np.arctan2(v[2], v[1]))
    upt, _, uphi = kin(ups); uy = 0.5 * np.log((ups[0] + ups[3]) / (ups[0] - ups[3]))
    K = [kin(v) for v in (a, b, m1, m2)]
    acc = (abs(uy) < 1.2) & (K[2][0] > 3.5) & (K[3][0] > 3.5) & (abs(K[2][1]) < 2.4) & (abs(K[3][1]) < 2.4)
    dr = lambda u, v: np.hypot(u[1] - v[1], (u[2] - v[2] + np.pi) % (2 * np.pi) - np.pi)
    out = {}
    for thr in (0.0, 0.3, 0.5, 0.7):
        hit = np.zeros(n, bool); hitl = np.zeros(n, bool); hitt = np.zeros(n, bool)
        lead2 = K[2][0] >= K[3][0]
        for pi in K[:2]:
            ok = (pi[0] > thr) & (abs(pi[1]) < 2.5)
            h2 = ok & (dr(pi, K[2]) < 0.3); h3 = ok & (dr(pi, K[3]) < 0.3)
            hit |= h2 | h3; hitl |= np.where(lead2, h2, h3); hitt |= np.where(lead2, h3, h2)
        rows = []
        for lo_, hi_ in ((8, 11.5), (11.5, 18), (18, 28)):
            s = acc & (upt >= lo_) & (upt < hi_); ww = w[s]
            rows.append([float((ww * hit[s]).sum() / ww.sum()), float((ww * hitl[s]).sum() / ww.sum()), float((ww * hitt[s]).sum() / ww.sum())])
        out['thr%.1f' % thr] = rows
    s = acc & (upt > 11.5) & (upt < 18)
    out['pion_pt_mean_11.5-18'] = float((w[s] * K[0][0][s]).sum() / w[s].sum())
    return out
R = {}
for hi, lo, pw in ((2, 1, 2), (3, 1, 0), (3, 2, 0)):
    R['%dS->%dS' % (hi, lo)] = r = run(hi, lo, mpipi_power=pw)
    print('%dS->%dS pi+pi-: <pion pT> at Ups pT 11.5-18 = %.2f GeV' % (hi, lo, r['pion_pt_mean_11.5-18']))
    for thr in ('thr0.0', 'thr0.3', 'thr0.5', 'thr0.7'):
        print('   pion %s: P(>=1 pion in a muon cone) [any, lead cone, trail cone] for pT 8-11.5 | 11.5-18 | 18-28: ' % thr + ' | '.join('%.3f %.3f %.3f' % tuple(x) for x in r[thr]))
json.dump(R, open('toy_fd.json', 'w'), indent=1)

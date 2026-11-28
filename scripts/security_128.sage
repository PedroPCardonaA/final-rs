# Concrete security of the final-rs parameter sets (src/params.rs).
#
# Every configuration is estimated with two tools; the security level is the minimum over all attacks:
#   * lattice-estimator (https://github.com/malb/lattice-estimator), tested at commit 67e4e7d7f658:
#     reported both in its native cost model and in FINAL's cost model;
#   * NTRUFatigue (https://github.com/WvanWoerden/NTRUFatigue), tested at commit 02971b36c162:
#     the Ducas-van Woerden predictor for NTRU lattices (SKR vs dense sublattice discovery), FINAL's cost model.
# FINAL's cost model (Bonte et al., ASIACRYPT 2022, Sec. 6): lambda = 0.292*beta + 16.4 + log2(8*d).
#
# usage:
#   LATTICE_ESTIMATOR=/path/to/lattice-estimator NTRU_FATIGUE=/path/to/NTRUFatigue \
#       sage scripts/security_128.sage [set] [job]
#   set: sec128 (default) | final2022
#   job: all (default) | lwe | mntru-upstream | mntru-paper | mntru-ksk-lwe | ngs-upstream | ngs-paper
# Each job prints "RESULT" lines and a "MIN" line; jobs are independent and can run in parallel.
import os, sys

LE = os.environ.get("LATTICE_ESTIMATOR", "lattice-estimator")
NF = os.environ.get("NTRU_FATIGUE", "NTRUFatigue")
sys.path.insert(0, LE)
from estimator import LWE, NTRU, ND

SETS = {  # must match src/params.rs
    "final2022": {"lwe_n": 610, "ntru_n": 800},
    "sec128": {"lwe_n": 680, "ntru_n": 820},
}
Q_LWE, Q_NTRU, N_NGS, Q_NGS, SIGMA = 92683, 131071, 1024, 912829, 4.39
TERN, CBD1 = ND.Uniform(-1, 1), ND.CenteredBinomial(1)  # upstream code / paper text (P(0) = 1/2)
DENY = ("arora-gb", "bkw")

set_name = sys.argv[1] if len(sys.argv) > 1 else "sec128"
job = sys.argv[2] if len(sys.argv) > 2 else "all"
P = SETS[set_name]


def final_model(beta, d):
    return 0.292 * beta + 16.4 + log(8 * d, 2).n()


def report(name, res):
    best = []
    for attack, c in res.items():
        native = log(c["rop"], 2).n()
        fin = final_model(c["beta"], c["d"]) if "d" in c else None
        best.append(native)
        if fin is not None:
            best.append(fin)
        print("RESULT %-22s lattice-estimator %-16s beta=%-5s native=%6.1f final_model=%s" % (
            name, attack, int(c["beta"]), native, "%.1f" % fin if fin else "-"))
    return min(best)


def nf(name, q, n, var, kind):
    load(os.path.join(NF, "estimator.sage"))
    beta, p_skr, p_dsd, _ = combined_attack_prob(q, n, var, ntru=kind, verbose=False)
    lam = final_model(beta, 2 * n)
    print("RESULT %-22s NTRUFatigue       %-16s beta=%-5.1f final_model=%.1f" % (name, "DSD" if p_dsd > 0.5 else "SKR", beta, lam))
    return lam


def run(j):
    n_lwe, n_ntru = P["lwe_n"], P["ntru_n"]
    if j == "lwe":  # LWE base scheme and LWE key-switching key: binary s, Gaussian errors
        return report(j, LWE.estimate(LWE.Parameters(n=n_lwe, q=Q_LWE, Xs=ND.Uniform(0, 1), Xe=ND.DiscreteGaussian(SIGMA)), deny_list=DENY, quiet=True))
    if j in ("mntru-upstream", "mntru-paper"):  # MNTRU base scheme: Z = G F^-1, n x n secret, DSD regime
        X, var = (TERN, 2 / 3.) if j == "mntru-upstream" else (CBD1, 1 / 2.)
        a = report(j, NTRU.estimate(NTRU.Parameters(n=n_ntru, q=Q_NTRU, Xs=X, Xe=X, m=n_ntru, ntru_type="matrix"), quiet=True))
        return min(a, nf(j, Q_NTRU, n_ntru, var, "matrix"))
    if j == "mntru-ksk-lwe":  # one column of F seen as an LWE secret (ternary noise), m = n samples
        return report(j, LWE.estimate(LWE.Parameters(n=n_ntru, q=Q_NTRU, Xs=TERN, Xe=TERN, m=n_ntru), deny_list=DENY, quiet=True))
    if j in ("ngs-upstream", "ngs-paper"):
        # NGS accumulator, f = 1 + 4 f'. The cheapest view is the inhomogeneous instance 4 h f' - g = -h with
        # small secret (f', g); the plain-ternary NTRU lattice (FINAL's own model) is also reported.
        X, var = (TERN, 2 / 3.) if j == "ngs-upstream" else (CBD1, 1 / 2.)
        a = report(j, LWE.estimate(LWE.Parameters(n=N_NGS, q=Q_NGS, Xs=X, Xe=X, m=N_NGS), deny_list=DENY, quiet=True))
        return min(a, nf(j + "-plain", Q_NGS, N_NGS, var, "circulant"))
    raise ValueError(j)


jobs = ["lwe", "mntru-upstream", "mntru-paper", "mntru-ksk-lwe", "ngs-upstream", "ngs-paper"] if job == "all" else [job]
for j in jobs:
    m = run(j)
    print("MIN    %-22s set=%s  %.1f bits  %s" % (j, set_name, m, "OK" if m >= 128 else "BELOW 128"))
    sys.stdout.flush()

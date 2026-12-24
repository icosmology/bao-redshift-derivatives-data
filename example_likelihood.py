"""DESI DR1 BAO distances and slopes. Run with Python 3 and NumPy.

Use one of the four Gaussian summaries. The default is the joint reference
likelihood of the six samples. Set lya=True to include the independent
Lyman-alpha distance measurement used in the paper's cosmological fits.
"""
from pathlib import Path
import json
import numpy as np

HERE = Path(__file__).resolve().parent
X, W = np.polynomial.legendre.leggauss(64)


def read_data(basis="native", derivatives=True):
    """Read the joint or separately constructed distance-only summary."""
    suffix = {"native": "", "vf": "_dv_fap"}[basis]
    kind = "derivatives" if derivatives else "distances"
    name = f"desi_dr1_bao_{kind}{suffix}.json"
    return json.loads((HERE / name).read_text(encoding="utf8"))


def model(z, Om=0.3152, Ok=0., w0=-1., wa=0., h_rd=99.0843834):
    """FLRW with w(a)=w0+wa*(1-a), no radiation, h*r_d in Mpc."""
    z = np.atleast_1d(np.asarray(z, dtype=float))
    if np.any(z <= 0) or h_rd <= 0:
        raise ValueError("Positive redshifts and h*r_d are required.")

    def expansion(x):
        t = 1 + x
        a = 3 * (1 + w0 + wa)
        de = (1-Om-Ok) * t**a * np.exp(-3*wa*x/t)
        e2 = Om*t**3 + Ok*t**2 + de
        if np.any(e2 <= 0):
            raise ValueError("H(z)^2 must be positive.")
        return e2, 3*Om*t**2 + 2*Ok*t + de*(a/t - 3*wa/t**2)

    e2, de2 = expansion(z)
    integral = expansion(z[:, None]*(X+1)/2)[0]
    chi = (z/2) * ((1/np.sqrt(integral)) @ W)
    if Ok == 0:
        s, c = chi, np.ones_like(z)
    elif Ok > 0:
        k = np.sqrt(Ok)
        s, c = np.sinh(k*chi)/k, np.cosh(k*chi)
    else:
        k = np.sqrt(-Ok)
        s, c = np.sin(k*chi)/k, np.cos(k*chi)
    scale = 2997.92458 / h_rd
    m, h = scale*s, scale/np.sqrt(e2)
    mp, hp = h*c, -0.5*h*de2/e2
    v, f = np.cbrt(z*m*m*h), m/h
    vp, fp = v*(1/z + 2*mp/m + hp/h)/3, f*(mp/m - hp/h)
    return dict(DM_over_rd=m, DH_over_rd=h, DV_over_rd=v, F_AP=f,
                dDM_over_rd_dz=mp, dDH_over_rd_dz=hp,
                dDV_over_rd_dz=vp, dF_AP_dz=fp)


def chi2(data=None, derivatives=None, lya=False, **cosmo):
    """Evaluate the quadratic form. If omitted, derivatives follows the file."""
    if data is None:
        data = read_data()
    if data.get("basis") not in ("native", "vf"):
        raise ValueError("Use a single version 2 Gaussian summary.")
    block = data["combined"]
    present = any(p.split(":")[1].startswith("d") for p in block["order"])
    if derivatives is not None and present != derivatives:
        block = read_data(data["basis"], derivatives)["combined"]
    theory = model(block["z"], **cosmo)
    pred = [theory[p.split(":")[1]][i] for i, p in enumerate(block["order"])]
    r = np.asarray(block["mean"]) - pred
    total = float(r @ np.linalg.solve(block["cov"], r))
    if lya:
        t = model(2.33, **cosmo)
        d = np.array([t["DM_over_rd"][0]-39.71, t["DH_over_rd"][0]-8.52])
        cov = np.outer([.94, .17], [.94, .17]) * [[1, -.48], [-.48, 1]]
        total += float(d @ np.linalg.solve(cov, d))
    return total


if __name__ == "__main__":
    print("Flat LCDM, Omega_m = 0.3152, h*r_d = 99.0843834 Mpc")
    print("basis   vector         six samples    with Ly-alpha")
    for b in ("native", "vf"):
        for slopes in (False, True):
            d = read_data(b, slopes)
            label = "joint" if slopes else "distances"
            print(f"{b:8}{label:12} {chi2(d):12.6f} {chi2(d, lya=True):16.6f}")

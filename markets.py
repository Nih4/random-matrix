import calendar as cal
import os
from datetime import date as dt, timedelta as td
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import yfinance as yf

os.makedirs("figures", exist_ok=True)

years = (3, 5, 10)
fixed = True
fill_lim = 5
max_fill = 0.01
n_shuf = 200

syms = ['RELIANCE.NS', 'HDFCBANK.NS', 'BHARTIARTL.NS', 'ICICIBANK.NS', 'SBIN.NS', 'TCS.NS', 'BAJFINANCE.NS', 'LT.NS', 'HINDUNILVR.NS', 'KOTAKBANK.NS', 'INFY.NS', 'SUNPHARMA.NS', 'AXISBANK.NS', 'ADANIPORTS.NS', 'HCLTECH.NS', 'MARUTI.NS', 'TITAN.NS', 'M&M.NS', 'ITC.NS', 'ULTRACEMCO.NS', 'ADANIPOWER.NS', 'ADANIENT.NS', 'DIVISLAB.NS', 'JSWSTEEL.NS', 'NTPC.NS', 'BEL.NS', 'BAJAJFINSV.NS', 'BAJAJ-AUTO.NS', 'ONGC.NS', 'POWERGRID.NS', 'NESTLEIND.NS', 'ASIANPAINT.NS', 'COALINDIA.NS', 'HINDZINC.NS', 'EICHERMOT.NS', 'INDIGO.NS', 'SHRIRAMFIN.NS', 'GRASIM.NS', 'IOC.NS', 'TVSMOTOR.NS', 'WIPRO.NS', 'HINDALCO.NS', 'TATASTEEL.NS', 'DLF.NS', 'TORNTPHARM.NS', 'SOLARINDS.NS', 'MOTHERSON.NS', 'TECHM.NS', 'PNB.NS', 'TRENT.NS', 'BOSCHLTD.NS', 'UNIONBANK.NS', 'PIDILITIND.NS', 'ADANIENSOL.NS', 'ABB.NS', 'BANKBARODA.NS', 'CHOLAFIN.NS', 'BHEL.NS', 'VBL.NS', 'LTM.NS', 'APOLLOHOSP.NS', 'INDHOTEL.NS', 'SIEMENS.NS', 'GAIL.NS', 'BPCL.NS', 'IDEA.NS', 'CGPOWER.NS', 'BAJAJHLDNG.NS', 'INDIANB.NS', 'CANBK.NS', 'ZYDUSLIFE.NS', 'DRREDDY.NS', 'MARICO.NS', 'CIPLA.NS', 'BRITANNIA.NS', 'CUMMINSIND.NS', 'JINDALSTEL.NS', 'TATACONSUM.NS', 'AUROPHARMA.NS', 'HEROMOTOCO.NS', 'PFC.NS', 'PERSISTENT.NS', 'MCX.NS', 'MUTHOOTFIN.NS', 'GMRAIRPORT.NS', 'TATAPOWER.NS', 'UNITDSPR.NS', 'COFORGE.NS', 'INDUSTOWER.NS', 'LUPIN.NS', 'VEDL.NS', 'BHARATFORG.NS', 'GODREJCP.NS', 'AMBUJACEM.NS', 'JSWENERGY.NS', 'ASHOKLEY.NS', 'FEDERALBNK.NS', 'GLENMARK.NS', 'SHREECEM.NS', 'NAUKRI.NS']
now = dt.today()
end = now + td(days=1)

def back(d, n):
    y = d.year - n
    return d.replace(year=y, day=min(d.day, cal.monthrange(y, d.month)[1]))

def edges(s2, q):
    return s2 * (1 - np.sqrt(q)) ** 2, s2 * (1 + np.sqrt(q)) ** 2

def density(x, s2, q):
    lo, hi = edges(s2, q)
    return np.sqrt(np.maximum((hi - x) * (x - lo), 0)) / (2 * np.pi * q * s2 * x)

def fit(eig, t):
    n = len(eig)
    s2 = (n - eig[-1]) / (n - 1)
    qe = (n - 1) / t
    lo, hi = edges(s2, qe)
    k = int((eig > hi).sum())
    return k, s2, qe, lo, hi

def clean(raw):
    filled = raw.ffill(limit=fill_lim)
    frac = (raw.isna() & filled.notna()).mean()
    ok = filled.notna().all() & (frac <= max_fill)
    dropped = [c for c in raw.columns if not ok[c]]
    return filled.loc[:, ok], dropped

beg = back(now, max(years))
print(f"Downloading {len(syms)} tickers: {beg} through {now}")
raw_all = yf.download(syms, start=beg.isoformat(), end=end.isoformat(), auto_adjust=True)["Close"]
missing = [s for s in syms if s not in raw_all.columns]
if missing:
    print("Not returned by yfinance:", missing)
px_all = dropped = None
if fixed:
    px_all, dropped = clean(raw_all)
    print(f"Fixed universe: kept {px_all.shape[1]} stocks, dropped {len(dropped)}")
    ret_all = np.log(px_all).diff().dropna()

res = []
for y in years:
    tag = f"{y}_year"
    start = pd.Timestamp(back(now, y))
    if fixed:
        ret = ret_all[ret_all.index >= start]
    else:
        px, dropped = clean(raw_all[raw_all.index >= start])
        ret = np.log(px).diff().dropna()
        print(f"{y}y: kept {px.shape[1]} stocks, dropped {len(dropped)}")
    t, n = ret.shape
    q = n / t
    names = list(ret.columns)
    print(f"{y} year: N = {n} stocks, T = {t} days, q = {q:.4f}")
    eig, vec = np.linalg.eigh(ret.corr().values)
    lo_m, hi_m = edges(1.0, q)
    naive = int((eig > hi_m).sum())
    k, s2, qe, lo, hi = fit(eig, t)
    print(f"Naive MP bulk [{lo_m:.3f}, {hi_m:.3f}]: {naive} eigenvalues above it")
    print(f"Corrected: k = {k} outliers, sigma^2 = {s2:.3f}, q_eff = {qe:.4f}, corrected bulk = [{lo:.3f}, {hi:.3f}]")
    print("Outlier eigenvalues:", np.round(eig[n - k:][::-1], 2))
    bulk = eig[:n - k]
    print(f"Bulk eigenvalues: {len(bulk)} total, {(bulk < lo).sum()} below corrected lower edge, {(bulk > hi * 0.999).sum()} at/above upper edge")
    rng = np.random.default_rng(0)
    x = ret.values
    shuf = np.concatenate([
        np.linalg.eigvalsh(np.corrcoef(
            np.column_stack([rng.permutation(x[:, j]) for j in range(n)]), rowvar=False))
        for _ in range(n_shuf)
    ])
    print(f"Shuffled control ({n_shuf} runs): max = {shuf.max():.3f} (naive edge {hi_m:.3f}); fraction outside naive band = {np.mean((shuf < lo_m) | (shuf > hi_m)):.3f}")
    print("Top loadings per outlier eigenvector:")
    for j in range(1, min(k, 4) + 1):
        v = vec[:, -j].copy()
        if v.sum() < 0:
            v = -v
        print(f"Eigenvalue #{j}: {eig[-j]:.2f}")
        for i in np.argsort(-np.abs(v))[:6]:
            print(f"  {names[i]:14s} {v[i]:+.3f}")
    ipr = (vec ** 4).sum(axis=0)
    ipr_out = ipr[n - k:].mean() if k > 0 else float("nan")
    print(f"IPR (1/N = {1 / n:.3f}, 3/N = {3 / n:.3f}): outliers mean = {ipr_out:.3f}, bulk mean = {ipr[:n - k].mean():.3f}")
    res.append(dict(tag=tag, years=y, t=t, n=n, q=q, eig=eig, shuf=shuf, k=k, s2=s2, qe=qe, lo=lo, hi=hi, lo_m=lo_m, hi_m=hi_m, bulk=bulk))

b_hi = np.ceil(max(d["hi"] for d in res) * 10) / 10
b_bins = np.linspace(0, b_hi, 26)
b_yhi = max(np.histogram(d["bulk"], bins=b_bins, density=True)[0].max() for d in res) * 1.3
a_hi = np.ceil(max(max(d["eig"].max(), d["shuf"].max()) for d in res))
a_bins = np.linspace(0, a_hi, 61)
a_yhi = max(max(np.histogram(d["eig"], bins=a_bins)[0].max(), np.histogram(d["shuf"], bins=a_bins)[0].max() / n_shuf) for d in res) * 1.5
for d in res:
    xs_n = np.linspace(d["lo_m"] + 1e-6, d["hi_m"], 500)
    xs_c = np.linspace(d["lo"] + 1e-6, d["hi"], 500)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
    axes[0].hist(d["bulk"], bins=b_bins, density=True, alpha=0.6, label=f"real data, non-outliers ({len(d['bulk'])})")
    axes[0].plot(xs_n, density(xs_n, 1.0, d["q"]), "r", label=r"MP, $\sigma^2 = 1$")
    axes[0].plot(xs_c, density(xs_c, d["s2"], d["qe"]), "g", label=rf"MP, $\sigma^2 = {d['s2']:.2f}$")
    axes[0].set_xlim(0, b_hi)
    axes[0].set_ylim(0, b_yhi)
    axes[0].set_title(f"{d['years']} year - bulk of the spectrum")
    axes[0].legend(fontsize=8)
    axes[1].hist(d["eig"], bins=a_bins, alpha=0.6, label="real data")
    axes[1].hist(d["shuf"], bins=a_bins, alpha=0.5, weights=np.full(len(d["shuf"]), 1 / n_shuf), label="shuffled control (avg per run)")
    axes[1].axvline(d["hi_m"], ls="--", color="k", label=f"naive MP edge = {d['hi_m']:.2f}")
    axes[1].axvline(d["hi"], ls=":", color="g", label=f"corrected edge = {d['hi']:.2f}")
    axes[1].set_xlim(0, a_hi)
    axes[1].set_ylim(0.5, a_yhi)
    axes[1].set_yscale("log")
    axes[1].set_title(f"{d['years']} year - all eigenvalues (log count)")
    axes[1].legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(f"figures/market_mp_{d['tag']}.png", dpi=150)
    plt.close(fig)
    print(f"saved figures/market_mp_{d['tag']}.png")

print(f"Summary (fixed = {fixed})")
print(f"{'years':>6s}{'N':>5s}{'T':>7s}{'q':>9s}{'k':>4s}{'lam_1':>8s}{'lam_2':>8s}{'sigma^2':>9s}{'edge':>8s}")
for d in res:
    print(f"{d['years']:6d}{d['n']:5d}{d['t']:7d}{d['q']:9.4f}{d['k']:4d}{d['eig'][-1]:8.2f}{d['eig'][-2]:8.2f}{d['s2']:9.3f}{d['hi']:8.3f}")
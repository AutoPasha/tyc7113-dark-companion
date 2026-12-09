"""Рисунок к заметке о TYC 7113-457-1: Gaia DR4 (блеск + скорости) и ASAS-SN 2016–2026 по фазе орбиты.
Вход: data/tyc7113_lc.csv, data/tyc7113_rv.csv, data/asassn_{g,V}_nightly.csv (asassn7113.py).
Запуск: python3 tyc7113_fig2.py en|ru  ->  tyc7113-fig-en.png / tyc7113-fig-ru.png"""
import csv, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from asassn7113 import CONJ, P, GAIA_END

K, GAM = 33.14800825452509, 42.633962870190416
L = sys.argv[1] if len(sys.argv) > 1 else "en"
T = {
    "en": dict(
        t0="TYC 7113-457-1 = Gaia DR4 5588248714102218496: ASAS-SN g, nightly means (dashes: conjunctions predicted by the Gaia DR4 orbit)",
        y0="flux, % of median", x0="year",
        y1="flux, %", y2="RV, km/s", x2="orbital phase from conjunction (giant behind companion)",
        gaia="Gaia DR4 G, 2014–2020", pre="ASAS-SN g, before mid-2020", post="ASAS-SN g, 2020–2026 (after Gaia DR4 data: a prediction)",
        rv="Gaia DR4 RVS epoch velocities", t1="Light curves folded on the Gaia DR4 orbital period P = 230.97 d",
        foot="minima at conjunction: Gaia G −0.4 ± 0.4 d, ASAS-SN g after Gaia −0.2 ± 0.4 d (orbit uncertainty ±9.7 d)"),
    "ru": dict(
        t0="TYC 7113-457-1: блеск по наземному обзору ASAS-SN, средние за ночь (штрихи — соединения, предсказанные орбитой Gaia)",
        y0="поток, % от медианы", x0="год",
        y1="поток, %", y2="скорость, км/с", x2="фаза орбиты от соединения (гигант позади спутника)",
        gaia="Gaia G, 2014–2020", pre="ASAS-SN g, до середины 2020", post="ASAS-SN g, 2020–2026 (после данных Gaia: предсказание)",
        rv="скорости спектрографа Gaia", t1="Блеск, сложенный по периоду орбиты Gaia 230,97 сут",
        foot="минимумы в соединениях: Gaia −0,4 ± 0,4 сут, ASAS-SN после Gaia −0,2 ± 0,4 сут (ошибка орбиты ±9,7 сут)"),
}[L]

g = np.loadtxt("data/asassn_g_nightly.csv", delimiter=",", skiprows=1)
G = np.loadtxt("data/tyc7113_lc.csv", delimiter=",", skiprows=1)
rv = [r for r in csv.DictReader(open("data/tyc7113_rv.csv")) if r["rv_validity_flag"] == "true" and r["radial_velocity"]]
t_rv = np.array([float(r["obs_time_rv"]) for r in rv]) + 2455197.5
v = np.array([float(r["radial_velocity"]) for r in rv])
ve = np.array([float(r["radial_velocity_error"]) for r in rv])


def year(bjd):
    return 2000.0 + (bjd - 2451545.0) / 365.25


def binned(ph, d, n=25):
    e = np.linspace(0, 1, n + 1)
    c = (e[:-1] + e[1:]) / 2
    m = np.array([np.median(d[(ph >= a) & (ph < b)]) if ((ph >= a) & (ph < b)).sum() > 2 else np.nan for a, b in zip(e[:-1], e[1:])])
    s = np.array([np.std(d[(ph >= a) & (ph < b)]) / np.sqrt(max(((ph >= a) & (ph < b)).sum(), 1)) for a, b in zip(e[:-1], e[1:])])
    return c, m, s


fig = plt.figure(figsize=(10, 10))
gs = fig.add_gridspec(3, 1, height_ratios=[1, 1.3, 0.9], hspace=0.38)
a0 = fig.add_subplot(gs[0])
a0.plot(year(g[:, 0]), g[:, 1], ".", color="#1f4e79", ms=3)
n0 = int(np.floor((g[:, 0].min() - CONJ) / (P / 2))) - 1
for k in range(n0, n0 + 60):
    tc = CONJ + k * P / 2
    if g[:, 0].min() - 20 < tc < g[:, 0].max() + 20:
        a0.axvline(year(tc), color="#c0504d", ls="--", lw=0.8, alpha=0.7)
a0.axvline(year(GAIA_END), color="k", lw=1.2)
a0.set_ylim(-9, 9)
a0.set_title(T["t0"], fontsize=9)
a0.set_ylabel(T["y0"]); a0.set_xlabel(T["x0"])

a1 = fig.add_subplot(gs[1])
x = np.linspace(0, 2, 800)
pre = g[:, 0] < GAIA_END
for ph, d, col, lab, mk in ((G[:, 2], G[:, 1], "#7f7f7f", T["gaia"], "s"),
                            (g[pre, 2], g[pre, 1], "#2e75b6", T["pre"], "o"),
                            (g[~pre, 2], g[~pre, 1], "#c0504d", T["post"], "D")):
    c, m, s = binned(ph, d)
    a1.errorbar(np.r_[c, c + 1], np.r_[m, m], np.r_[s, s], fmt=mk, color=col, ms=5, label=lab, capsize=0)
a1.plot(x, -3.5 * np.cos(4 * np.pi * x), color="k", lw=1, alpha=0.5)
for m_ in (0, 0.5, 1, 1.5, 2):
    a1.axvline(m_, color="gray", ls=":", lw=1)
a1.set_xlim(0, 2); a1.set_ylabel(T["y1"]); a1.set_title(T["t1"], fontsize=10)
a1.set_ylim(-5.2, 8.2); a1.legend(fontsize=7.5, loc="upper center", ncol=3, framealpha=0.95)

a2 = fig.add_subplot(gs[2], sharex=a1)
ph_r = ((t_rv - CONJ) / P) % 1
for k in (0, 1):
    a2.errorbar(ph_r + k, v, ve, fmt="o", color="#1f4e79", ms=4, label=T["rv"] if k == 0 else None)
a2.plot(x, GAM - K * np.sin(2 * np.pi * x), color="#c0504d", lw=1.5)
for m_ in (0, 0.5, 1, 1.5, 2):
    a2.axvline(m_, color="gray", ls=":", lw=1)
a2.set_ylabel(T["y2"]); a2.set_xlabel(T["x2"]); a2.legend(fontsize=8, loc="upper right")
fig.text(0.01, 0.005, T["foot"], fontsize=8, color="gray")
out = f"tyc7113-fig-{L}.png"
fig.savefig(out, dpi=140, bbox_inches="tight")
print("записано", out)

"""Эллипсоидальная переменность TYC 7113-457-1 (Gaia DR4 5588248714102218496) против орбиты DR4.

Орбита AstroSpectroSB1 из gaiadr4.nss_two_body_orbit, t_periastron от J2017.5 = BJD 2457936.875.
Подгонка G-потока: d = c + a1·cos(φ) + b1·sin(φ) + a2·cos(2φ) + b2·sin(2φ), φ — фаза от соединения.
Эллипсоидальная модель ждёт минимумы в соединениях: a2 < 0, b2 ≈ 0. Фаза второй гармоники свободна —
сверяем её с предсказанием орбиты (ошибка t_periastron 9,7 сут). Амплитуду сверяем с массами:
A ≈ α·q·(R/a)³·sin²i (Morris & Naftilan 1993), α ≈ 1,4 для гиганта 4900 K в полосе G.
"""
import csv, math
import numpy as np

SID = "5588248714102218496"
P, Pe = 230.9692021046644, 0.06229034
TP = 2457936.875 - 72.33993219083666
TPE = 9.71815
E, W = 0.011354667471444353, 134.3207328130572
INC, K = 65.2108307882694, 33.14800825452509


def true_to_mean(nu, e):
    Ea = 2 * math.atan2(math.sqrt(1 - e) * math.sin(nu / 2), math.sqrt(1 + e) * math.cos(nu / 2))
    return Ea - e * math.sin(Ea)


# соединение, при котором видимый гигант позади спутника: ν = 90° − ω
conj = TP + (true_to_mean(math.radians(90 - W), E) % (2 * math.pi)) / (2 * math.pi) * P

r = [x for x in csv.DictReader(open("data/gaia_epoch_phot.csv")) if x["source_id"] == SID and x["g_flux"]]
t = np.array([float(x["g_obs_time"]) for x in r]) + 2455197.5
f = np.array([float(x["g_flux"]) for x in r])
d = (f / np.median(f) - 1) * 100
ph = 2 * np.pi * (t - conj) / P
X = np.column_stack([np.ones_like(ph), np.cos(ph), np.sin(ph), np.cos(2 * ph), np.sin(2 * ph)])
coef, res, *_ = np.linalg.lstsq(X, d, rcond=None)
resid = d - X @ coef
s = np.std(resid, ddof=5)
cov = s ** 2 * np.linalg.inv(X.T @ X)
c, a1, b1, a2, b2 = coef
A2 = math.hypot(a2, b2)
# сдвиг минимума второй гармоники относительно предсказанного соединения, в сутках
lag = math.atan2(-b2, -a2) / 2 / (2 * math.pi) * P
lag_err = math.sqrt((a2 ** 2 * cov[4, 4] + b2 ** 2 * cov[3, 3]) / A2 ** 4) / 2 / (2 * math.pi) * P
print(f"точек {len(t)}, BJD {t.min():.1f}–{t.max():.1f} ({(t.max()-t.min())/P:.1f} орбиты)")
print(f"соединение по орбите: BJD {conj:.2f} ± {TPE:.1f}")
print(f"вторая гармоника: полуамплитуда {A2:.2f} %  (a2={a2:.2f}±{math.sqrt(cov[3,3]):.2f}, b2={b2:.2f}±{math.sqrt(cov[4,4]):.2f})")
print(f"первая гармоника: {math.hypot(a1,b1):.2f} %  (a1={a1:.2f}±{math.sqrt(cov[1,1]):.2f}, b1={b1:.2f}±{math.sqrt(cov[2,2]):.2f})")
print(f"минимум блеска против соединения: {lag:+.1f} ± {lag_err:.1f} сут (ошибка орбиты ±{TPE:.1f})")
print(f"остаток после модели: {s:.2f} % (было {np.std(d):.2f} %)")

# массы: функция масс по K и решение для M2 при разных M1
fM = 1.0361e-7 * P * K ** 3 * (1 - E * E) ** 1.5
si = math.sin(math.radians(INC))
print(f"функция масс f(M) = {fM:.3f} M☉, sin i = {si:.3f}")
for M1, R in [(0.83, 44.4), (0.83, 57.4), (1.5, 57.4), (3.0, 57.4), (5.6, 57.4)]:
    lo, hi = 0.01, 50
    for _ in range(100):
        m = (lo + hi) / 2
        if (m * si) ** 3 / (M1 + m) ** 2 < fM:
            lo = m
        else:
            hi = m
    M2 = lo
    a = ((M1 + M2) * (P / 365.25) ** 2) ** (1 / 3) * 215.03  # R☉
    q = M2 / M1
    Aexp = 1.4 * q * (R / a) ** 3 * si ** 2 * 100
    qq = M1 / M2
    rl = 0.49 * qq ** (2 / 3) / (0.6 * qq ** (2 / 3) + math.log(1 + qq ** (1 / 3)))
    print(f"M1={M1:4.2f} R={R:4.1f}: M2={M2:4.2f} q={q:4.2f} a={a:5.0f} R☉, ждём {Aexp:5.2f} %, R/R_Роша={R/(rl*a):.2f}")

np.savetxt("data/tyc7113_lc.csv", np.column_stack([t, d, ((t - conj) / P) % 1]), delimiter=",",
           header="bjd,dflux_pct,phase_from_conj", comments="", fmt="%.5f")

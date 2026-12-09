"""TYC 7113-457-1: проверка орбиты Gaia DR4 наземной фотометрией ASAS-SN Sky Patrol V3 (2012–2026).

Гипотеза из Gaia: блеск меняется с половиной орбиты (эллипсоидальность), минимумы — в соединениях,
предсказанных орбитой DR4. ASAS-SN — другой прибор, другие годы. Главная проверка — замеры ПОСЛЕ
конца фотометрии Gaia DR4 (BJD > 2459000, июнь 2020): это предсказание, а не подгонка.

Данные: asassn-v3.ifa.hawaii.edu, star_id 113562644 (AV3_073237.94-352006.7), файл data/asassn_lc.csv
  curl ".../v3/r/<serve_id>/stars/113562644/lc?aperture=default&band=all&cols=lean&coverage=available&error_model=legacy&exclude_quality=0&fields=all&format=csv&rows=all"
Запуск: python3 asassn7113.py
"""
import csv, math
import numpy as np

P = 230.9692021046644
TP = 2457936.875 - 72.33993219083666
TPE = 9.71815
E, W = 0.011354667471444353, 134.3207328130572


def true_to_mean(nu, e):
    Ea = 2 * math.atan2(math.sqrt(1 - e) * math.sin(nu / 2), math.sqrt(1 + e) * math.cos(nu / 2))
    return Ea - e * math.sin(Ea)


CONJ = TP + (true_to_mean(math.radians(90 - W), E) % (2 * math.pi)) / (2 * math.pi) * P
GAIA_END = 2459000.0  # конец фотометрии Gaia DR4 (2020-05-28)

rows = [r for r in csv.DictReader(l for l in open("data/asassn_lc.csv") if not l.startswith("#"))]
rows = [r for r in rows if r["quality"] == "0" and r["detected"] == "1" and r["flux"]]


def nightly(sel):
    """Средние за ночь по каждой камере и полосе, поток нормирован на медиану этой камеры+полосы, %."""
    groups = {}
    for r in sel:
        groups.setdefault((r["camera"], r["band"]), []).append(r)
    out = []
    for key, g in groups.items():
        f = np.array([float(x["flux"]) for x in g])
        t = np.array([float(x["bjd"]) for x in g])
        if len(g) < 20:
            continue
        d = (f / np.median(f) - 1) * 100
        night = np.floor(t - 0.5)
        for n in np.unique(night):
            m = night == n
            if m.sum() >= 2:
                out.append((t[m].mean(), np.median(d[m]), key[1], key[0]))
    return out


def fit(t, d, label):
    ph = 2 * np.pi * (t - CONJ) / P
    X = np.column_stack([np.ones_like(ph), np.cos(ph), np.sin(ph), np.cos(2 * ph), np.sin(2 * ph)])
    coef, *_ = np.linalg.lstsq(X, d, rcond=None)
    s = np.std(d - X @ coef, ddof=5)
    cov = s ** 2 * np.linalg.inv(X.T @ X)
    c, a1, b1, a2, b2 = coef
    A2 = math.hypot(a2, b2)
    lag = math.atan2(-b2, -a2) / 2 / (2 * math.pi) * P
    lag_err = math.sqrt((a2 ** 2 * cov[4, 4] + b2 ** 2 * cov[3, 3]) / A2 ** 4) / 2 / (2 * math.pi) * P
    sig = A2 / math.sqrt((a2 ** 2 * cov[3, 3] + b2 ** 2 * cov[4, 4]) / A2 ** 2)
    print(f"{label}: ночей {len(t)}, BJD {t.min():.0f}–{t.max():.0f} ({(t.max()-t.min())/P:.1f} орбиты)")
    print(f"   полуамплитуда P/2: {A2:.2f} % ({sig:.0f}σ), первая гармоника {math.hypot(a1, b1):.2f} %, остаток {s:.2f} %")
    print(f"   минимум против соединения по орбите: {lag:+.1f} ± {lag_err:.1f} сут (ошибка орбиты ±{TPE:.1f})")
    return A2, lag, lag_err


def lomb(t, d, pmin=20, pmax=600, n=20000):
    fr = np.linspace(1 / pmax, 1 / pmin, n)
    dd = d - d.mean()
    pw = []
    for f in fr:
        w = 2 * np.pi * f
        tau = math.atan2(np.sum(np.sin(2 * w * t)), np.sum(np.cos(2 * w * t))) / (2 * w)
        c, s = np.cos(w * (t - tau)), np.sin(w * (t - tau))
        pw.append((np.dot(dd, c) ** 2 / np.dot(c, c) + np.dot(dd, s) ** 2 / np.dot(s, s)) / 2)
    pw = np.array(pw)
    i = np.argsort(pw)[::-1]
    best = []
    for j in i:
        p = 1 / fr[j]
        if all(abs(p - b) / b > 0.05 for b in best):
            best.append(p)
        if len(best) == 3:
            break
    return best


if __name__ == "__main__":
    print(f"соединение по орбите Gaia DR4: BJD {CONJ:.2f} ± {TPE:.1f}, P = {P:.2f} сут")
    res = {}
    for band in ("V", "g"):
        nt = nightly([r for r in rows if r["band"] == band])
        if not nt:
            continue
        t = np.array([x[0] for x in nt]); d = np.array([x[1] for x in nt])
        # убираем медленный тренд по сезонам нельзя: волна 115 сут длиннее сезона — оставляем как есть
        print(f"\nполоса {band}: периоды Ломба–Скаргла (лучшие три): " + ", ".join(f"{p:.1f}" for p in lomb(t, d)))
        res[band] = fit(t, d, f"ASAS-SN {band} всё")
        for lab, m in (("до конца Gaia", t < GAIA_END), ("после Gaia — предсказание", t >= GAIA_END)):
            if m.sum() > 30:
                fit(t[m], d[m], f"ASAS-SN {band} {lab}")
        np.savetxt(f"data/asassn_{band}_nightly.csv", np.column_stack([t, d, ((t - CONJ) / P) % 1]),
                   delimiter=",", header="bjd,dflux_pct,phase_from_conj", comments="", fmt="%.5f")

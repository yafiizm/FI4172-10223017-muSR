"""
Analisis data TF-muSR lambda-(BETS)2GaCl4 (medan transversal 150 G)

Nama        : Yafi Zainul Muttaqin
NIM         : 10223017
Mata Kuliah : FI4172 Topik Khusus Fisika Sains Data

Alur:
1. baca spektrum asimetri F-B tiap suhu (data_b1)
2. fit ulang tiap spektrum dengan model
       A(t) = a0 + As*cos(gamma B t + phi)*exp(-(sigma t)^2)
3. bandingkan sigma(T) hasil fit sendiri dengan file fit1.dat (b1, b3, b5)
4. sigma_sc = sqrt(sigma^2 - sigma_n^2), fit sigma_sc(T) = sigma0*(1-(T/Tc)^p)
5. hitung lambda(0) dari sigma_sc(0) (pendekatan Brandt, kisi vorteks segitiga)

Pakai: python analisis_muSR.py --data "path/ke/lambda-Ga_forBRIN"
"""
import argparse
import glob
import os
import re

import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

GAMMA_MU = 2 * np.pi * 0.013554  # rad/us per gauss (gamma_mu/2pi = 13.554 kHz/G)
PHI0 = 2.067834e-15              # T m^2


def suhu_dari_nama(fname):
    # "1p876K_b1" -> 1.876
    s = os.path.basename(fname).split("K_")[0]
    return float(s.replace("p", "."))


def baca_spektrum(fname):
    d = np.loadtxt(fname, comments="!")
    return d[:, 0], d[:, 1], d[:, 2]   # t (us), asimetri (%), error


def baca_tabel_fit(fname):
    # kolom: run chi2 field temp a0 err As err B1 err phi1 err sigma err ...
    d = np.loadtxt(fname, comments="!")
    return d[:, 3], d[:, 12], d[:, 13]   # T, sigma, err sigma


def model(t, a0, As, B, phi, sig):
    # komponen background (Ag holder) dibuang: kalau dibiarkan bebas, amplitudonya
    # berkorelasi kuat dengan As dan sigma, fitnya jadi tidak stabil (sudah dicoba)
    return a0 + As * np.cos(GAMMA_MU * B * t + np.radians(phi)) * np.exp(-(sig * t) ** 2)


def fit_spektrum(t, a, e, p0, tmax=12.0):
    m = (t > 0.1) & (t < tmax)
    popt, pcov = curve_fit(model, t[m], a[m], p0=p0, sigma=e[m],
                           absolute_sigma=True, maxfev=20000)
    perr = np.sqrt(np.diag(pcov))
    chi2r = np.sum(((a[m] - model(t[m], *popt)) / e[m]) ** 2) / (m.sum() - len(popt))
    return popt, perr, chi2r


def sigma_sc_model(T, s0, Tc, p):
    return s0 * np.clip(1 - (T / Tc) ** p, 0, None)


def lamda_nm(sig_sc):
    # sigma_sc [1/us] = 0.0609 * gamma_mu * Phi0 / lambda^2  (Brandt 2003)
    gam = 2 * np.pi * 135.54   # rad/us/T
    return np.sqrt(0.0609 * gam * PHI0 / sig_sc) * 1e9


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=r"C:\Users\yafiz\Downloads\lambda-Ga_forBRIN\lambda-Ga_forBRIN")
    ap.add_argument("--out", default=".")
    args = ap.parse_args()

    # ---------- 1-2. fit ulang spektrum b1 ----------
    files = [f for f in glob.glob(os.path.join(args.data, "data_b1", "*K_b1"))]
    files = sorted(files, key=suhu_dari_nama)
    p0 = [0.1, 5.9, 150.8, 102, 0.10]
    hasil = []
    spek = {}
    for f in files:
        T = suhu_dari_nama(f)
        t, a, e = baca_spektrum(f)
        popt, perr, chi2r = fit_spektrum(t, a, e, p0)
        hasil.append([T, popt[4], perr[4], popt[1], popt[2], chi2r])
        spek[T] = (t, a, e, popt)
        print(f"T = {T:6.3f} K  sigma = {popt[4]:.4f} +- {perr[4]:.4f} /us  "
              f"B = {popt[2]:.2f} G  chi2r = {chi2r:.3f}")
    hasil = np.array(hasil)
    T, sig, dsig = hasil[:, 0], hasil[:, 1], hasil[:, 2]

    # ---------- 3. bandingkan dengan tabel fit dari file ----------
    ref = {}
    for b in (1, 3, 5):
        f = os.path.join(args.data, f"data_b{b}", f"lambda-Ga_forML_b{b}_fit1.dat")
        ref[b] = baca_tabel_fit(f)
    Tr, sr, _ = ref[1]
    s_interp = np.interp(T, Tr, sr)
    beda = 100 * (sig - s_interp) / s_interp
    print(f"\nselisih sigma (fit sendiri vs fit1.dat b1): rata2 {np.mean(np.abs(beda)):.1f} %,"
          f" maks {np.max(np.abs(beda)):.1f} %")

    # ---------- 4. komponen superkonduktor ----------
    normal = T >= 6.0
    sig_n = np.average(sig[normal], weights=1 / dsig[normal] ** 2)
    dsig_n = 1 / np.sqrt(np.sum(1 / dsig[normal] ** 2))
    sig_sc = np.sqrt(np.clip(sig ** 2 - sig_n ** 2, 0, None))
    dsig_sc = np.where(sig_sc > 0, sig * dsig / np.maximum(sig_sc, 1e-6), dsig)
    print(f"sigma_n = {sig_n:.4f} +- {dsig_n:.4f} /us")

    m = T < 8
    pp, pc = curve_fit(sigma_sc_model, T[m], sig_sc[m], p0=[0.09, 5, 2],
                       sigma=dsig_sc[m], absolute_sigma=True,
                       bounds=([0, 3, 0.5], [0.2, 8, 6]))
    pe = np.sqrt(np.diag(pc))
    # versi two-fluid (p = 4 tetap)
    p4, c4 = curve_fit(lambda x, s0, Tc: sigma_sc_model(x, s0, Tc, 4), T[m], sig_sc[m],
                       p0=[0.09, 5], sigma=dsig_sc[m], absolute_sigma=True)
    e4 = np.sqrt(np.diag(c4))
    chi_p = np.sum(((sig_sc[m] - sigma_sc_model(T[m], *pp)) / dsig_sc[m]) ** 2) / (m.sum() - 3)
    chi_4 = np.sum(((sig_sc[m] - sigma_sc_model(T[m], *p4, 4)) / dsig_sc[m]) ** 2) / (m.sum() - 2)

    lam = lamda_nm(pp[0])
    dlam = 0.5 * lam * pe[0] / pp[0]
    print(f"p bebas : sigma_sc(0) = {pp[0]:.4f}+-{pe[0]:.4f}, Tc = {pp[1]:.2f}+-{pe[1]:.2f} K,"
          f" p = {pp[2]:.2f}+-{pe[2]:.2f}, chi2r = {chi_p:.2f}")
    print(f"p = 4   : sigma_sc(0) = {p4[0]:.4f}+-{e4[0]:.4f}, Tc = {p4[1]:.2f}+-{e4[1]:.2f} K,"
          f" chi2r = {chi_4:.2f}")
    print(f"lambda(0) = {lam:.0f} +- {dlam:.0f} nm")

    np.savetxt(os.path.join(args.out, "hasil_fit.csv"),
               np.column_stack([T, sig, dsig, sig_sc, dsig_sc, hasil[:, 4], hasil[:, 5]]),
               delimiter=",", fmt="%.5f",
               header="T_K,sigma_us-1,err,sigma_sc_us-1,err_sc,B_G,chi2r", comments="")

    # ---------- plot 1: contoh spektrum ----------
    plt.rcParams.update({"font.size": 10, "font.family": "serif"})
    fig, ax = plt.subplots(2, 1, figsize=(6.5, 5), sharex=True)
    for axi, Tk in zip(ax, (min(spek), max(spek))):
        t, a, e, popt = spek[Tk]
        k = t < 6
        axi.errorbar(t[k], a[k], e[k], fmt=".", ms=2, color="0.45", elinewidth=0.4)
        tt = np.linspace(0.1, 6, 3000)
        axi.plot(tt, model(tt, *popt), "r-", lw=1)
        axi.set_ylabel("Asimetri (%)")
        axi.text(0.98, 0.88, f"T = {Tk:g} K,  $\\sigma$ = {popt[4]:.3f} $\\mu$s$^{{-1}}$",
                 transform=axi.transAxes, ha="right", bbox=dict(fc="w", ec="none"))
        axi.set_ylim(-9, 9)
    ax[1].set_xlabel(r"t ($\mu$s)")
    fig.tight_layout()
    fig.savefig(os.path.join(args.out, "fig1_spektrum.png"), dpi=200)

    # ---------- plot 2: sigma(T) ----------
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    gaya = {1: ("o", "k"), 3: ("s", "tab:blue"), 5: ("^", "tab:orange")}
    for b, (Tb, sb, eb) in ref.items():
        mk, c = gaya[b]
        ax[0].errorbar(Tb, sb, eb, fmt=mk, mfc="none", color=c, ms=5, capsize=2,
                       label=f"fit1.dat bunching {b}")
    ax[0].errorbar(T, sig, dsig, fmt="o", color="tab:red", ms=3, capsize=2,
                   label="fit ulang (skrip ini, b1)")
    ax[0].axhline(sig_n, ls="--", color="0.5", lw=0.8)
    ax[0].text(9.9, sig_n + 0.002, r"$\sigma_n$", ha="right", color="0.4")
    ax[0].set_xlabel("T (K)")
    ax[0].set_ylabel(r"$\sigma$ ($\mu$s$^{-1}$)")
    ax[0].legend(fontsize=8)
    ax[0].set_title("(a) laju depolarisasi total")

    ax[1].errorbar(T, sig_sc, dsig_sc, fmt="o", color="k", ms=4, capsize=2, label="data")
    Tf = np.linspace(0, 8.5, 400)
    ax[1].plot(Tf, sigma_sc_model(Tf, *pp), "r-",
               label=f"$p$ bebas: $T_c$={pp[1]:.2f} K, $p$={pp[2]:.1f}")
    ax[1].plot(Tf, sigma_sc_model(Tf, *p4, 4), "b--",
               label=f"two-fluid ($p$=4): $T_c$={p4[1]:.2f} K")
    ax[1].set_xlabel("T (K)")
    ax[1].set_ylabel(r"$\sigma_{sc}$ ($\mu$s$^{-1}$)")
    ax[1].set_xlim(0, 8.5)
    ax[1].legend(fontsize=8)
    ax[1].set_title(r"(b) $\sigma_{sc}=\sqrt{\sigma^2-\sigma_n^2}$")
    # lambda^-2 sebanding linear dengan sigma_sc
    k = 1e-12 / (0.0609 * 2 * np.pi * 135.54 * PHI0)   # um^-2 per (1/us)
    sec = ax[1].secondary_yaxis("right", functions=(lambda s: s * k, lambda y: y / k))
    sec.set_ylabel(r"$\lambda^{-2}$ ($\mu$m$^{-2}$)")
    fig.tight_layout()
    fig.savefig(os.path.join(args.out, "fig2_sigma_T.png"), dpi=200)


if __name__ == "__main__":
    main()

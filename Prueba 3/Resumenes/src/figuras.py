"""Genera las figuras de los resúmenes de la Prueba 3 (Cap. 5, 6 y 7 de Rybicki & Lightman)."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.special import kv
from scipy.integrate import quad

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fig")
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "font.size": 10, "axes.labelsize": 10, "legend.fontsize": 8.5,
    "mathtext.fontset": "cm", "font.family": "serif",
    "axes.grid": True, "grid.alpha": 0.3, "savefig.bbox": "tight",
    "figure.dpi": 150,
})
C = ["#1f4e9c", "#c0392b", "#1e8449", "#8e44ad", "#d68910"]

k_B, h, c, me, e, mp = 1.380649e-16, 6.626e-27, 2.998e10, 9.109e-28, 4.803e-10, 1.6726e-24


def save(fig, name):
    fig.savefig(os.path.join(OUT, name))
    plt.close(fig)
    print("ok", name)


# ======================================================================
# CAPÍTULO 5
# ======================================================================
def fig5_espectro_brems():
    fig, axs = plt.subplots(1, 2, figsize=(9.5, 3.2))
    nu = np.logspace(13, 20, 600)
    for T, col in zip([1e6, 1e7, 1e8], C):
        eps = 6.8e-38 * T ** -0.5 * np.exp(-h * nu / (k_B * T))  # n_e=n_i=1, Z=1, g=1
        axs[0].loglog(nu, eps, color=col, label=f"$T=10^{{{int(np.log10(T))}}}$ K")
        axs[0].axvline(k_B * T / h, color=col, ls=":", lw=0.8)
    axs[0].set_ylim(1e-45, 1e-40)
    axs[0].set_xlabel(r"$\nu$ [Hz]"); axs[0].set_ylabel(r"$\epsilon_\nu^{ff}/(n_en_i)$ [erg s$^{-1}$cm$^{3}$Hz$^{-1}$]")
    axs[0].set_title(r"Emisión térmica ($\bar g_{ff}=1$): plana hasta $h\nu\sim kT$", fontsize=9)
    axs[0].legend()
    T = 1e7
    for col, lab, fac in [(C[0], r"$n^2L$ bajo", 1), (C[1], r"$\times10^2$", 1e2), (C[2], r"$\times10^4$", 1e4)]:
        x = h * nu / (k_B * T)
        tau = 1e-9 * fac * x ** -3 * (-np.expm1(-x))
        B = 2 * h * nu ** 3 / c ** 2 / np.expm1(x)
        I = B * (-np.expm1(-tau))
        axs[1].loglog(nu, I, color=col, label=lab)
    axs[1].loglog(nu, 2 * h * nu ** 3 / c ** 2 / np.expm1(h * nu / (k_B * T)), "k--", lw=0.8, label=r"$B_\nu(T)$")
    axs[1].set_ylim(1e-12, 1e-1)
    axs[1].set_xlabel(r"$\nu$ [Hz]"); axs[1].set_ylabel(r"$I_\nu$ (unid. arb.)")
    axs[1].set_title(r"Con autoabsorción: $I_\nu=B_\nu(1-e^{-\tau_\nu})$, $\propto\nu^2$ a baja $\nu$", fontsize=9)
    axs[1].legend(fontsize=7.5)
    fig.tight_layout()
    save(fig, "fig5_espectro_brems.pdf")


def fig5_hii_radio():
    nu = np.logspace(7.5, 11.5, 400)
    T = 1e4
    fig, axs = plt.subplots(1, 2, figsize=(9.5, 3.2))
    for nut, col in zip([0.1e9, 0.4e9, 2e9], C):
        tau = (nu / nut) ** -2.1
        Tb = T * (1 - np.exp(-tau))
        axs[0].loglog(nu / 1e9, Tb, color=col, label=rf"$\nu_t={nut/1e9:g}$ GHz")
        axs[1].loglog(nu / 1e9, Tb * (nu / 1e9) ** 2, color=col)
    axs[0].axhline(T, color="k", ls=":", lw=0.8); axs[0].text(30, 1.3e4, r"$T_b\to T_e$")
    axs[0].set_xlabel(r"$\nu$ [GHz]"); axs[0].set_ylabel(r"$T_b$ [K]"); axs[0].legend()
    axs[0].set_title(r"Región HII: $T_b=T_e(1-e^{-\tau_\nu})$, $\tau_\nu\propto\nu^{-2.1}$", fontsize=9)
    axs[1].set_xlabel(r"$\nu$ [GHz]"); axs[1].set_ylabel(r"$S_\nu\propto T_b\nu^2$ (unid. arb.)")
    axs[1].set_title(r"Densidad de flujo: $\nu^2$ (gruesa) $\to\nu^{-0.1}$ (delgada)", fontsize=9)
    fig.tight_layout()
    save(fig, "fig5_hii_radio.pdf")


def fig5_enfriamiento():
    T = np.logspace(4.2, 8.7, 400)
    ff = 1.4e-27 * 1.2 * np.sqrt(T)
    line = 1.1e-22 * (T / 1e6) ** -0.7 * np.exp(-(10 ** 4.9 / T) ** 4) * np.exp(-(T / 3e7) ** 1.5)
    fig, ax = plt.subplots(figsize=(6.2, 3.0))
    ax.loglog(T, ff, color=C[0], lw=2, label=r"bremsstrahlung $1.4\times10^{-27}\bar g\,T^{1/2}$")
    ax.loglog(T, line, color=C[1], lw=2, ls="--", label=r"líneas (aprox. $1.1\times10^{-22}T_6^{-0.7}$)")
    ax.loglog(T, ff + line, color="k", lw=1, label="total (esquemático)")
    ax.set_xlabel(r"$T$ [K]"); ax.set_ylabel(r"$\Lambda(T)$ [erg cm$^3$ s$^{-1}$]")
    ax.set_title("Función de enfriamiento del gas caliente (abundancia solar, esquemática)", fontsize=9)
    ax.legend(fontsize=7.5); ax.set_ylim(1e-24, 1e-21)
    save(fig, "fig5_enfriamiento.pdf")


def fig5_colapso():
    R = np.logspace(1, -1.2, 400)          # R/R_1 en unidades del radio de transición
    Lthin = R ** -3
    Lthick = R ** 2
    L = np.minimum(Lthin, Lthick)
    fig, ax = plt.subplots(figsize=(5.8, 2.8))
    x = np.log10(1 / R)
    ax.semilogy(x, Lthin, "--", color=C[0], label=r"delgada $L\propto M_0^2T_0^{1/2}R^{-3}$")
    ax.semilogy(x, Lthick, "--", color=C[1], label=r"gruesa $L=4\pi R^2\sigma T_0^4$")
    ax.semilogy(x, L, color="k", lw=2, label="luminosidad real")
    ax.axvline(0, color="gray", ls=":"); ax.text(0.03, 3e-3, r"$t_1$", fontsize=11)
    ax.set_xlabel(r"$\log_{10}(R_1/R)$  (avanza el colapso $\rightarrow$ tiempo)"); ax.set_ylabel(r"$L/L(t_1)$")
    ax.set_ylim(1e-3, 30); ax.legend(fontsize=7.5)
    ax.set_title("Prob. 5.1: esfera isoterma en colapso", fontsize=9)
    save(fig, "fig5_colapso.pdf")


def fig5_gaunt_impacto():
    """Esquema de la colisión electrón-ion y del pulso de aceleración."""
    fig, axs = plt.subplots(1, 2, figsize=(9.5, 2.9))
    ax = axs[0]
    x = np.linspace(-3, 3, 200)
    ax.plot(x, 1 + 0.08 * np.exp(-x ** 2), color=C[0], lw=1.5)
    ax.plot(0, 0, "o", color=C[1], ms=12); ax.text(0.15, -0.25, "ion $Ze$", color=C[1])
    ax.annotate("", xy=(2.8, 1.0), xytext=(1.8, 1.0), arrowprops=dict(arrowstyle="-|>", color=C[0]))
    ax.text(-2.9, 1.15, "electrón, $v$", color=C[0])
    ax.annotate("", xy=(0, 0.95), xytext=(0, 0.08), arrowprops=dict(arrowstyle="<|-|>", color="gray"))
    ax.text(0.1, 0.5, "$b$", fontsize=12)
    ax.text(-2.9, 0.4, r"$\tau\sim b/v$", fontsize=11)
    ax.set_xlim(-3.2, 3.2); ax.set_ylim(-0.5, 1.5); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title("Geometría del encuentro (pequeño ángulo)", fontsize=9)
    w = np.logspace(-2, 1, 300)
    axs[1].loglog(w, (w * kv(1, w)) ** 2 + (w * kv(0, w)) ** 2, color=C[0], lw=2, label="exacto (trayectoria recta)")
    axs[1].loglog(w, np.where(w < 1, 1, 1e-6), "--", color=C[1], label=r"aprox.: plano hasta $\omega\sim v/b$")
    axs[1].set_ylim(1e-3, 3)
    axs[1].set_xlabel(r"$\omega b/v$"); axs[1].set_ylabel(r"$\propto dW/d\omega$")
    axs[1].set_title("Espectro de una sola colisión", fontsize=9); axs[1].legend(fontsize=7.5)
    fig.tight_layout()
    save(fig, "fig5_colision.pdf")


# ======================================================================
# CAPÍTULO 6
# ======================================================================
def F_sync(x):
    return x * quad(lambda t: kv(5 / 3, t), x, np.inf, limit=200)[0]


def fig6_helice():
    fig = plt.figure(figsize=(4.2, 4.0))
    ax = fig.add_subplot(projection="3d")
    t = np.linspace(0, 6 * np.pi, 600)
    ax.plot(np.cos(t), np.sin(t), 0.25 * t, color=C[0], lw=1.8)
    for xx, yy in [(-1.4, -1.4), (1.4, -1.4), (-1.4, 1.4), (1.4, 1.4)]:
        ax.plot([xx, xx], [yy, yy], [0, 5], color="gray", lw=0.8)
        ax.quiver(xx, yy, 4.6, 0, 0, 0.5, color="gray", arrow_length_ratio=0.6)
    ax.text(1.5, 1.5, 5.2, r"$\mathbf{B}$", fontsize=12)
    i = 300
    ax.quiver(np.cos(t[i]), np.sin(t[i]), 0.25 * t[i], -np.sin(t[i]), np.cos(t[i]), 0.25, length=1.2, color=C[1])
    ax.text(np.cos(t[i]) - 0.3, np.sin(t[i]) + 1.0, 0.25 * t[i] + 0.4, r"$\mathbf{v}$", color=C[1], fontsize=12)
    ax.set_axis_off(); ax.set_box_aspect((1, 1, 1.4))
    ax.set_title(r"Movimiento helicoidal; ángulo de paso $\alpha$", fontsize=9)
    save(fig, "fig6_helice.pdf")


def fig6_Fx():
    x = np.logspace(-4, 1.2, 250)
    F = np.array([F_sync(xi) for xi in x])
    G = x * kv(2 / 3, x)
    fig, axs = plt.subplots(1, 2, figsize=(9.5, 3.1))
    axs[0].plot(x, F, color=C[0], lw=2, label=r"$F(x)=x\int_x^\infty K_{5/3}$")
    axs[0].plot(x, G, color=C[1], lw=1.5, ls="--", label=r"$G(x)=xK_{2/3}(x)$")
    axs[0].axvline(0.29, color="gray", ls=":"); axs[0].text(0.31, 0.15, r"máx. $x=0.29$")
    axs[0].set_xlim(0, 4); axs[0].set_xlabel(r"$x=\omega/\omega_c$"); axs[0].legend()
    axs[0].set_title("Espectro de un electrón (lineal)", fontsize=9)
    axs[1].loglog(x, F, color=C[0], lw=2, label="$F(x)$")
    from scipy.special import gamma as Gm
    axs[1].loglog(x, 4 * np.pi / (np.sqrt(3) * Gm(1 / 3)) * (x / 2) ** (1 / 3), ":", color=C[2], label=r"$\propto x^{1/3}$ ($x\ll1$)")
    axs[1].loglog(x, np.sqrt(np.pi / 2) * np.exp(-x) * np.sqrt(x), ":", color=C[3], label=r"$\propto x^{1/2}e^{-x}$ ($x\gg1$)")
    axs[1].set_ylim(1e-3, 2); axs[1].set_xlabel(r"$x=\omega/\omega_c$"); axs[1].legend()
    axs[1].set_title("Asintóticas (log-log)", fontsize=9)
    fig.tight_layout()
    save(fig, "fig6_Fx.pdf")


def fig6_espectro_pl():
    nu = np.logspace(7, 16, 600)
    p = 2.5
    nu_a, nu_b = 1e9, 1e13
    tau = (nu / nu_a) ** (-(p + 4) / 2)
    S = (nu / nu_a) ** 2.5 * (-np.expm1(-tau))
    S = S * np.where(nu > nu_b, (nu / nu_b) ** -0.5, 1)
    fig, ax = plt.subplots(figsize=(6.4, 3.2))
    ax.loglog(nu, S / S.max(), color="k", lw=2)
    ax.text(1.5e7, 2e-3, r"$\nu^{5/2}$ (autoabsorbida)", color=C[1])
    ax.text(2e10, 0.25, rf"$\nu^{{-(p-1)/2}}=\nu^{{-{(p-1)/2:.2f}}}$", color=C[0])
    ax.text(1e14, 1.2e-2, r"$\nu^{-p/2}$ (enfriada)", color=C[2])
    ax.axvline(nu_a, color="gray", ls=":"); ax.axvline(nu_b, color="gray", ls=":")
    ax.text(nu_a * 1.2, 3e-5, r"$\nu_a$"); ax.text(nu_b * 1.2, 3e-5, r"$\nu_b$")
    ax.set_ylim(1e-5, 2); ax.set_xlabel(r"$\nu$ [Hz]"); ax.set_ylabel(r"$S_\nu$ (norm.)")
    ax.set_title(rf"Espectro sincrotrón de una ley de potencias ($p={p}$)", fontsize=9)
    save(fig, "fig6_espectro_pl.pdf")


def fig6_suma_electrones():
    """Construcción del espectro de ley de potencias como suma de espectros individuales."""
    x = np.logspace(-3, 1.3, 200)
    Fx = np.array([F_sync(xi) for xi in x])
    nu = np.logspace(-2, 6, 400)
    p = 2.5
    gam = np.logspace(0, 3, 13)
    fig, ax = plt.subplots(figsize=(6.4, 3.2))
    tot = np.zeros_like(nu)
    for g in gam:
        nuc = g ** 2
        spec = np.interp(nu / nuc, x, Fx, left=0, right=0) * g ** (-p) * g  # N(g) dg con dg ~ g
        tot += spec
        ax.loglog(nu, spec, color="gray", lw=0.6)
    ax.loglog(nu, tot, color=C[0], lw=2, label="suma")
    ax.loglog(nu, 0.6 * nu ** (-(p - 1) / 2), "--", color=C[1], label=r"$\propto\nu^{-(p-1)/2}$")
    ax.set_ylim(1e-6, 3); ax.set_xlabel(r"$\nu$ (unid. de $\nu_c(\gamma=1)$)"); ax.set_ylabel(r"$P_\nu$")
    ax.legend(); ax.set_title(r"Cada $\gamma$ emite cerca de $\nu_c\propto\gamma^2$: la suma da una ley de potencias", fontsize=9)
    save(fig, "fig6_suma_electrones.pdf")


def fig6_polarizacion():
    p = np.linspace(1, 5, 200)
    fig, ax = plt.subplots(figsize=(5.0, 2.8))
    ax.plot(p, (p + 1) / (p + 7 / 3), color=C[0], lw=2)
    ax.plot(2.5, 3.5 / (2.5 + 7 / 3), "o", color=C[1]); ax.text(2.6, 0.70, r"$p=2.5$: $\Pi=72\%$", color=C[1])
    ax.set_xlabel("$p$"); ax.set_ylabel(r"$\Pi=(p+1)/(p+7/3)$")
    ax.set_title("Polarización lineal máxima (campo uniforme)", fontsize=9)
    save(fig, "fig6_polarizacion.pdf")


def fig6_enfriamiento():
    A = 1.938e-9
    yr = 3.156e7
    t = np.logspace(0, 10, 300) * yr
    fig, ax = plt.subplots(figsize=(5.8, 2.9))
    for B, col in [(1e-5, C[0]), (3e-4, C[1]), (1.0, C[2])]:
        g0 = 1e6
        ax.loglog(t / yr, g0 / (1 + A * g0 * B ** 2 * t), color=col, label=f"$B={B:g}$ G")
    ax.set_xlabel("$t$ [años]"); ax.set_ylabel(r"$\gamma(t)$"); ax.legend()
    ax.set_title(r"Prob. 6.1: $\gamma=\gamma_0/(1+A\gamma_0t)$, $\gamma_0=10^6$", fontsize=9)
    save(fig, "fig6_enfriamiento.pdf")


def fig6_ciclotron_sincrotron():
    """Campo de radiación exacto de una carga en órbita circular, observador en el plano orbital."""
    fig, axs = plt.subplots(2, 3, figsize=(10, 4.6))
    for j, b in enumerate([0.1, 0.5, 0.9]):
        tp = np.linspace(0, 4 * np.pi, 20000)   # omega0 t'
        r = np.array([b * np.cos(tp), b * np.sin(tp)])          # en unidades c/omega0
        bet = np.array([-b * np.sin(tp), b * np.cos(tp)])
        bdot = np.array([-b * np.cos(tp), -b * np.sin(tp)])
        n = np.array([1.0, 0.0])
        kappa = 1 - bet[0]
        # n x ((n - beta) x bdot): componente y (en el plano)
        nb = n[:, None] - bet
        cross_z = nb[0] * bdot[1] - nb[1] * bdot[0]
        Ey = cross_z / kappa ** 3            # n x (z cross) -> y component = -(-cross_z)
        tobs = tp - r[0]
        tt = np.linspace(tobs[0] + 0.1, tobs[0] + 0.1 + 4 * np.pi, 4096, endpoint=False)
        E = np.interp(tt, tobs, Ey)
        axs[0, j].plot(tt / (2 * np.pi), E / np.abs(E).max(), color=C[j])
        axs[0, j].set_title(rf"$\beta={b}$", fontsize=9); axs[0, j].set_xlabel(r"$t_{\rm obs}/T$")
        spec = np.abs(np.fft.rfft(E)) ** 2
        harm = np.arange(len(spec)) / 2.0
        sel = (harm >= 1) & (harm <= 40) & (np.abs(harm - np.round(harm)) < 1e-9)
        axs[1, j].vlines(harm[sel], 0, spec[sel] / spec[sel].max(), color=C[j], lw=2)
        axs[1, j].set_yscale("log"); axs[1, j].set_ylim(1e-6, 2)
        axs[1, j].set_xlabel(r"armónico $\omega/\omega_B$"); axs[1, j].set_xlim(0, 41 if b > 0.6 else 10)
    axs[0, 0].set_ylabel(r"$E_{\rm rad}(t)$ (norm.)"); axs[1, 0].set_ylabel("potencia por armónico")
    fig.suptitle("§6.6: de ciclotrón ($\\beta\\ll1$, una línea) a sincrotrón ($\\beta\\to1$, pulsos y muchos armónicos)", fontsize=9.5)
    fig.tight_layout()
    save(fig, "fig6_ciclotron_sincrotron.pdf")


def fig6_jet():
    th = np.linspace(1, 90, 300)
    fig, axs = plt.subplots(1, 2, figsize=(9.5, 3.0))
    a = 0.7
    for b, col in zip([0.5, 0.9, 0.99], C):
        mu = np.cos(np.radians(th))
        Rj = ((1 + b * mu) / (1 - b * mu)) ** (2 + a)
        axs[0].semilogy(th, Rj, color=col, label=rf"$\beta={b}$")
        g = 1 / np.sqrt(1 - b ** 2)
        D = 1 / (g * (1 - b * mu))
        axs[1].semilogy(th, D ** (3 + a), color=col, label=rf"$\beta={b}$")
    axs[0].set_xlabel(r"$\theta$ [°]"); axs[0].set_ylabel(r"$S_{\rm jet}/S_{\rm contrajet}$")
    axs[0].set_title(r"Cociente chorro/contrachorro, $\alpha=0.7$ (chorro continuo)", fontsize=9); axs[0].legend()
    axs[1].axhline(1, color="k", lw=0.6)
    axs[1].set_xlabel(r"$\theta$ [°]"); axs[1].set_ylabel(r"$\mathcal{D}^{3+\alpha}$")
    axs[1].set_title("Amplificación Doppler de una mancha", fontsize=9); axs[1].legend()
    fig.tight_layout()
    save(fig, "fig6_jet.pdf")


# ======================================================================
# CAPÍTULO 7
# ======================================================================
def sigma_KN(x):
    return 0.75 * ((1 + x) / x ** 3 * (2 * x * (1 + x) / (1 + 2 * x) - np.log(1 + 2 * x))
                   + np.log(1 + 2 * x) / (2 * x) - (1 + 3 * x) / (1 + 2 * x) ** 2)


def fig7_klein_nishina():
    fig = plt.figure(figsize=(10, 3.2))
    ax = fig.add_subplot(1, 2, 1)
    x = np.logspace(-3, 3, 400)
    ax.loglog(x, sigma_KN(x), color=C[0], lw=2, label="Klein–Nishina")
    ax.loglog(x, np.where(x < 0.1, 1 - 2 * x, np.nan), ":", color=C[1], label=r"$1-2x$")
    ax.loglog(x, np.where(x > 3, 3 / (8 * x) * (np.log(2 * x) + 0.5), np.nan), ":", color=C[2], label=r"$\frac{3}{8x}(\ln 2x+\frac{1}{2})$")
    ax.set_xlabel(r"$x=h\nu/m_ec^2$"); ax.set_ylabel(r"$\sigma/\sigma_T$"); ax.legend()
    ax.set_title("Sección eficaz total", fontsize=9)
    ax2 = fig.add_subplot(1, 2, 2, projection="polar")
    th = np.linspace(0, 2 * np.pi, 500)
    for xx, col in zip([0.0, 0.1, 1, 10], C):
        r = 1 / (1 + xx * (1 - np.cos(th)))
        ds = 0.5 * r ** 2 * (1 / r + r - np.sin(th) ** 2)
        ax2.plot(th, ds, color=col, label=f"$x={xx:g}$")
    ax2.set_theta_zero_location("E"); ax2.set_rticks([0.5, 1])
    ax2.legend(loc="lower left", bbox_to_anchor=(1.0, 0.0))
    ax2.set_title(r"$\frac{d\sigma}{d\Omega}/r_0^2$; fotón incidente desde la izquierda", fontsize=9)
    fig.tight_layout()
    save(fig, "fig7_klein_nishina.pdf")


def fig7_desplazamiento():
    th = np.linspace(0, np.pi, 300)
    fig, ax = plt.subplots(figsize=(5.8, 2.9))
    for x, col in zip([0.01, 0.1, 1, 10], C):
        ax.plot(np.degrees(th), 1 / (1 + x * (1 - np.cos(th))), color=col, label=f"$\\epsilon/m_ec^2={x:g}$")
    ax.set_xlabel(r"$\theta$ [°]"); ax.set_ylabel(r"$\epsilon_1/\epsilon$"); ax.legend(fontsize=7.5)
    ax.set_title(r"Efecto Compton: $\epsilon_1=\epsilon/[1+\frac{\epsilon}{mc^2}(1-\cos\theta)]$", fontsize=9)
    ax.set_xticks(range(0, 181, 30))
    save(fig, "fig7_desplazamiento.pdf")


def fig7_espectro_simple():
    x = np.linspace(1e-4, 1, 400)
    fig, axs = plt.subplots(1, 2, figsize=(9.5, 3.0))
    axs[0].plot(x, 2 / 3 * (1 - x), color=C[0], lw=2, label=r"isótropo: $\frac{2}{3}(1-x)$")
    axs[0].plot(x, 2 * x * np.log(x) + x + 1 - 2 * x ** 2, "--", color=C[1], lw=2, label=r"exacto: $2x\ln x+x+1-2x^2$")
    axs[0].set_xlabel(r"$x=\epsilon_1/(4\gamma^2\epsilon_0)$"); axs[0].set_ylabel("$f(x)$"); axs[0].legend()
    axs[0].set_title(r"Espectro de dispersión simple, $\gamma\gg1$", fontsize=9)
    e1 = np.linspace(0.01, 5, 2000)
    for b, col in zip([0.1, 0.3, 0.5, 0.7], C):
        g2 = 1 / (1 - b ** 2)
        j = np.where((e1 > (1 - b) / (1 + b)) & (e1 < 1), (1 + b) * e1 - (1 - b),
                     np.where((e1 >= 1) & (e1 < (1 + b) / (1 - b)), (1 + b) - e1 * (1 - b), 0)) / (4 * g2 * b ** 2)
        axs[1].plot(e1, j, color=col, label=rf"$\beta={b}$")
    axs[1].set_xlabel(r"$\epsilon_1/\epsilon_0$"); axs[1].set_ylabel(r"$\epsilon_0 j(\epsilon_1)/N\sigma_TcF_0$")
    axs[1].set_title("Fotones monoenergéticos sobre electrones de un solo $\\beta$", fontsize=9); axs[1].legend()
    fig.tight_layout()
    save(fig, "fig7_espectro_simple.pdf")


def fig7_sed():
    lnu = np.linspace(8, 27, 600)
    def bump(l, lp, w, a):
        return a * np.exp(-(l - lp) ** 2 / (2 * w ** 2))
    sync = bump(lnu, 14.5, 1.8, 1.0)
    ic = bump(lnu, 23.5, 1.9, 0.6)
    fig, ax = plt.subplots(figsize=(6.4, 3.0))
    ax.plot(lnu, np.log10(sync + 1e-6), color=C[0], label="sincrotrón")
    ax.plot(lnu, np.log10(ic + 1e-6), color=C[1], label="Compton inverso (SSC / externo)")
    ax.plot(lnu, np.log10(sync + ic + 1e-6), "k", lw=1)
    ax.annotate("", xy=(23.5, 0.2), xytext=(14.5, 0.2), arrowprops=dict(arrowstyle="-|>", color="gray"))
    ax.text(17.6, 0.3, r"$\times\frac{4}{3}\gamma^2$", color="gray")
    ax.text(20.5, -1.9, r"$\frac{L_{\rm IC}}{L_{\rm sinc}}=\frac{U_{\rm ph}}{U_B}$", fontsize=11)
    ax.set_ylim(-3, 0.8); ax.set_xlabel(r"$\log_{10}\nu$ [Hz]"); ax.set_ylabel(r"$\log_{10}\nu F_\nu$ (unid. arb.)")
    ax.set_title("SED de dos jorobas típica de un blazar (esquemática)", fontsize=9); ax.legend(fontsize=8)
    save(fig, "fig7_sed.pdf")


def fig7_comptonizacion():
    x = np.logspace(-4, 1.2, 500)
    fig, axs = plt.subplots(1, 2, figsize=(9.5, 3.1))
    for y, col in zip([0.1, 0.3, 3, 10], C):
        m = -1.5 - np.sqrt(2.25 + 4 / y) if y < 1 else -1.5 + np.sqrt(2.25 + 4 / y)
        I = x ** (3 + m) * np.exp(-x)
        I = I / I[np.argmin(np.abs(x - 1e-3))]
        axs[0].loglog(x, I * x ** 0, color=col, label=rf"$y={y}$, $I_\nu\propto\nu^{{3+m}}$, $m={m:.2f}$")
    xw = x
    axs[0].loglog(xw, 3e9 * xw ** 3 * np.exp(-xw), "k--", lw=1, label=r"Wien $x^3e^{-x}$ (saturado)")
    axs[0].set_ylim(1e-4, 1e12); axs[0].set_xlabel(r"$x=h\nu/kT$"); axs[0].set_ylabel(r"$I_\nu$ (unid. arb.)")
    axs[0].set_title("Comptonización no saturada (fotones blandos)", fontsize=9); axs[0].legend(fontsize=6.8)
    yy = np.logspace(-2, 2, 300)
    axs[1].semilogx(yy, 3 + (-1.5 - np.sqrt(2.25 + 4 / yy)), color=C[0], label=r"raíz $-$ ($y\ll1$)")
    axs[1].semilogx(yy, 3 + (-1.5 + np.sqrt(2.25 + 4 / yy)), color=C[1], label=r"raíz $+$ ($y\gg1$)")
    axs[1].axhline(3, color="gray", ls=":"); axs[1].axhline(0, color="k", lw=0.6)
    axs[1].set_ylim(-8, 8); axs[1].set_xlabel("$y$"); axs[1].set_ylabel(r"índice $3+m$ de $I_\nu$")
    axs[1].set_title(r"$m(m+3)=4/y$", fontsize=9); axs[1].legend()
    fig.tight_layout()
    save(fig, "fig7_comptonizacion.pdf")


def fig7_amplificacion():
    fig, ax = plt.subplots(figsize=(5.8, 2.9))
    kT = np.logspace(-1, 2.3, 300)  # keV
    for tau, col in zip([0.3, 1, 3, 10], C):
        y = 4 * kT / 511 * np.maximum(tau, tau ** 2)
        ax.loglog(kT, np.exp(y), color=col, label=rf"$\tau_{{es}}={tau}$")
    ax.set_ylim(1, 1e4); ax.set_xlabel(r"$kT$ [keV]"); ax.set_ylabel(r"$\epsilon_f/\epsilon_i=e^y$")
    ax.set_title(r"Ganancia de energía de un fotón blando: $y=\frac{4kT}{mc^2}\max(\tau,\tau^2)$", fontsize=9)
    ax.legend()
    save(fig, "fig7_amplificacion.pdf")


if __name__ == "__main__":
    for f in [fig5_espectro_brems, fig5_hii_radio, fig5_enfriamiento, fig5_colapso, fig5_gaunt_impacto,
              fig6_helice, fig6_Fx, fig6_espectro_pl, fig6_suma_electrones, fig6_polarizacion, fig6_enfriamiento,
              fig6_ciclotron_sincrotron, fig6_jet,
              fig7_klein_nishina, fig7_desplazamiento, fig7_espectro_simple, fig7_sed, fig7_comptonizacion,
              fig7_amplificacion]:
        f()

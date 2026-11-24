"""Genera las figuras de los resúmenes de la Prueba 1 (atmósferas estelares, Clases 1 a 11)."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.special import wofz

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fig")
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "font.size": 10, "axes.labelsize": 10, "legend.fontsize": 8.5,
    "mathtext.fontset": "cm", "font.family": "serif",
    "axes.grid": True, "grid.alpha": 0.3, "savefig.bbox": "tight",
    "figure.dpi": 150,
})
C = ["#1f4e9c", "#c0392b", "#1e8449", "#8e44ad", "#d68910"]

# SI
h, c, k = 6.626e-34, 2.998e8, 1.381e-23
kev = 8.617e-5          # eV/K
mu_ = 1.661e-27


def save(fig, name):
    fig.savefig(os.path.join(OUT, name))
    plt.close(fig)
    print("ok", name)


def B_lam(lam, T):
    return 2 * h * c ** 2 / lam ** 5 / np.expm1(h * c / (lam * k * T))


def B_nu(nu, T):
    return 2 * h * nu ** 3 / c ** 2 / np.expm1(h * nu / (k * T))


# ======================================================================
# TEMA 1: radiación de cuerpo negro, campo de radiación, transporte
# ======================================================================
def fig1_planck():
    fig, axs = plt.subplots(1, 2, figsize=(9.5, 3.3))
    lam = np.linspace(0.05, 2.2, 800) * 1e-6
    ref = B_lam(2.898e-3 / 7000, 7000)
    for T, col in zip([7000, 5772, 4500], C):
        axs[0].plot(lam * 1e6, B_lam(lam, T) / ref, color=col, label=f"{T} K")
        lm = 2.898e-3 / T
        axs[0].plot(lm * 1e6, B_lam(lm, T) / ref, "o", color=col, ms=4)
    Ts = np.linspace(3500, 9000, 50)
    axs[0].plot(2.898e-3 / Ts * 1e6, B_lam(2.898e-3 / Ts, Ts) / ref, "k--", lw=0.8, label=r"$\lambda_{\max}T=$ cte")
    axs[0].axvspan(0.38, 0.75, color="gold", alpha=0.15)
    axs[0].set_xlabel(r"$\lambda$ [$\mu$m]"); axs[0].set_ylabel(r"$B_\lambda/B_\lambda^{\max}(7000\,{\rm K})$")
    axs[0].set_title("Planck: más caliente = más brillante en todo $\\lambda$", fontsize=9)
    axs[0].legend()
    nu = np.logspace(10, 16, 600)
    T = 5772
    axs[1].loglog(nu, B_nu(nu, T), "k", lw=2, label="Planck")
    axs[1].loglog(nu, 2 * nu ** 2 * k * T / c ** 2, color=C[0], ls="--", label=r"Rayleigh–Jeans $2\nu^2kT/c^2$")
    axs[1].loglog(nu, 2 * h * nu ** 3 / c ** 2 * np.exp(-h * nu / (k * T)), color=C[1], ls="--", label=r"Wien $\frac{2h\nu^3}{c^2}e^{-h\nu/kT}$")
    axs[1].axvline(k * T / h, color="gray", ls=":", lw=0.8)
    axs[1].text(k * T / h * 1.2, 1e-14, r"$h\nu=kT$", fontsize=8)
    axs[1].set_ylim(1e-16, 1e-6)
    axs[1].set_xlabel(r"$\nu$ [Hz]"); axs[1].set_ylabel(r"$B_\nu$ [W m$^{-2}$ Hz$^{-1}$ sr$^{-1}$]")
    axs[1].set_title("Los dos límites ($T=5772$ K)", fontsize=9)
    axs[1].legend(fontsize=7.5)
    fig.tight_layout()
    save(fig, "fig1_planck.pdf")


def fig1_capa():
    fig, axs = plt.subplots(1, 2, figsize=(9.5, 3.2))
    tau = np.logspace(-2, 1.3, 400)
    S = 1.0
    for I0, col, lab in [(0, C[0], r"$I_0=0$ (sin fondo)"), (2, C[1], r"$I_0=2S$ (fondo caliente)"), (0.5, C[2], r"$I_0=S/2$ (fondo frío)")]:
        axs[0].semilogx(tau, I0 * np.exp(-tau) + S * (1 - np.exp(-tau)), color=col, label=lab)
    axs[0].axhline(S, color="k", ls=":", lw=0.8)
    axs[0].text(12, 1.05, r"$I\to S$", fontsize=9)
    axs[0].set_xlabel(r"$\tau_0$"); axs[0].set_ylabel(r"$I/S$")
    axs[0].set_title(r"Capa uniforme: $I=I_0e^{-\tau}+S(1-e^{-\tau})$", fontsize=9)
    axs[0].legend(fontsize=7.5)
    x = np.linspace(-6, 6, 600)
    kap = 0.05 + 3.0 * np.exp(-x ** 2)      # opacidad: continuo + línea
    for I0, col, lab in [(0, C[0], "sin fondo: emisión"), (2, C[1], r"$I_0>S$: absorción"), (0.5, C[2], r"$I_0<S$: emisión sobre el continuo")]:
        tau0 = 0.3 * kap
        axs[1].plot(x, I0 * np.exp(-tau0) + S * (1 - np.exp(-tau0)), color=col, label=lab)
    axs[1].set_xlabel(r"$\lambda-\lambda_0$ (unid. arb.)"); axs[1].set_ylabel(r"$I_\lambda/S$")
    axs[1].set_title("Misma opacidad de línea, distinto fondo (gas delgado)", fontsize=9)
    axs[1].legend(fontsize=7.5, loc="center right")
    fig.tight_layout()
    save(fig, "fig1_capa.pdf")



# ======================================================================
# TEMA 2: atmósfera gris, Eddington–Barbier, oscurecimiento al limbo
# ======================================================================
def fig2_Tgris():
    fig, ax = plt.subplots(figsize=(6.2, 3.2))
    tau = np.linspace(0, 4, 400)
    q = 0.7104 - 0.1331 * np.exp(-3.4488 * tau)   # ajuste estándar a la función de Hopf
    ax.plot(tau, (0.75 * (tau + 2 / 3)) ** 0.25, color=C[0], label=r"Eddington: $T^4=\frac{3}{4}T_{\rm ef}^4(\tau+\frac{2}{3})$")
    ax.plot(tau, (0.75 * (tau + q)) ** 0.25, color=C[1], ls="--", label=r"exacta (Hopf): $q(\tau)$ en vez de $2/3$")
    ax.plot(2 / 3, 1, "ko", ms=4); ax.annotate(r"$T(2/3)=T_{\rm ef}$", (2 / 3, 1), (1.1, 0.93), fontsize=8.5, arrowprops=dict(arrowstyle="->", lw=0.6))
    ax.plot(0, 2 ** -0.25, "ko", ms=4); ax.annotate(r"$T(0)=2^{-1/4}T_{\rm ef}=0.84\,T_{\rm ef}$", (0, 0.841), (0.4, 0.80), fontsize=8.5, arrowprops=dict(arrowstyle="->", lw=0.6))
    ax.set_xlabel(r"profundidad óptica $\tau$"); ax.set_ylabel(r"$T/T_{\rm ef}$")
    ax.legend(fontsize=8, loc="lower right")
    save(fig, "fig2_Tgris.pdf")


def fig2_limbo():
    fig, axs = plt.subplots(1, 2, figsize=(9.5, 3.2))
    tau = np.linspace(0, 4, 400)
    for m, col in [(1.0, C[0]), (0.5, C[2]), (0.3, C[1])]:
        axs[0].plot(tau, np.exp(-tau / m) / m, color=col, label=rf"$\mu={m}$, $\langle\tau\rangle=\mu$")
    axs[0].set_xlabel(r"$\tau$"); axs[0].set_ylabel(r"$C(\tau)=e^{-\tau/\mu}/\mu$")
    axs[0].set_title("Función de contribución: de dónde viene la luz", fontsize=9)
    axs[0].legend()
    mu = np.linspace(0, 1, 200)
    axs[1].plot(mu, 0.4 + 0.6 * mu, "k", lw=2, label=r"gris: $0.4+0.6\mu$")
    Teff = 5772
    T_of = lambda t: Teff * (0.75 * (t + 2 / 3)) ** 0.25
    for lam_um, col in [(0.4, C[3]), (0.55, C[2]), (0.8, C[1]), (2.0, C[4])]:
        lam = lam_um * 1e-6
        I = B_lam(lam, T_of(mu)); I1 = B_lam(lam, T_of(1.0))
        axs[1].plot(mu, I / I1, color=col, ls="--", label=rf"$B_\lambda(T(\tau=\mu))$, {lam_um} $\mu$m")
    axs[1].set_xlabel(r"$\mu=\cos\theta$ (1: centro, 0: limbo)"); axs[1].set_ylabel(r"$I(\mu)/I(1)$")
    axs[1].set_title("Oscurecimiento al limbo: más fuerte en el azul", fontsize=9)
    axs[1].legend(fontsize=7)
    fig.tight_layout()
    save(fig, "fig2_limbo.pdf")


def fig2_transito():
    fig, ax = plt.subplots(figsize=(6.2, 3.0))
    N = 500
    xg = np.linspace(-1, 1, N); X, Y = np.meshgrid(xg, xg)
    r2 = X ** 2 + Y ** 2; inside = r2 < 1
    mu = np.sqrt(np.clip(1 - r2, 0, 1))
    rp = 0.1
    xs = np.linspace(-1.2, 1.2, 160)
    for u, col in [(0.0, C[0]), (0.6, C[1]), (0.9, C[2])]:
        I = np.where(inside, 1 - u * (1 - mu), 0.0)
        tot = I.sum()
        fl = [1 - I[(X - x0) ** 2 + Y ** 2 < rp ** 2].sum() / tot for x0 in xs]
        ax.plot(xs, np.array(fl), color=col, label=f"$u={u}$")
    ax.set_xlabel(r"posición del planeta $x/R_\star$"); ax.set_ylabel("flujo relativo")
    ax.set_title(r"Tránsito con $R_p/R_\star=0.1$: el limbo redondea el fondo", fontsize=9)
    ax.legend(fontsize=8)
    save(fig, "fig2_transito.pdf")


# ======================================================================
# TEMA 3: opacidad
# ======================================================================
def fig3_rosseland():
    fig, axs = plt.subplots(1, 2, figsize=(9.5, 3.3))
    nu = np.linspace(0.05, 4, 500) * 1e15
    ax2 = axs[0]
    for T, col in [(6000, C[0]), (20000, C[1])]:
        x = h * nu / (k * T)
        w = x ** 4 * np.exp(x) / np.expm1(x) ** 2
        ax2.plot(nu / 1e15, w / w.max(), color=col, label=rf"$\partial B_\nu/\partial T$, {T} K")
    ax2.set_ylim(0, 1.1)
    ax2.set_xlabel(r"$\nu$ [$10^{15}$ Hz]"); ax2.set_ylabel("peso de Rosseland (normalizado)")
    ax2.set_title("El peso se desplaza a $\\nu$ alta, donde $\\kappa_\\nu$ es menor", fontsize=9)
    axr = ax2.twinx(); axr.semilogy(nu / 1e15, 1e3 * (nu / 1e15) ** -3, color="gray", ls=":")
    axr.set_ylabel(r"$\kappa_\nu\propto\nu^{-3}$", color="gray"); axr.grid(False)
    ax2.legend(fontsize=7.5, loc="center right")
    # opacidad media vs T (aproximaciones analíticas, cgs), rho = 1e-7 g/cm3
    rho, X, Z = 1e-7, 0.70, 0.02
    T = np.logspace(3.5, 7.5, 500)
    k_es = 0.2 * (1 + X) * np.ones_like(T)
    k_K = (4.3e25 * Z * (1 + X) + 3.7e22 * (1 - Z) * (1 + X)) * rho * T ** -3.5
    k_H = 2.5e-31 * (Z / 0.02) * rho ** 0.5 * T ** 9
    k_tot = k_es + 1 / (1 / k_H + 1 / k_K)
    axs[1].loglog(T, k_tot, "k", lw=2, label="total (ilustrativo)")
    axs[1].loglog(T, k_H, color=C[1], ls="--", label=r"H$^-$ $\propto\rho^{1/2}T^9$")
    axs[1].loglog(T, k_K, color=C[0], ls="--", label=r"Kramers $\propto\rho T^{-7/2}$")
    axs[1].loglog(T, k_es, color=C[2], ls="--", label=r"$\kappa_{es}=0.2(1+X)$ cm$^2$g$^{-1}$")
    axs[1].set_ylim(1e-2, 1e4)
    axs[1].set_xlabel(r"$T$ [K]"); axs[1].set_ylabel(r"$\kappa_R$ [cm$^2$ g$^{-1}$]")
    axs[1].set_title(r"Quién domina, según $T$ ($\rho=10^{-7}$ g cm$^{-3}$)", fontsize=9)
    axs[1].legend(fontsize=7)
    fig.tight_layout()
    save(fig, "fig3_rosseland.pdf")


def fig3_thomson():
    fig, ax = plt.subplots(figsize=(3.6, 3.0), subplot_kw={"projection": "polar"})
    th = np.linspace(0, 2 * np.pi, 400)
    ax.plot(th, np.sin(th) ** 2, color=C[0])
    ax.set_theta_zero_location("N")
    ax.set_yticklabels([])
    ax.set_title(r"Thomson: $dP/d\Omega\propto\sin^2\Theta$ ($\Theta$ desde $\mathbf{E}$)", fontsize=8.5)
    save(fig, "fig3_thomson.pdf")


# ======================================================================
# TEMA 4: átomo de hidrógeno, Einstein, Saha–Boltzmann
# ======================================================================
def fig4_niveles():
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    E = lambda n: -13.6 / n ** 2
    for n in range(1, 9):
        ax.hlines(E(n), 0, 10, color="k", lw=0.8)
        if n <= 5:
            ax.text(10.2, E(n), f"$n={n}$", va="center", fontsize=8)
    ax.hlines(0, 0, 10, color="k", ls="--", lw=0.8); ax.text(10.2, 0.3, r"$n=\infty$", fontsize=8)
    for n1, x0, col, lab in [(1, 1, C[3], "Lyman (UV)"), (2, 4.5, C[0], "Balmer (visible)"), (3, 7.5, C[1], "Paschen (IR)")]:
        for j, n2 in enumerate(range(n1 + 1, n1 + 5)):
            ax.annotate("", xy=(x0 + 0.35 * j, E(n1)), xytext=(x0 + 0.35 * j, E(n2)), arrowprops=dict(arrowstyle="->", color=col, lw=1))
        ax.text(x0, E(n1) - 0.7, lab, color=col, fontsize=8)
    ax.set_xlim(0, 11.5); ax.set_ylim(-15, 1)
    ax.set_xticks([]); ax.set_ylabel("energía [eV]")
    ax.set_title(r"$E_n=-13.6/n^2$ eV: los niveles se apiñan en el último eV", fontsize=9)
    save(fig, "fig4_niveles.pdf")


def saha_ratio(T, Pe, Eion=13.6, U=0.5):
    return 10 ** (-5040 * Eion / T + 2.5 * np.log10(T) - np.log10(Pe) - 0.176 + np.log10(U))


def fig4_saha_boltzmann():
    fig, axs = plt.subplots(1, 2, figsize=(9.5, 3.3))
    T = np.linspace(4000, 20000, 800)
    for Pe, col in zip([10, 100, 1000], C):
        x = saha_ratio(T, Pe)
        axs[0].plot(T, x / (1 + x), color=col, label=rf"$P_e={Pe}$ dyn cm$^{{-2}}$")
        prod = 1 / (1 + x) * 4 * np.exp(-10.2 / (kev * T))
        axs[1].plot(T, prod * 1e5, color=col, label=rf"$P_e={Pe}$")
        i = np.argmax(prod); axs[1].plot(T[i], prod[i] * 1e5, "o", color=col, ms=4)
    axs[0].set_xlabel(r"$T$ [K]"); axs[0].set_ylabel(r"$N_{II}/(N_I+N_{II})$")
    axs[0].set_title("Saha: H se ioniza en $\\sim2000$ K; más denso = más tarde", fontsize=9)
    axs[0].legend(fontsize=7.5)
    axs[1].set_xlabel(r"$T$ [K]"); axs[1].set_ylabel(r"$n_2/N_H$ [$10^{-5}$]")
    axs[1].set_title("Neutro y en $n=2$: máximo en 8510, 9520, 10790 K", fontsize=9)
    axs[1].legend(fontsize=7.5)
    fig.tight_layout()
    save(fig, "fig4_saha_boltzmann.pdf")


def fig4_planck_wien():
    fig, ax = plt.subplots(figsize=(6.0, 3.0))
    lam = np.logspace(-0.6, 2.5, 500) * 1e-6
    T = 5772
    x = h * c / (lam * k * T)
    ax.plot(lam * 1e6, 1 / (-np.expm1(-x)), color=C[0])
    ax.set_xscale("log"); ax.set_yscale("log")
    for l0 in [0.5, 10, 100]:
        xx = h * c / (l0 * 1e-6 * k * T); v = 1 / (-np.expm1(-xx))
        ax.plot(l0, v, "ko", ms=3); ax.text(l0 * 1.15, v, f"{v:.3g}", fontsize=8, va="center")
    ax.set_xlabel(r"$\lambda$ [$\mu$m]"); ax.set_ylabel(r"$B^{\rm Planck}/B^{\rm Wien}=1/(1-e^{-h\nu/kT})$")
    ax.set_title("Lo que aporta la emisión estimulada ($T=5772$ K)", fontsize=9)
    save(fig, "fig4_planck_wien.pdf")


# ======================================================================
# TEMA 5: perfiles de línea, curva de crecimiento, clasificación
# ======================================================================
def H_voigt(a, u):
    return wofz(u + 1j * a).real


def fig5_voigt():
    fig, axs = plt.subplots(1, 2, figsize=(9.5, 3.2))
    u = np.linspace(-8, 8, 2000)
    a = 0.15
    G = np.exp(-u ** 2) / np.sqrt(np.pi)
    L = a / np.pi / (u ** 2 + a ** 2)
    V = H_voigt(a, u) / np.sqrt(np.pi)
    axs[0].plot(u, G, color=C[2], label="gaussiana (Doppler)")
    axs[0].plot(u, V, color=C[0], label=rf"Voigt, $a={a}$")
    axs[0].set_xlim(-4, 4); axs[0].set_xlabel(r"$u=(\nu-\nu_0)/\Delta\nu_D$"); axs[0].set_ylabel(r"$\phi$ (área unidad)")
    axs[0].set_title("Escala lineal: el núcleo es gaussiano", fontsize=9); axs[0].legend()
    axs[1].semilogy(u, G, color=C[2], label="gaussiana")
    axs[1].semilogy(u, L, color=C[1], ls="--", label="lorentziana")
    axs[1].semilogy(u, V, color=C[0], label="Voigt")
    axs[1].set_ylim(1e-8, 3); axs[1].set_xlabel(r"$u$")
    axs[1].set_title(r"Escala log: alas lorentzianas $\propto a/(\sqrt{\pi} u^2)$", fontsize=9); axs[1].legend()
    fig.tight_layout()
    save(fig, "fig5_voigt.pdf")


def fig5_cog():
    fig, axs = plt.subplots(1, 2, figsize=(9.5, 3.3))
    u = np.linspace(-3000, 3000, 600001)
    du = u[1] - u[0]
    a = 0.01
    Hv = H_voigt(a, u)
    lt = np.linspace(-2, 5, 120)
    W = [np.sum(-np.expm1(-10 ** t * Hv)) * du for t in lt]
    axs[0].plot(lt, np.log10(W), color="k", lw=2)
    axs[0].plot(lt, np.log10(np.sqrt(np.pi) * 10 ** lt), color=C[0], ls="--", label=r"lineal $W=\sqrt{\pi}\,\Delta\lambda_D\tau_0$")
    axs[0].plot(lt, np.log10(2 * np.sqrt(np.sqrt(np.pi) * a * 10 ** lt)), color=C[1], ls="--", label=r"amortiguamiento $\propto\sqrt{a\tau_0}$")
    ls_ = lt[lt > 0.5]
    axs[0].plot(ls_, np.log10(2 * np.sqrt(np.log(10 ** ls_))), color=C[2], ls="--", label=r"saturada $\approx2\sqrt{\ln\tau_0}$")
    axs[0].set_ylim(-1.8, 2.3)
    axs[0].set_xlabel(r"$\log_{10}\tau_0$ ($=\log N$ + cte)"); axs[0].set_ylabel(r"$\log_{10}(W_\lambda/\Delta\lambda_D)$")
    axs[0].set_title(rf"Curva de crecimiento ($a={a}$)", fontsize=9); axs[0].legend(fontsize=7)
    uu = np.linspace(-10, 10, 2000)
    for t0, col in [(0.3, C[0]), (30, C[2]), (3000, C[1])]:
        axs[1].plot(uu, np.exp(-t0 * H_voigt(a, uu)), color=col, label=rf"$\tau_0={t0}$")
    axs[1].set_xlabel(r"$\Delta\lambda/\Delta\lambda_D$"); axs[1].set_ylabel(r"$F_\lambda/F_c$")
    axs[1].set_title("Débil, saturada, con alas de amortiguamiento", fontsize=9); axs[1].legend(fontsize=7.5)
    fig.tight_layout()
    save(fig, "fig5_cog.pdf")


def fig5_rotacion():
    fig, axs = plt.subplots(1, 2, figsize=(9.5, 3.2))
    x = np.linspace(-1.2, 1.2, 1201)
    for u, col, ls in [(0.0, C[0], "--"), (0.6, C[1], "-")]:
        G = np.where(np.abs(x) < 1, (2 * (1 - u) * np.sqrt(np.clip(1 - x ** 2, 0, 1)) + np.pi * u / 2 * (1 - x ** 2)) / (np.pi * (1 - u / 3)), 0)
        axs[0].plot(x, G, color=col, ls=ls, label=f"$u={u}$")
    axs[0].set_xlabel(r"$\Delta\lambda/\Delta\lambda_L$"); axs[0].set_ylabel(r"$G(\Delta\lambda)\,\Delta\lambda_L$")
    axs[0].set_title(r"Núcleo rotacional: nulo fuera de $\pm\Delta\lambda_L$", fontsize=9); axs[0].legend()
    # línea intrínseca (Voigt) difuminada por rotación: misma W
    lam = np.linspace(-6, 6, 6001); dl = lam[1] - lam[0]
    dlD = 0.05
    prof = 1 - np.exp(-2 * H_voigt(0.02, lam / dlD))
    W0 = np.sum(prof) * dl
    axs[1].plot(lam, 1 - prof, color="k", label=r"intrínseca ($v\sin i=0$)")
    for vs, col in [(25, C[0]), (100, C[2]), (250, C[1])]:
        dL = 5000 * vs / 2.998e5
        xx = lam / dL
        u = 0.6
        G = np.where(np.abs(xx) < 1, (2 * (1 - u) * np.sqrt(np.clip(1 - xx ** 2, 0, 1)) + np.pi * u / 2 * (1 - xx ** 2)) / (np.pi * dL * (1 - u / 3)), 0)
        G /= np.sum(G) * dl
        conv = np.convolve(prof, G, mode="same") * dl
        axs[1].plot(lam, 1 - conv, color=col, label=rf"$v\sin i={vs}$ km/s")
    axs[1].set_xlabel(r"$\lambda-\lambda_0$ [Å] a 5000 Å"); axs[1].set_ylabel(r"$F_\lambda/F_c$")
    axs[1].set_title(rf"La rotación conserva el área: $W_\lambda={W0*1e3:.0f}$ mÅ en todas", fontsize=9)
    axs[1].legend(fontsize=7)
    fig.tight_layout()
    save(fig, "fig5_rotacion.pdf")


if __name__ == "__main__":
    fig1_planck(); fig1_capa()
    fig2_Tgris(); fig2_limbo(); fig2_transito()
    fig3_rosseland(); fig3_thomson()
    fig4_niveles(); fig4_saha_boltzmann(); fig4_planck_wien()
    fig5_voigt(); fig5_cog(); fig5_rotacion()

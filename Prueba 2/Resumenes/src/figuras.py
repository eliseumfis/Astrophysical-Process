"""Genera todas las figuras de los resúmenes (Cap. 2, 3 y 4 de Rybicki & Lightman)."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, FancyArrowPatch, Circle
from scipy.special import kv

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fig")
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "font.size": 10, "axes.labelsize": 10, "legend.fontsize": 8.5,
    "mathtext.fontset": "cm", "font.family": "serif",
    "axes.grid": True, "grid.alpha": 0.3, "savefig.bbox": "tight",
    "figure.dpi": 150,
})
C = ["#1f4e9c", "#c0392b", "#1e8449", "#8e44ad", "#d68910"]


def save(fig, name):
    fig.savefig(os.path.join(OUT, name))
    plt.close(fig)
    print("ok", name)


# ======================================================================
# CAPÍTULO 2
# ======================================================================
def fig2_onda_plana():
    fig = plt.figure(figsize=(6.4, 3.2))
    ax = fig.add_subplot(projection="3d")
    z = np.linspace(0, 4 * np.pi, 400)
    E = np.cos(z)
    ax.plot(z, E, 0 * z, color=C[0], lw=1.8, label=r"$\mathbf{E}$ (eje $x$)")
    ax.plot(z, 0 * z, E, color=C[1], lw=1.8, label=r"$\mathbf{B}$ (eje $y$)")
    for zi in z[::20]:
        ax.plot([zi, zi], [0, np.cos(zi)], [0, 0], color=C[0], lw=0.6, alpha=0.6)
        ax.plot([zi, zi], [0, 0], [0, np.cos(zi)], color=C[1], lw=0.6, alpha=0.6)
    ax.plot([0, 4.6 * np.pi], [0, 0], [0, 0], "k", lw=1)
    ax.text(4.7 * np.pi, 0, 0, r"$\mathbf{k}$", fontsize=12)
    ax.set_xlabel(r"$z$ (dirección de propagación)")
    ax.set_ylabel(r"$x$")
    ax.set_zlabel(r"$y$")
    ax.set_xticks([]); ax.set_yticks([]); ax.set_zticks([])
    ax.view_init(elev=18, azim=-60)
    ax.legend(loc="upper left")
    ax.set_title(r"Onda plana: $\mathbf{E}\perp\mathbf{B}\perp\mathbf{k}$,  $|\mathbf{E}|=|\mathbf{B}|$")
    save(fig, "fig2_onda_plana.pdf")


def fig2_polarizacion():
    """Elipses de polarización para distintos (beta, chi) y sus parámetros de Stokes."""
    casos = [
        (0, 0, "lineal $\\chi=0$"), (0, np.pi / 4, "lineal $\\chi=45^\\circ$"),
        (0, np.pi / 2, "lineal $\\chi=90^\\circ$"), (np.pi / 8, np.pi / 6, "elíptica"),
        (np.pi / 4, 0, "circular derecha"), (-np.pi / 4, 0, "circular izquierda"),
    ]
    fig, axs = plt.subplots(1, 6, figsize=(10, 2.4))
    t = np.linspace(0, 2 * np.pi, 300)
    for ax, (b, chi, nom) in zip(axs, casos):
        # componentes en ejes principales: E1 = cos(b) cos wt, E2 = -sin(b) sin wt  (R&L 2.4)
        e1 = np.cos(b) * np.cos(t)
        e2 = -np.sin(b) * np.sin(t)
        x = e1 * np.cos(chi) - e2 * np.sin(chi)
        y = e1 * np.sin(chi) + e2 * np.cos(chi)
        ax.plot(x, y, color=C[0], lw=1.6)
        i = 40
        ax.annotate("", xy=(x[i + 4], y[i + 4]), xytext=(x[i], y[i]),
                    arrowprops=dict(arrowstyle="-|>", color=C[1], lw=1.2))
        Q = np.cos(2 * b) * np.cos(2 * chi)
        U = np.cos(2 * b) * np.sin(2 * chi)
        V = np.sin(2 * b)
        ax.set_title(nom, fontsize=8.5)
        ax.text(0, -1.45, f"Q={Q:+.2f}\nU={U:+.2f}\nV={V:+.2f}", ha="center", va="top", fontsize=8)
        ax.set_xlim(-1.2, 1.2); ax.set_ylim(-1.2, 1.2)
        ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        ax.axhline(0, color="gray", lw=0.5); ax.axvline(0, color="gray", lw=0.5)
    fig.suptitle(r"Estados de polarización ($I=1$). Onda hacia el lector; $Q=\cos2\beta\cos2\chi$, $U=\cos2\beta\sin2\chi$, $V=\sin2\beta$",
                 fontsize=9, y=1.04)
    save(fig, "fig2_polarizacion.pdf")


def fig2_poincare():
    fig = plt.figure(figsize=(4.2, 4.0))
    ax = fig.add_subplot(projection="3d")
    u, v = np.mgrid[0:2 * np.pi:40j, 0:np.pi:20j]
    ax.plot_wireframe(np.cos(u) * np.sin(v), np.sin(u) * np.sin(v), np.cos(v), color="gray", lw=0.3, alpha=0.5)
    for d, lab in [((1.3, 0, 0), "$Q$"), ((0, 1.3, 0), "$U$"), ((0, 0, 1.3), "$V$")]:
        ax.plot([0, d[0]], [0, d[1]], [0, d[2]], "k", lw=1)
        ax.text(*[1.08 * c for c in d], lab, fontsize=12)
    b, chi = np.pi / 8, np.pi / 6
    P = np.array([np.cos(2 * b) * np.cos(2 * chi), np.cos(2 * b) * np.sin(2 * chi), np.sin(2 * b)])
    ax.plot([0, P[0]], [0, P[1]], [0, P[2]], color=C[1], lw=2)
    ax.scatter(*P, color=C[1], s=25)
    ph = np.linspace(0, 2 * chi, 40)
    ax.plot(0.45 * np.cos(ph), 0.45 * np.sin(ph), 0 * ph, color=C[0])
    ax.text(0.5, 0.25, 0, r"$2\chi$", color=C[0])
    th = np.linspace(0, 2 * b, 30)
    ax.plot(0.7 * np.cos(th) * np.cos(2 * chi), 0.7 * np.cos(th) * np.sin(2 * chi), 0.7 * np.sin(th), color=C[2])
    ax.text(0.45, 0.65, 0.3, r"$2\beta$", color=C[2])
    ax.text(0, 0, 1.08, "  circular", fontsize=8); ax.text(1.0, 0, -0.2, "lineal", fontsize=8)
    ax.set_box_aspect((1, 1, 1)); ax.set_axis_off()
    ax.set_title("Esfera de Poincaré (onda 100% polarizada)", fontsize=9)
    save(fig, "fig2_poincare.pdf")


def fig2_espectro_pulso():
    tau, w0 = 8.0, 2 * np.pi
    t = np.linspace(-1, 40, 3000)
    E = np.where(t > 0, np.exp(-t / (2 * tau)) * np.cos(w0 * t), 0)
    w = np.linspace(0.01, 2 * w0, 2000)
    G = 1 / (2 * tau)
    spec = 1 / ((w - w0) ** 2 + G ** 2)
    fig, axs = plt.subplots(1, 2, figsize=(9, 2.8))
    axs[0].plot(t, E, color=C[0], lw=0.8)
    axs[0].plot(t, np.where(t > 0, np.exp(-t / (2 * tau)), 0), "--", color=C[1], lw=1, label=r"envolvente $e^{-t/2\tau}$")
    axs[0].set_xlabel(r"$t$"); axs[0].set_ylabel(r"$E(t)$"); axs[0].legend()
    axs[0].set_title("Pulso: oscilador amortiguado")
    axs[1].plot(w / w0, spec / spec.max(), color=C[0])
    axs[1].axvspan((w0 - G) / w0, (w0 + G) / w0, color=C[1], alpha=0.15, label=r"ancho FWHM $=1/\tau$")
    axs[1].set_xlabel(r"$\omega/\omega_0$"); axs[1].set_ylabel(r"$|\hat E(\omega)|^2$ (norm.)")
    axs[1].set_title("Espectro: perfil de Lorentz"); axs[1].legend()
    fig.tight_layout()
    save(fig, "fig2_espectro_pulso.pdf")


def fig2_conductor():
    z = np.linspace(0, 6, 1000)
    fig, ax = plt.subplots(figsize=(6.0, 2.6))
    for s, c, lab in [(0.0, C[0], r"$\sigma=0$ (vacío)"), (0.15, C[2], r"$\sigma$ pequeño"), (0.6, C[1], r"$\sigma$ grande")]:
        ax.plot(z, np.exp(-s * z) * np.cos(2 * np.pi * z), color=c, lw=1.2, label=lab)
        if s > 0:
            ax.plot(z, np.exp(-s * z), "--", color=c, lw=0.8)
    ax.set_xlabel(r"$z/\lambda$"); ax.set_ylabel(r"$E(z)$ a $t$ fijo")
    ax.set_title(r"Propagación en un medio conductor: $k=(\omega/c)\,m$ complejo $\Rightarrow$ atenuación $e^{-\mathrm{Im}(k)z}$")
    ax.legend(loc="upper right")
    save(fig, "fig2_conductor.pdf")


# ======================================================================
# CAPÍTULO 3
# ======================================================================
def fig3_retardo():
    fig, ax = plt.subplots(figsize=(6.0, 3.4))
    s = np.linspace(-3, 3, 200)
    xs, ys = s, 0.25 * s ** 2 - 1.5
    ax.plot(xs, ys, color="k", lw=1.5)
    ax.text(2.5, 0.2, "trayectoria $\\mathbf{r}_0(t)$", fontsize=9)
    ret = (-1.5, 0.25 * 2.25 - 1.5)
    pres = (1.0, 0.25 - 1.5)
    obs = (2.0, 2.3)
    ax.plot(*ret, "o", color=C[1]); ax.plot(*pres, "o", color=C[0]); ax.plot(*obs, "s", color="k")
    ax.annotate("", xy=obs, xytext=ret, arrowprops=dict(arrowstyle="-|>", color=C[1], lw=1.4))
    ax.annotate("", xy=obs, xytext=pres, arrowprops=dict(arrowstyle="-|>", color=C[0], lw=1, ls="--"))
    ax.text(ret[0] - 1.7, ret[1] - 0.1, "posición retardada\n$\\mathbf{r}_0(t_{\\rm ret})$", color=C[1], fontsize=9)
    ax.text(pres[0] + 0.1, pres[1] - 0.6, "posición actual $\\mathbf{r}_0(t)$", color=C[0], fontsize=9)
    ax.text(obs[0] + 0.1, obs[1], "observador $\\mathbf{r}$, tiempo $t$", fontsize=9)
    ax.text(-0.6, 1.0, "$R=c\\,(t-t_{\\rm ret})$\n$\\mathbf{n}=\\mathbf{R}/R$", color=C[1], fontsize=9)
    ax.set_aspect("equal"); ax.axis("off")
    ax.set_title("Potenciales de Liénard–Wiechert: la información viaja a velocidad $c$", fontsize=9.5)
    save(fig, "fig3_retardo.pdf")


def fig3_campo_velocidad():
    """|E| del campo de velocidad vs ángulo medido desde la posición ACTUAL."""
    th = np.linspace(0, 2 * np.pi, 600)
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.6), subplot_kw=dict(projection="polar"))
    for b, c in zip([0, 0.5, 0.8, 0.9], C):
        E = (1 - b ** 2) / (1 - b ** 2 * np.sin(th) ** 2) ** 1.5
        axs[0].plot(th, E, color=c, label=f"$\\beta={b}$")
        axs[1].plot(th, np.log10(E) + 2, color=c)
    axs[0].set_title(r"$E\,R^2/q$ vs $\theta$ (rel. a $\mathbf{v}$)", fontsize=9)
    axs[1].set_title(r"$\log_{10}(E R^2/q)+2$", fontsize=9)
    axs[0].set_rmax(3); axs[0].legend(loc="lower left", bbox_to_anchor=(-0.25, -0.15))
    for ax in axs:
        ax.set_theta_zero_location("E")
        ax.annotate("", xy=(0, 2.9 if ax is axs[0] else 3.5), xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color="k"))
    axs[1].set_rlim(0, 3.6)
    fig.suptitle(r"Campo de una carga en movimiento uniforme: $E\propto(1-\beta^2)/[R^2(1-\beta^2\sin^2\theta)^{3/2}]$ — se comprime al plano $\perp\mathbf{v}$", fontsize=9)
    save(fig, "fig3_campo_velocidad.pdf")


def fig3_dipolo():
    th = np.linspace(0, 2 * np.pi, 500)
    fig = plt.figure(figsize=(8.5, 3.4))
    ax = fig.add_subplot(1, 2, 1, projection="polar")
    ax.plot(th, np.sin(th) ** 2, color=C[0], lw=2)
    ax.set_theta_zero_location("N")
    ax.set_title(r"$dP/d\Omega\propto\sin^2\Theta$  ($\mathbf{d}$ vertical)", fontsize=9)
    ax.annotate("", xy=(0, 0.5), xytext=(np.pi, 0.5), arrowprops=dict(arrowstyle="<|-|>", color=C[1], lw=2))
    ax.set_rticks([0.5, 1])
    ax3 = fig.add_subplot(1, 2, 2, projection="3d")
    u, v = np.mgrid[0:2 * np.pi:60j, 0:np.pi:40j]
    r = np.sin(v) ** 2
    ax3.plot_surface(r * np.cos(u) * np.sin(v), r * np.sin(u) * np.sin(v), r * np.cos(v),
                     cmap="viridis", alpha=0.85, linewidth=0, facecolors=plt.cm.viridis(r))
    ax3.plot([0, 0], [0, 0], [-1.2, 1.2], color=C[1], lw=2)
    ax3.text(0, 0, 1.3, r"$\mathbf{d}$", color=C[1])
    ax3.set_box_aspect((1, 1, 0.8)); ax3.set_axis_off()
    ax3.set_title("Patrón 3D: \"rosquilla\"; nada a lo largo de $\\mathbf{d}$", fontsize=9)
    save(fig, "fig3_dipolo.pdf")


def fig3_thomson():
    th = np.linspace(0, np.pi, 400)
    mu = np.cos(th)
    fig, axs = plt.subplots(1, 3, figsize=(10, 2.9))
    axs[0].plot(np.degrees(th), (1 + mu ** 2) / 2, color=C[0], lw=2, label="no polarizada")
    axs[0].plot(np.degrees(th), np.ones_like(th), "--", color=C[2], label=r"$\perp$ plano de dispersión")
    axs[0].plot(np.degrees(th), mu ** 2, "--", color=C[1], label=r"$\parallel$ plano de dispersión")
    axs[0].set_xlabel(r"ángulo de dispersión $\theta$ [°]"); axs[0].set_ylabel(r"$(d\sigma/d\Omega)/r_0^2$")
    axs[0].legend(); axs[0].set_xticks([0, 45, 90, 135, 180])
    axs[1].plot(np.degrees(th), (1 - mu ** 2) / (1 + mu ** 2), color=C[3], lw=2)
    axs[1].set_xlabel(r"$\theta$ [°]"); axs[1].set_ylabel(r"$\Pi=(1-\cos^2\theta)/(1+\cos^2\theta)$")
    axs[1].set_title("Grado de polarización"); axs[1].set_xticks([0, 45, 90, 135, 180])
    ax = fig.add_subplot(1, 3, 3, projection="polar"); axs[2].remove()
    t2 = np.linspace(0, 2 * np.pi, 400)
    ax.plot(t2, (1 + np.cos(t2) ** 2) / 2, color=C[0], lw=2)
    ax.set_theta_zero_location("E")
    ax.annotate("", xy=(np.pi, 0.0), xytext=(np.pi, 1.4), arrowprops=dict(arrowstyle="-|>", color=C[1], lw=1.5))
    ax.text(np.pi * 0.93, 1.45, "incidente", color=C[1], fontsize=8)
    ax.set_title("Patrón (no polarizada)", fontsize=9); ax.set_rticks([0.5, 1])
    fig.tight_layout()
    save(fig, "fig3_thomson.pdf")


def fig3_dos_dipolos():
    th = np.linspace(0, 2 * np.pi, 1000)
    fig, axs = plt.subplots(1, 3, figsize=(9.5, 3.3), subplot_kw=dict(projection="polar"))
    for ax, L in zip(axs, [0.05, 0.5, 1.0]):
        d = 2 * np.pi * L * np.sin(th)
        P = np.sin(th) ** 2 * (1 + 2 * np.cos(d) + 1) / 4
        ax.plot(th, P, color=C[0], lw=1.8)
        ax.plot(th, np.sin(th) ** 2, ":", color="gray", lw=1)
        ax.set_theta_zero_location("N"); ax.set_rticks([])
        ax.set_title(f"$L={L}\\lambda$", fontsize=9)
    fig.suptitle(r"Prob. 3.3: dos dipolos verticales en fase ($d_1=d_2$); $\theta$ desde la vertical. Punteado: un dipolo.", fontsize=9)
    save(fig, "fig3_dos_dipolos.pdf")


def fig3_pulsar():
    M, R, B, c = 2e33, 1e6, 1e12, 3e10
    w = np.logspace(1, 4.5, 200)
    P = B ** 2 * R ** 6 * w ** 4 / (6 * c ** 3)
    tau = 6 * M * c ** 3 / (5 * B ** 2 * R ** 4 * w ** 2)
    fig, ax = plt.subplots(figsize=(6.0, 3.0))
    ax.loglog(w, P, color=C[0], lw=2, label=r"$P$ [erg s$^{-1}$]")
    ax2 = ax.twinx()
    ax2.loglog(w, tau / 3.156e7, color=C[1], lw=2, label=r"$\tau$ [años]")
    for wi in [1e2, 1e3, 1e4]:
        ax.axvline(wi, color="gray", ls=":", lw=0.8)
    ax.set_xlabel(r"$\omega$ [s$^{-1}$]"); ax.set_ylabel(r"$P$ [erg s$^{-1}$]", color=C[0])
    ax2.set_ylabel(r"$\tau=E_{\rm rot}/P$ [años]", color=C[1]); ax2.grid(False)
    ax.set_title(r"Prob. 3.1: pulsar como dipolo magnético rotante ($B_p=10^{12}$ G, $\alpha=90^\circ$)", fontsize=9)
    save(fig, "fig3_pulsar.pdf")


def fig3_circular():
    th = np.linspace(0, np.pi, 300)
    fig = plt.figure(figsize=(8.8, 3.0))
    ax = fig.add_subplot(1, 2, 1, projection="polar")
    t2 = np.linspace(0, 2 * np.pi, 400)
    ax.plot(t2, 1 + np.cos(t2) ** 2, color=C[0], lw=2, label=r"carga en círculo $\propto1+\cos^2\theta$")
    ax.plot(t2, np.sin(t2) ** 2, "--", color=C[1], lw=1.2, label=r"dipolo lineal $\propto\sin^2\theta$")
    ax.set_theta_zero_location("N"); ax.set_rticks([1, 2])
    ax.legend(loc="lower left", bbox_to_anchor=(-0.5, -0.25))
    ax.set_title(r"$\theta$ desde el eje del círculo", fontsize=9)
    ax2 = fig.add_subplot(1, 2, 2)
    tt = np.linspace(0, 2 * np.pi, 200)
    for i, thd in enumerate([0, 30, 60, 90]):
        r = np.cos(np.radians(thd))
        ax2.plot(3 * i + np.cos(tt), r * np.sin(tt), color=C[i], lw=1.8)
        ax2.text(3 * i, -1.5, f"$\\theta={thd}^\\circ$", ha="center", fontsize=9)
    ax2.set_aspect("equal"); ax2.set_xticks([]); ax2.set_yticks([]); ax2.set_ylim(-1.8, 1.3)
    ax2.set_title(r"Polarización vista a ángulo $\theta$: elipse de ejes $1:\cos\theta$", fontsize=9)
    save(fig, "fig3_circular.pdf")


# ======================================================================
# CAPÍTULO 4
# ======================================================================
def fig4_minkowski():
    fig, ax = plt.subplots(figsize=(4.4, 4.2))
    b = 0.5
    L = 3
    ax.plot([-L, L], [0, 0], "k", lw=1); ax.plot([0, 0], [-L, L], "k", lw=1)
    ax.plot([-L, L], [-L, L], color="orange", lw=1); ax.plot([-L, L], [L, -L], color="orange", lw=1)
    ax.fill_between([-L, 0, L], [L, 0, L], [L, L, L], color="orange", alpha=0.08)
    ax.fill_between([-L, 0, L], [-L, 0, -L], [-L, -L, -L], color="orange", alpha=0.08)
    ax.plot([-L * b, L * b], [-L, L], color=C[0], lw=1.5)
    ax.plot([-L, L], [-L * b, L * b], color=C[0], lw=1.5)
    ax.text(L * b + 0.05, L - 0.2, "$ct'$", color=C[0]); ax.text(L - 0.25, L * b + 0.1, "$x'$", color=C[0])
    ax.text(0.1, L - 0.2, "$ct$"); ax.text(L - 0.2, -0.3, "$x$")
    ax.text(-2.4, 2.6, "futuro", fontsize=8, color="darkorange"); ax.text(-2.4, -2.8, "pasado", fontsize=8, color="darkorange")
    ax.text(2.0, 1.0, "cono de luz\n$x=\\pm ct$", fontsize=8, color="darkorange")
    # hiperbola invariante s^2 = c^2t^2-x^2 = 1
    x = np.linspace(-2.8, 2.8, 200)
    ax.plot(x, np.sqrt(1 + x ** 2), ":", color=C[1]); ax.text(-2.9, 2.0, "$s^2$=cte", color=C[1], fontsize=8)
    ax.set_xlim(-L, L); ax.set_ylim(-L, L); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(r"Diagrama de Minkowski: ejes de $K'$ ($\beta=0.5$)", fontsize=9)
    save(fig, "fig4_minkowski.pdf")


def fig4_aberracion_doppler():
    thp = np.linspace(0, np.pi, 400)
    fig, axs = plt.subplots(1, 2, figsize=(9.5, 3.2))
    for b, c in zip([0, 0.5, 0.9, 0.99], C):
        th = np.arccos((np.cos(thp) + b) / (1 + b * np.cos(thp)))
        axs[0].plot(np.degrees(thp), np.degrees(th), color=c, label=f"$\\beta={b}$")
        g = 1 / np.sqrt(1 - b ** 2)
        thl = np.linspace(0, np.pi, 400)
        D = 1 / (g * (1 - b * np.cos(thl)))
        axs[1].semilogy(np.degrees(thl), D, color=c, label=f"$\\beta={b}$")
    axs[0].plot([0, 180], [90, 90], ":", color="gray")
    axs[0].set_xlabel(r"$\theta'$ (sistema en reposo de la fuente) [°]"); axs[0].set_ylabel(r"$\theta$ (laboratorio) [°]")
    axs[0].set_title(r"Aberración: $\cos\theta=\frac{\cos\theta'+\beta}{1+\beta\cos\theta'}$", fontsize=9)
    axs[0].legend(); axs[0].set_xticks(range(0, 181, 30)); axs[0].set_yticks(range(0, 181, 30))
    axs[1].set_xlabel(r"$\theta$ (laboratorio) [°]"); axs[1].set_ylabel(r"$\mathcal{D}=\omega/\omega'$")
    axs[1].set_title(r"Doppler: $\mathcal{D}=[\gamma(1-\beta\cos\theta)]^{-1}$", fontsize=9)
    axs[1].legend(); axs[1].set_xticks(range(0, 181, 30))
    fig.tight_layout()
    save(fig, "fig4_aberracion_doppler.pdf")


def fig4_beaming():
    th = np.linspace(0, 2 * np.pi, 2000)
    mu = np.cos(th)
    fig, axs = plt.subplots(1, 2, figsize=(9.5, 3.8), subplot_kw=dict(projection="polar"))
    for b, c in zip([0, 0.4, 0.7, 0.9], C):
        g2 = 1 / (1 - b ** 2)
        Ppar = np.sin(th) ** 2 / (1 - b * mu) ** 6
        Pper = (1 - np.sin(th) ** 2 / (g2 * (1 - b * mu) ** 2)) / (1 - b * mu) ** 4  # plano (v,a): phi=0
        axs[0].plot(th, Ppar / Ppar.max(), color=c, label=f"$\\beta={b}$")
        axs[1].plot(th, Pper / Pper.max(), color=c, label=f"$\\beta={b}$")
    axs[0].set_title(r"$\mathbf{a}\parallel\mathbf{v}$: $\propto\sin^2\theta/(1-\beta\cos\theta)^6$", fontsize=9)
    axs[1].set_title(r"$\mathbf{a}\perp\mathbf{v}$ (plano $\mathbf{v}$–$\mathbf{a}$, $\phi=0$)", fontsize=9)
    for ax in axs:
        ax.set_theta_zero_location("E"); ax.set_rticks([])
        ax.annotate("", xy=(0, 1.15), xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color="k"))
        ax.text(0.05, 1.2, r"$\mathbf{v}$")
    axs[1].legend(loc="lower left", bbox_to_anchor=(0.9, -0.1))
    fig.suptitle(r"Patrones de emisión normalizados: el haz se concentra en un cono $\theta\sim1/\gamma$", fontsize=9.5)
    save(fig, "fig4_beaming.pdf")


def fig4_campo_uniforme():
    fig, axs = plt.subplots(1, 3, figsize=(10.5, 3.0))
    t = np.linspace(-4, 4, 2000)
    for g, c in zip([1.5, 3, 10], C):
        bt = np.sqrt(1 - 1 / g ** 2)
        Ez = g / (1 + (g * bt * t) ** 2) ** 1.5      # b = c = q = 1
        Ex = -g * bt * t / (1 + (g * bt * t) ** 2) ** 1.5
        axs[0].plot(t, Ez / g, color=c, label=f"$\\gamma={g}$")
        axs[1].plot(t, Ex / g, color=c, label=f"$\\gamma={g}$")
    axs[0].set_xlim(-2, 2); axs[1].set_xlim(-2, 2)
    axs[0].set_xlabel(r"$t\,c/b$"); axs[0].set_ylabel(r"$E_z\,b^2/(\gamma q)$"); axs[0].set_title(r"Componente transversal $E_z$ ($B_y=\beta E_z$)", fontsize=9)
    axs[1].set_xlabel(r"$t\,c/b$"); axs[1].set_ylabel(r"$E_x\,b^2/(\gamma q)$"); axs[1].set_title(r"Componente longitudinal $E_x$", fontsize=9)
    axs[0].legend()
    x = np.logspace(-2.5, 1, 300)
    axs[2].loglog(x, (x * kv(1, x)) ** 2, color=C[0], lw=2)
    axs[2].axvline(1, color="gray", ls=":")
    axs[2].set_xlabel(r"$x=\omega b/(\gamma v)$"); axs[2].set_ylabel(r"$[x K_1(x)]^2\propto dW/dA\,d\omega$")
    axs[2].set_title(r"Espectro: plano hasta $\omega\sim\gamma v/b$", fontsize=9)
    axs[2].set_ylim(1e-4, 2)
    fig.tight_layout()
    save(fig, "fig4_campo_uniforme.pdf")


def fig4_lineas_campo():
    fig, axs = plt.subplots(1, 3, figsize=(9.5, 3.2))
    ang = np.linspace(0, 2 * np.pi, 25, endpoint=False)
    for ax, b in zip(axs, [0, 0.7, 0.95]):
        g = 1 / np.sqrt(1 - b ** 2)
        # Las lineas de campo son radiales desde la posicion actual; la densidad angular
        # de lineas por unidad de angulo es proporcional a E*R^2 * sin(theta).
        # Distribucion de angulos: tan(theta) = gamma * tan(theta0)  (contraccion de Lorentz)
        th = np.arctan2(g * np.sin(ang), np.cos(ang))
        for a in th:
            ax.plot([0, 2 * np.cos(a)], [0, 2 * np.sin(a)], color=C[0], lw=0.9)
        ax.plot(0, 0, "o", color=C[1], ms=7)
        if b > 0:
            ax.annotate("", xy=(1.0, -1.7), xytext=(0.2, -1.7), arrowprops=dict(arrowstyle="-|>", color=C[1]))
            ax.text(1.1, -1.75, r"$\mathbf{v}$", color=C[1])
        ax.set_xlim(-2, 2); ax.set_ylim(-2, 2); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        ax.set_title(f"$\\beta={b}$  ($\\gamma={g:.2f}$)", fontsize=9)
    fig.suptitle("Líneas de campo eléctrico de una carga en movimiento uniforme (radiales desde la posición actual)", fontsize=9.5)
    save(fig, "fig4_lineas_campo.pdf")


def fig4_superluminal():
    th = np.linspace(0.001, np.pi, 600)
    fig, ax = plt.subplots(figsize=(6.0, 3.0))
    for b, c in zip([0.5, 0.9, 0.97, 0.995], C):
        ba = b * np.sin(th) / (1 - b * np.cos(th))
        ax.plot(np.degrees(th), ba, color=c, label=f"$\\beta={b}$")
        g = 1 / np.sqrt(1 - b ** 2)
        ax.plot(np.degrees(np.arccos(b)), b * g, "o", color=c, ms=4)
    ax.axhline(1, color="k", ls="--", lw=0.8); ax.text(150, 1.2, "$v_{\\rm app}=c$")
    ax.set_xlabel(r"ángulo con la línea de visión $\theta$ [°]"); ax.set_ylabel(r"$v_{\rm app}/c$")
    ax.set_title(r"Prob. 4.7: movimiento superlumínico aparente; máximo $\gamma\beta$ en $\cos\theta=\beta$", fontsize=9)
    ax.legend(); ax.set_xlim(0, 180)
    save(fig, "fig4_superluminal.pdf")


def fig4_estrellas_cmb():
    thp = np.linspace(0, np.pi, 400)
    fig, axs = plt.subplots(1, 2, figsize=(9.5, 3.0))
    for b, c in zip([0, 0.5, 0.9], C):
        g2 = 1 / (1 - b ** 2)
        axs[0].semilogy(np.degrees(thp), 1 / (g2 * (1 - b * np.cos(thp)) ** 2), color=c, label=f"$\\beta={b}$")
    axs[0].set_xlabel(r"$\theta'$ (dirección aparente de la estrella) [°]"); axs[0].set_ylabel(r"$4\pi P(\theta')/N$")
    axs[0].set_title("Prob. 4.2: las estrellas se agrupan hacia adelante", fontsize=9); axs[0].legend()
    b = 1.23e-3
    g = 1 / np.sqrt(1 - b ** 2)
    T = 2.7255 / (g * (1 - b * np.cos(thp)))   # theta = direccion de observacion medida desde v
    axs[1].plot(np.degrees(thp), (T - 2.7255) * 1e3, color=C[1], lw=2)
    axs[1].set_xlabel(r"ángulo entre la línea de visión y $\mathbf{v}$ [°]"); axs[1].set_ylabel(r"$T-\bar T$ [mK]")
    axs[1].set_title(r"Prob. 4.13: dipolo del CMB ($v\simeq370$ km/s)", fontsize=9)
    fig.tight_layout()
    save(fig, "fig4_estrellas_cmb.pdf")


def fig4_cohete():
    g = 9.81; c = 2.998e8; yr = 3.156e7; ly = c * yr
    tau = np.linspace(0, 10 * yr, 400)
    fig, axs = plt.subplots(1, 2, figsize=(9.5, 3.0))
    for acc, col in [(1, C[0]), (2, C[1])]:
        a = acc * g
        t = c / a * np.sinh(a * tau / c)
        x = c ** 2 / a * (np.cosh(a * tau / c) - 1)
        axs[0].semilogy(tau / yr, t / yr, color=col, label=f"$t$ (Tierra), {acc}g")
        axs[0].semilogy(tau / yr, x / ly, "--", color=col, label=f"$x$ [años luz], {acc}g")
        axs[1].plot(tau / yr, np.tanh(a * tau / c), color=col, label=f"{acc}g")
    axs[0].set_xlabel(r"tiempo propio $\tau$ [años]"); axs[0].set_title("Prob. 4.4: primera fase de aceleración", fontsize=9)
    axs[0].legend(fontsize=7.5)
    axs[1].set_xlabel(r"$\tau$ [años]"); axs[1].set_ylabel(r"$\beta=\tanh(g\tau/c)$"); axs[1].legend()
    axs[1].set_title("Velocidad del cohete", fontsize=9)
    fig.tight_layout()
    save(fig, "fig4_cohete.pdf")


def fig4_cascaron():
    fig, ax = plt.subplots(figsize=(5.2, 3.2))
    R = 1.0
    th = np.linspace(-np.pi / 2, np.pi / 2, 200)
    ax.plot(R * np.cos(th), R * np.sin(th), color="k")
    ax.plot(0, 0, "*", color=C[3], ms=10)
    gam = 4
    tc = 1 / gam
    ax.fill_between(R * np.cos(np.linspace(-tc, tc, 50)), R * np.sin(np.linspace(-tc, tc, 50)), 0, color=C[1], alpha=0.2)
    ax.plot([0, 1.6], [0, 0], "--", color="gray")
    ax.plot([0, R * np.cos(tc)], [0, R * np.sin(tc)], color=C[1])
    ax.annotate("", xy=(2.0, 0), xytext=(1.5, 0), arrowprops=dict(arrowstyle="-|>"))
    ax.text(2.05, -0.05, "al observador")
    ax.plot([R * np.cos(tc), R * np.cos(tc)], [0, R * np.sin(tc)], ":", color=C[0])
    ax.text(R * np.cos(tc) - 0.05, -0.18, r"$R\cos\theta$", fontsize=8, color=C[0], ha="center")
    ax.text(0.3, 0.12, r"$\theta\sim1/\gamma$", color=C[1])
    ax.text(-0.6, 0.8, "cascarón\n$R(t)$, $\\gamma\\gg1$")
    ax.text(0.15, -0.75, r"$\Delta t\approx\frac{R}{c}(1-\cos\theta)\approx\frac{R}{2\gamma^2c}$", fontsize=10)
    ax.set_aspect("equal"); ax.axis("off")
    ax.set_title("Prob. 4.1: sólo es visible el casquete $\\theta\\lesssim1/\\gamma$", fontsize=9)
    save(fig, "fig4_cascaron.pdf")


if __name__ == "__main__":
    for f in [fig2_onda_plana, fig2_polarizacion, fig2_poincare, fig2_espectro_pulso, fig2_conductor,
              fig3_retardo, fig3_campo_velocidad, fig3_dipolo, fig3_thomson, fig3_dos_dipolos, fig3_pulsar, fig3_circular,
              fig4_minkowski, fig4_aberracion_doppler, fig4_beaming, fig4_campo_uniforme, fig4_lineas_campo,
              fig4_superluminal, fig4_estrellas_cmb, fig4_cohete, fig4_cascaron]:
        f()

"""
Simulazione numerica ODE dell'impulso in controfase con disallineamento in frequenza
e ottimizzazione dell'istante di spegnimento tramite l'energia meccanica totale.

Replica fedele in Python dello script MATLAB odeDecayPulse:
- Frequenza naturale del risonatore: f_1 = 417.80 kHz, Q = 2800
- Frequenza della forzante in controfase: f_osc = 417.87 kHz (detuning di +70 Hz)
- Calcolo dell'energia meccanica E_tot ~ x_dot^2 + omega_1^2 * x^2 e ricerca di t_min
- Confronto tra controfase continua e impulso in controfase interrotto a t_min
"""

import os
import numpy as np
import matplotlib.pyplot as plt

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
OUTPUT_DIR = os.path.join(BASE_DIR, 'grafici')
os.makedirs(OUTPUT_DIR, exist_ok=True)

# Stile grafico coerente con il resto della repository (Decay/analizza_decay.py)
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.size': 10.5,
    'axes.labelsize': 11,
    'axes.titlesize': 11.5,
    'xtick.labelsize': 9.5,
    'ytick.labelsize': 9.5,
    'legend.fontsize': 9.5,
    'lines.linewidth': 1.5,
    'grid.alpha': 0.35,
    'grid.linestyle': '--',
    'figure.titlesize': 12
})


def solve_linear_oscillator(t_vec, x_init, v_init, b, c, f_amp, w_osc, phi):
    """
    Soluzione analitica esatta per l'oscillatore lineare del secondo ordine:
        x_ddot + b * x_dot + c * x = f_amp * sin(w_osc * t + phi)
     sull'intervallo t_vec (con t_vec[0] = istante iniziale).
    """
    t0 = t_vec[0]
    dt = t_vec - t0
    alpha = 0.5 * b
    wd = np.sqrt(c - alpha**2)

    if f_amp != 0.0:
        # Fasore della soluzione particolare: Im[ F / ((c - w_osc^2) + j*b*w_osc) * exp(j*(w_osc*t + phi)) ]
        denom = (c - w_osc**2) + 1j * b * w_osc
        phasor = (f_amp / denom) * np.exp(1j * (w_osc * t_vec + phi))
        xp = np.imag(phasor)
        vp = np.imag(1j * w_osc * phasor)
        xp0 = xp[0]
        vp0 = vp[0]
    else:
        xp = np.zeros_like(t_vec)
        vp = np.zeros_like(t_vec)
        xp0 = 0.0
        vp0 = 0.0

    dx0 = x_init - xp0
    dv0 = v_init - vp0

    exp_term = np.exp(-alpha * dt)
    cos_wd = np.cos(wd * dt)
    sin_wd = np.sin(wd * dt)

    xh = exp_term * (dx0 * cos_wd + ((dv0 + alpha * dx0) / wd) * sin_wd)
    vh = exp_term * (dv0 * cos_wd - ((c * dx0 + alpha * dv0) / wd) * sin_wd)

    return xh + xp, vh + vp


def main():
    # Parametri fisici da odeDecayPulse
    fres = 417800.0
    wres = 2.0 * np.pi * fres
    Q = 2800.0
    b = wres / Q
    c = wres**2
    tau = 2.0 * Q / wres

    fosc = 417870.0
    wosc = 2.0 * np.pi * fosc
    phi = np.pi

    thalf = 5.0 * 2.0 * np.pi / wosc
    t_end = 0.010  # 10 ms

    x0_init = 0.001
    v_scale = wres * x0_init
    e_scale = c * (x0_init**2)

    # Griglia temporale densa (~24 campioni per periodo -> ~100k punti su 10 ms)
    dt_step = 1.0 / (24.0 * fres)

    # 1. Decadimento spontaneo libero di riferimento su [0, 10 ms]
    t_free = np.arange(0.0, t_end + dt_step, dt_step)
    x_free, v_free = solve_linear_oscillator(
        t_free, x0_init, x0_init / tau, b, c, 0.0, wosc, phi
    )

    # 2. Fase iniziale [0, thalf] prima dell'impulso
    t1 = np.linspace(0.0, thalf, max(int(np.ceil(thalf / dt_step)) + 1, 200))
    x1, v1 = solve_linear_oscillator(t1, x0_init, 0.0, b, c, 0.0, wosc, phi)

    xstart = x1[-1]
    vstart = v1[-1]
    xinf = xstart / (np.exp(401.0 * np.pi / Q) - 1.0)
    f_amp = -xinf * b * wosc

    # 3. Caso senza interrompere l'impulso su [thalf, 10 ms]
    n2 = int(np.ceil((t_end - thalf) / dt_step)) + 1
    t2 = np.linspace(thalf, t_end, n2)
    x2, v2 = solve_linear_oscillator(t2, xstart, vstart, b, c, f_amp, wosc, phi)

    t_cont = np.concatenate([t1[:-1], t2])
    x_cont = np.concatenate([x1[:-1], x2])
    v_cont = np.concatenate([v1[:-1], v2])

    # Energia meccanica proporzionale E = x_dot^2 + omega_1^2 * x^2
    E_cont = v_cont**2 + c * (x_cont**2)
    imin = int(np.argmin(E_cont))
    tstop = t_cont[imin]

    # 4. Caso con interruzione dell'impulso in t_min = tstop
    n2_pulse = int(np.ceil((tstop - thalf) / dt_step)) + 1
    t2_p = np.linspace(thalf, tstop, n2_pulse)
    x2_p, v2_p = solve_linear_oscillator(t2_p, xstart, vstart, b, c, f_amp, wosc, phi)

    n3_post = int(np.ceil((t_end - tstop) / dt_step)) + 1
    t3_p = np.linspace(tstop, t_end, n3_post)
    x3_p, v3_p = solve_linear_oscillator(t3_p, x2_p[-1], v2_p[-1], b, c, 0.0, wosc, phi)

    t_gated = np.concatenate([t1[:-1], t2_p[:-1], t3_p])
    x_gated = np.concatenate([x1[:-1], x2_p[:-1], x3_p])
    v_gated = np.concatenate([v1[:-1], v2_p[:-1], v3_p])
    E_gated = v_gated**2 + c * (x_gated**2)

    print(f"Istante accensione controfase: t_on = {thalf*1e3:.3f} ms")
    print(f"Istante di energia minima:     t_min = {tstop*1e3:.3f} ms")
    print(f"Energia minima relativa:       E_min / E_0 = {E_cont[imin]/e_scale:.4f} "
          f"(ampiezza residua = {np.sqrt(E_cont[imin]/e_scale)*100:.1f}%)")

    # -------------------------------------------------------------------------
    # Figura 1: Controfase continua ed energia meccanica totale E_tot(t)
    # -------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10.5, 6.4), dpi=300, sharex=True)

    t_free_ms = t_free * 1e3
    t_cont_ms = t_cont * 1e3
    tstop_ms = tstop * 1e3

    ax1.plot(t_free_ms, v_free / v_scale, color='#adb5bd', alpha=0.60, linewidth=0.7,
             label='Decadimento spontaneo')
    ax1.plot(t_cont_ms, v_cont / v_scale, color='#1971c2', alpha=0.75, linewidth=0.7,
             label='Controfase continua ($f_{osc} = 417.87$ kHz)')
    ax1.axvline(tstop_ms, color='#d62728', linestyle='--', linewidth=1.5,
                label=rf'Minimo di energia: $t_{{min}} = {tstop_ms:.2f}$ ms')
    ax1.set_ylabel(r'Velocità norm. $\dot{x}/(\omega_1 X_0)$')
    ax1.set_title('Simulazione ODE con controfase continua e lieve disallineamento in frequenza')
    ax1.set_ylim(-1.75, 1.75)
    ax1.grid(True)
    ax1.legend(loc='upper right', frameon=True, facecolor='white', framealpha=0.92, edgecolor='#ced4da')

    E_free = (v_free**2 + c * (x_free**2)) / e_scale
    ax2.plot(t_free_ms, E_free, color='#868e96', linestyle='--', linewidth=1.5,
             label='Energia nel decadimento spontaneo')
    ax2.plot(t_cont_ms, E_cont / e_scale, color='#1971c2', linewidth=1.8,
             label=r'Energia con controfase continua: $E_{tot}/E_0$')
    ax2.plot(tstop_ms, E_cont[imin] / e_scale, 'o', color='#d62728', markersize=5.5,
             label=rf'Minimo: $E_{{min}}/E_0 = {E_cont[imin]/e_scale:.2f}$ ($t_{{min}} = {tstop_ms:.2f}$ ms)')
    ax2.axvline(tstop_ms, color='#d62728', linestyle='--', linewidth=1.5)
    ax2.set_xlim(0.0, 10.0)
    ax2.set_ylim(-0.08, 2.60)
    ax2.set_xlabel('Tempo [ms]')
    ax2.set_ylabel(r'Energia norm. $E_{tot}/E_0$')
    ax2.set_title(r"Andamento dell'energia meccanica complessiva $E_{tot} \propto \dot{x}^2 + \omega_1^2 x^2$")
    ax2.grid(True)
    ax2.legend(loc='upper right', frameon=True, facecolor='white', framealpha=0.92, edgecolor='#ced4da')

    plt.tight_layout()
    out1 = os.path.join(OUTPUT_DIR, 'ode_controfase_energia.png')
    plt.savefig(out1)
    plt.close()

    # -------------------------------------------------------------------------
    # Figura 2: Impulso in controfase interrotto a t_min
    # -------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10.5, 6.2), dpi=300, sharex=True,
                                   gridspec_kw={'height_ratios': [1, 1.45]})

    t_gated_ms = t_gated * 1e3
    thalf_ms = thalf * 1e3

    pulse_mask = (t_gated >= thalf) & (t_gated <= tstop)
    u_pulse = np.zeros_like(t_gated)
    u_pulse[pulse_mask] = -np.sin(wosc * t_gated[pulse_mask] + phi)

    ax1.axvspan(thalf_ms, tstop_ms, color='#2b8a3e', alpha=0.10)
    ax1.plot(t_gated_ms, u_pulse, color='#2b8a3e', alpha=0.80, linewidth=0.7,
             label=rf'Impulso in controfase attivo ($t \leq t_{{min}} = {tstop_ms:.2f}$ ms)')
    ax1.axvline(tstop_ms, color='#d62728', linestyle='--', linewidth=1.4,
                label=rf'Interruzione impulso: $t_{{min}} = {tstop_ms:.2f}$ ms')
    ax1.set_ylim(-1.25, 1.25)
    ax1.set_ylabel('Forzante norm. [u.a.]')
    ax1.set_title('Finestra temporale dell\'impulso di eccitazione in controfase')
    ax1.grid(True)
    ax1.legend(loc='upper right', frameon=True, facecolor='white', framealpha=0.92, edgecolor='#ced4da')

    ax2.axvspan(thalf_ms, tstop_ms, color='#2b8a3e', alpha=0.10)
    ax2.plot(t_free_ms, v_free / v_scale, color='#adb5bd', alpha=0.60, linewidth=0.7,
             label='Decadimento spontaneo')
    ax2.plot(t_gated_ms, v_gated / v_scale, color='#1971c2', alpha=0.82, linewidth=0.7,
             label=rf'Risposta con interruzione a $t_{{min}} = {tstop_ms:.2f}$ ms')
    ax2.axvline(tstop_ms, color='#d62728', linestyle='--', linewidth=1.4,
                label=rf'Spegnimento forzante: $t_{{min}} = {tstop_ms:.2f}$ ms')
    ax2.set_xlim(0.0, 10.0)
    ax2.set_ylim(-1.15, 1.15)
    ax2.set_xlabel('Tempo [ms]')
    ax2.set_ylabel(r'Velocità norm. $\dot{x}/(\omega_1 X_0)$')
    ax2.set_title('Risposta del risonatore con spegnimento dell\'impulso al minimo di energia')
    ax2.grid(True)
    ax2.legend(loc='upper right', frameon=True, facecolor='white', framealpha=0.92, edgecolor='#ced4da')

    plt.tight_layout()
    out2 = os.path.join(OUTPUT_DIR, 'ode_impulso_interrotto.png')
    plt.savefig(out2)
    plt.close()

    print(f"Salvati:\n - {out1}\n - {out2}")


if __name__ == '__main__':
    main()

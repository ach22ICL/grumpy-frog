"""
GRUMPY FROG retrieval, phase referencing and error estimation.

calc_S_t, calc_S_f, project, next_P, next_G and gaussian_pulse are adapted, with permission, from
P. D. Keathley and W. P. Putnam, Basics of Ultrafast Optics with Computational Examples (2022), Chapter 6,
https://dkeathley.github.io/JPyBOOK-basics-of-ultrafast-optics-w-computational-examples/chapter-6.html
"""
import numpy as np


def slide_tsubtau(f1, f2):
    # Calculate f1(t)f2(t-tau)
    N = f1.size
    assert f2.size == 2*N - 1
    S = np.zeros((N, N)) + 0j
    for k in range(0, N):
        S[:, k] = f1*f2[N-k-1:2*N-k-1]
    return S

def calc_S_t(P, G):
    """
    Calculate the time-domain spectrogram given a pulse and gate.  It is 
    assumed that the delay step size equals the time resolution of the pulse
    and gate.  
    
    Inputs
    -------
    P     Pulse vector of length N
    G     Gate vector of length N + M, where M is the number of delay steps
    
    Outputs
    ---------   
    S_t   Time-domain spectrogram (complex)
    """

    S_t = slide_tsubtau(P, G)  # [t, tau]
    S_t /= np.max(np.abs(S_t))
    return S_t

def calc_S_f(S_t):
    """
    Calculate the frequency-domain spectrogram given the time-domain spectrogram, 
    S_t.  It is assumed that the delay step size equals the time resolution of 
    the pulse and gate.  
    
    Inputs
    -------
    S_t   Time-domain spectrogram (complex) 
    
    Outputs
    ---------
    S_f   Frequency-domain spectrogram (complex)
    """
    S_f = np.fft.fftshift(np.fft.fft(S_t, axis=0), axes=(0,))
    S_f /= np.max(np.abs(S_f))
    
    return S_f

def project(P, G, S_meas, mask=None):
    """
    Project the calculated phase from a frequency-domain spectrogram generated
    using P and G onto the measured frequency-domain amplitude spectrogram, S_meas.

    Inputs
    -------
    P       Pulse vector of length N
    G       Gate vector of length N + M, where M is the number of delay steps
    S_meas  Measured frequency-domain spectrogram amplitude (square-root of
            intensity, real)
    mask    Optional boolean array (same shape as S_meas). Where False, the pixel is
            treated as unmeasured: the model's own calculated value is kept instead
            of the measured magnitude (used for resampling bootstrap).

    Outputs
    ---------
    S_proj  Projected time-domain spectrogram (complex).
    """

    S_t = calc_S_t(P, G)
    S_f = calc_S_f(S_t)
    S_proj_f = S_meas*np.exp(1j*np.angle(S_f))
    if mask is not None:
        S_proj_f = np.where(mask, S_proj_f, S_f)
    
    S_proj = np.fft.ifft(np.fft.ifftshift(S_proj_f, axes=(0,)), axis=0)
    
    S_proj /= np.max(np.abs(S_proj))
    return S_proj
    
def next_P(G, S):
    """
    Generate the next P vector from the current G vector and projected time-domain
    spectrogram S. 
    
    Inputs
    -------
    G     Gate vector of length N + M, where M is the number of delay steps
    S     Projected time-domain spectrogram. 
    
    Outputs
    ---------
    P       Pulse vector of length N 
    """
    
    N = S.shape[0]
    M = S.shape[1]
        
    P = np.zeros((N,)) + 0j

    for n in range(0, N):
        g_range = range(M+n-1, n-1, -1)  # S[n, k] = P[n]*G[N-1+n-k], see slide_tsubtau
        P[n] = np.sum(np.conj(G[g_range])*np.squeeze(S[n, :]))/np.sum(np.abs(G[g_range])**2)
    P /= np.max(np.abs(P))
    return P

def next_G(P, S):
    N = S.shape[0]
    G = np.zeros((2*N-1)) + 0j
    S_ext = np.pad(S, ((0, 0),(N-1, N-1)), mode='edge')

    for k in range(0, 2*N-1):
        m_range = range(0, N)
        m_conv_range = range(2*N-1-k-1, 3*N-2-k)
        G[k] = np.sum(np.conj(P[m_range])*np.squeeze(S_ext[m_range, m_conv_range]))/np.sum(np.abs(P)**2)
    G /= np.max(np.abs(G))
    return G


def gaussian_pulse(t, fwhm, wc, phi_ce):
    #pulse['E'] --> Electric field profile (peak of 1)
    #pulse['A'] --> Intensity envelope (peak of 1)

    tau = fwhm/(2*np.sqrt(np.log(2)))
    E_envelope = np.exp(-t**2/(2*tau**2))
    pulse = {}
    pulse['E'] = E_envelope*np.cos(wc*t + phi_ce)
    pulse['A'] = E_envelope**2
    return pulse


def GRUMPY_FROG(P_cur, G_cur, I_meas_f, threshold, max_iter, mode='BLIND', gate=None, weights=None):
    # mode: 'BLIND' retrieves both P and G (default).
    #   'KNOWN_PROBE' keeps P fixed to P_cur and retrieves only G (see prep_probe for a measured probe).
    #   'XFROG' keeps G fixed to the known `gate` and retrieves only P.
    # weights: optional per-pixel weights (same shape as I_meas_f), e.g. bootstrap counts from
    #   resample_weights. Pixels with weight 0 are left out of the projection; all weights enter
    #   the RMS error. None = every pixel weight 1 (normal retrieval).
    if mode.upper() not in ('BLIND', 'KNOWN_PROBE', 'XFROG'):
        raise ValueError(f"mode must be 'BLIND', 'KNOWN_PROBE' or 'XFROG', not {mode!r}")
    mask = None if weights is None else (weights > 0)
    w = np.ones_like(I_meas_f) if weights is None else weights

    def _rms(P, G):
        return np.sqrt(np.sum(w * (np.abs(calc_S_f(calc_S_t(P, G)))**2 - I_meas_f)**2) / np.sum(w))

    M = []
    i = 0

    # Initial error
    rms_error = _rms(P_cur, G_cur)
    M.append(rms_error)

    rel_tol = 1e-4 
    stall_iters = 50  

    while rms_error > threshold and i < max_iter:
        if i > stall_iters:
            rel_improvement = (M[-stall_iters] - M[-1]) / M[-stall_iters]
            if rel_improvement < rel_tol:
                break
        
        # Update pulse
        if mode.upper() != 'KNOWN_PROBE':
            S_proj = project(P_cur, G_cur, np.sqrt(I_meas_f), mask)
            P_cur = next_P(G_cur, S_proj)
            P_cur /= np.max(np.abs(P_cur))

        S_proj = project(P_cur, G_cur, np.sqrt(I_meas_f), mask)

        if mode.upper() in ('BLIND', 'KNOWN_PROBE'):
            G_cur = next_G(P_cur, S_proj)
        elif mode.upper() == 'XFROG':
            G_cur = gate
        rms_error = _rms(P_cur, G_cur)
        M.append(rms_error)
        i += 1
    
    # Final outputs
    I_out = np.abs(calc_S_f(calc_S_t(P_cur, G_cur)))**2
    G_out = G_cur / np.max(np.abs(G_cur))

    max_idx_P = np.argmax(np.abs(P_cur)**2)
    shift_P = (len(P_cur) // 2) - max_idx_P
    P_out = np.roll(P_cur, shift_P)
    P_out /= np.max(np.abs(P_out))

    return P_out, G_out, I_out, M



def unwrap_and_center(phi, t, t_ref):
    phi_unwrapped = np.unwrap(np.angle(phi))
    
    arg_ref = np.argmin(abs(t - t_ref))
    
    phi_unwrapped -= phi_unwrapped[arg_ref]
    return phi_unwrapped


def resample_weights(GFROG_exp, rng=None):
    """
    True (resampling) bootstrap: draw N_pix pixels WITH replacement from the N_pix pixels of the trace.

    Returns an integer weight array, same shape as GFROG_exp: how many times each pixel was drawn.
      0  -> pixel left out of this retrieval (~37% of pixels; the model's own value is kept there)
      1  -> counts normally (~37%)
      2+ -> counts double, triple, ... in the error metric (~26%)
    The trace itself is not modified. Pass the result to GRUMPY_FROG(..., weights=...).
    """
    rng = np.random.default_rng() if rng is None else rng
    n_pix = GFROG_exp.size
    draws = rng.integers(0, n_pix, size=n_pix)
    return np.bincount(draws, minlength=n_pix).reshape(GFROG_exp.shape)


def bootstrap_res_calc(GFROG_exp, t_P, t_G, P_out, G_out, ref_win, boot_iters, num_iter,
                       P_init=None, G_init=None, mode='BLIND', gate=None, t_ref_P=0, t_corr='auto',
                       rng=None, verbose=True):
    """
    Reference the retrieved fields and compute their errors (bootstrap + resolution), all in one gauge.

    Reference region: ref_win = (t_lo, t_hi) in t_G units, retrieval frame (pre-pump is at positive t_G).
    The SAME region is used for
      - |G| normalisation:   mean |G| = 1 in ref_win  (fixes the P/G amplitude-scale ambiguity)
      - G phase referencing: flat, zero-mean phase in ref_win, line removed globally
                             (fixes the P/G linear-phase ambiguity, see detilt_phase)
      - the resolution error: residual scatter of |G| and phase in ref_win (true values: 1 and 0).
    Every bootstrap retrieval is referenced identically before taking the spread.

    Bootstrap: true resampling (resample_weights). If P_init and G_init are given, every bootstrap run
    starts from them (cold start: unconstrained regions are free to wander and get large errors);
    otherwise runs start from the referenced (P_out, G_out) (warm start: faster, but underestimates
    errors where the data do not constrain the fields).

    Resolution error (prediction band of the reference fit, N_eff = window length / t_corr):
      t_corr='auto' (default) measures the residual correlation time in ref_win as the integrated
      autocorrelation time (residual_corr_time), separately for phase and |G|; a number [fs] fixes it.
      phase: sqrt(sig_r^2 + sig_off^2 + sig_slope^2 (t - <t_w>)^2),  sig_r = phase scatter in ref_win
      |G|  : sqrt(sig_a^2 + sig_a^2 / N_eff),                         sig_a = |G| scatter in ref_win
    Totals are bootstrap and resolution added in quadrature.

    Returns a dict (all arrays on t_G / t_P, retrieval frame):
      G_amp, G_phase, G_amp_err, G_phase_err            (referenced fields and total errors)
      G_amp_err_boot, G_amp_err_res, G_phase_err_boot, G_phase_err_res
      P_amp (|P| / max), P_phase (0 at t_ref_P), P_amp_err, P_phase_err   (bootstrap)
      G_norm, slope [rad/fs], sig_r [rad], sig_a, df_GHz (frequency precision), n_used
    """
    rng = np.random.default_rng() if rng is None else rng
    win = (t_G > ref_win[0]) & (t_G < ref_win[1])
    if win.sum() < 5:
        raise ValueError(f'ref_win {ref_win} contains only {win.sum()} points of t_G')

    def ref_G(G):
        phi, s = detilt_phase(G, t_G, ref_win)
        norm = np.mean(np.abs(G)[win])
        return np.abs(G) / norm, phi, s, norm

    def ref_P(P):
        return np.abs(P) / np.max(np.abs(P)), unwrap_and_center(P, t_P, t_ref_P)

    # --- Main retrieval, referenced ---
    G_amp, G_phase, slope, G_norm = ref_G(G_out)
    P_amp, P_phase = ref_P(P_out)

    cold = (P_init is not None) and (G_init is not None)
    P_start, G_start = (P_init, G_init) if cold else (P_out, G_amp * np.exp(1j * G_phase))

    # --- Bootstrap, every run referenced the same way ---
    Ga, Gp, Pa, Pp = [], [], [], []
    for it in range(boot_iters):
        w = resample_weights(GFROG_exp, rng)
        P_b, G_b, _, _ = GRUMPY_FROG(P_start, G_start, GFROG_exp, 1e-4, num_iter, mode, gate, weights=w)
        if np.any(np.isnan(P_b)) or np.any(np.isnan(G_b)) or np.max(np.abs(P_b)) < 1e-30:
            if verbose:
                print(f"  Bootstrap iter {it} collapsed, skipping.")
            continue
        a, p, _, _ = ref_G(G_b)
        pa, pp = ref_P(P_b)
        Ga.append(a); Gp.append(p); Pa.append(pa); Pp.append(pp)

    n_used = len(Ga)
    if n_used >= 2:
        G_amp_err_boot, G_phase_err_boot = np.std(Ga, axis=0), np.std(Gp, axis=0)
        P_amp_err, P_phase_err = np.std(Pa, axis=0), np.std(Pp, axis=0)
    else:
        print(f"  WARNING: only {n_used} usable bootstrap retrievals - bootstrap errors set to 0.")
        G_amp_err_boot, G_phase_err_boot = np.zeros(len(t_G)), np.zeros(len(t_G))
        P_amp_err, P_phase_err = np.zeros(len(t_P)), np.zeros(len(t_P))

    # --- Resolution error from the reference region (true |G| = 1, true phase = 0 there) ---
    t_w    = t_G[win]
    T_w    = t_w[-1] - t_w[0]
    dt_w   = T_w / (len(t_w) - 1)
    if t_corr == 'auto':
        t_corr_ph  = residual_corr_time(G_phase[win], dt_w)
        t_corr_amp = residual_corr_time(G_amp[win], dt_w)
    else:
        t_corr_ph = t_corr_amp = float(t_corr)
    N_eff_ph  = max(T_w / t_corr_ph, 3)
    N_eff_amp = max(T_w / t_corr_amp, 3)

    sig_r     = np.std(G_phase[win], ddof=2)
    sig_off   = sig_r / np.sqrt(N_eff_ph)
    sig_slope = sig_r / np.sqrt(N_eff_ph * np.var(t_w))                    # rad/fs
    G_phase_err_res = np.sqrt(sig_r**2 + sig_off**2 + (sig_slope * (t_G - t_w.mean()))**2)
    sig_a = np.std(G_amp[win], ddof=1)
    G_amp_err_res = np.full(len(t_G), np.sqrt(sig_a**2 + sig_a**2 / N_eff_amp))

    df_GHz = sig_slope / (2 * np.pi) * 1e6                                 # rad/fs -> GHz
    if verbose:
        print(f"  ref window {ref_win[0]:.0f}..{ref_win[1]:.0f} fs: |G| norm {G_norm:.4f}, "
              f"phase residual {sig_r*1e3:.1f} mrad, |G| residual {sig_a*1e3:.2f}e-3, "
              f"df = {df_GHz:.2f} GHz, {n_used}/{boot_iters} bootstrap runs used")
        print(f"  residual corr. time ({'auto' if t_corr == 'auto' else 'fixed'}): "
              f"phase {t_corr_ph:.0f} fs (N_eff {N_eff_ph:.1f}), "
              f"|G| {t_corr_amp:.0f} fs (N_eff {N_eff_amp:.1f})")

    return dict(
        G_amp=G_amp, G_phase=G_phase,
        G_amp_err=np.sqrt(G_amp_err_boot**2 + G_amp_err_res**2),
        G_phase_err=np.sqrt(G_phase_err_boot**2 + G_phase_err_res**2),
        G_amp_err_boot=G_amp_err_boot, G_amp_err_res=G_amp_err_res,
        G_phase_err_boot=G_phase_err_boot, G_phase_err_res=G_phase_err_res,
        P_amp=P_amp, P_phase=P_phase, P_amp_err=P_amp_err, P_phase_err=P_phase_err,
        G_norm=G_norm, slope=slope, sig_r=sig_r, sig_a=sig_a, df_GHz=df_GHz, n_used=n_used,
        t_corr_phase=t_corr_ph, t_corr_amp=t_corr_amp, N_eff_phase=N_eff_ph, N_eff_amp=N_eff_amp)


def residual_corr_time(r, dt):
    """
    Integrated autocorrelation time of residuals r (uniform spacing dt), in units of dt.

    tau = dt * (1 + 2 * sum_{k>=1} rho(k)), with the sum truncated at the first zero crossing
    of the (biased) autocorrelation rho. N / (tau/dt) is then the effective number of
    independent samples. Floored at dt (uncorrelated residuals).
    """
    r = np.asarray(r, float) - np.mean(r)
    n = len(r)
    acf = np.correlate(r, r, mode='full')[n - 1:]
    if acf[0] <= 0:
        return dt
    acf = acf / acf[0]
    neg = np.nonzero(acf[1:] <= 0)[0]
    k_end = neg[0] + 1 if neg.size else n
    return dt * max(1.0 + 2.0 * np.sum(acf[1:k_end]), 1.0)


def detilt_phase(G, t_G, win):
    """
    Unwrapped phase of G with the linear-phase ambiguity removed.

    In BLIND mode G(t)e^{iat} with P(t)e^{-iat} gives an identical spectrogram, so the
    slope 'a' is not set by the data. It is fixed here by requiring the phase to be flat
    and zero-mean in the pre-pump window win = (t_lo, t_hi) (in t_G units, retrieval frame).
    The line is subtracted from the whole G, as the ambiguity is global.
    """
    phi = np.unwrap(np.angle(G))
    mask = (t_G > win[0]) & (t_G < win[1])
    slope, offset = np.polyfit(t_G[mask], phi[mask], 1)
    return phi - (slope * t_G + offset), slope

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.signal import correlate

#--Physical Constants--
c = 2.99792458e8 #speed of light [m/s]

def stage_to_fs(pos, t0):
    # Stage position [mm] -> delay [fs], double pass: tau = 2 (pos - t0) / c
    return (pos - t0)*(2/1000)/c/(1e-15)

def _shift(arr, shift, axis):
    if shift == 0:
        return arr.copy()
    result = np.empty_like(arr, dtype=float)
    n = arr.shape[axis]
    if axis == 1:
        if shift > 0:   # shift right → left edge vacated, fill from left
            result[:, shift:] = arr[:, :-shift]
            edge = arr[:, :5]
            fill = np.tile(edge, (1, int(np.ceil(shift / 5))))[:, :shift]
            result[:, :shift] = fill
        else:           # shift left → right edge vacated, fill from right
            s = -shift
            result[:, :n - s] = arr[:, s:]
            edge = arr[:, -5:]
            fill = np.tile(edge, (1, int(np.ceil(s / 5))))[:, -s:]
            result[:, n - s:] = fill
    else:
        if shift > 0:   # shift down → top vacated, fill from top
            result[shift:, :] = arr[:-shift, :]
            edge = arr[:5, :]
            fill = np.tile(edge, (int(np.ceil(shift / 5)), 1))[:shift, :]
            result[:shift, :] = fill
        else:           # shift up → bottom vacated, fill from bottom
            s = -shift
            result[:n - s, :] = arr[s:, :]
            edge = arr[-5:, :]
            fill = np.tile(edge, (int(np.ceil(s / 5)), 1))[-s:, :]
            result[n - s:, :] = fill
    return result

def prep_dataset(file, N_thresh):
    data = np.load(file)
    gfrog_data = data['y']
    delay = stage_to_fs(data['x'], 0)

    if len(delay) % 2 == 1:
        delay = delay[:-1]
        gfrog_data = gfrog_data[:-1, :]

    t0 = delay[int(len(delay)/2)]
    taus = (delay - t0) * 1e-15  # Convert to seconds and center
    dt = np.abs(taus[0] - taus[1])
    N = len(taus)

    if 'z' in data:
        wls = data['z'] * 1e-9
    else:
        wls = np.linspace(1256.5, 1382.95, 640) * 1e-9

    freqs_FT = np.fft.fftshift(np.fft.fftfreq(N, dt))

    if gfrog_data.shape[0] != len(wls):
        gfrog_data = gfrog_data.T

    bg_region = np.concatenate([
    gfrog_data[:5, -5:].ravel(),
    gfrog_data[-5:, -5:].ravel(),])
    bg_val = np.median(bg_region)

    # Convert wl to freq.
    freqs_exp = np.flip(c / wls)
    gfrog_data = np.flip(gfrog_data.astype(float), axis=0)

    # Centre frequency axis at spectral CoM
    freq_marginal = np.sum(gfrog_data, axis=1)
    f0 = np.sum(freqs_exp * freq_marginal) / np.sum(freq_marginal)
    freqs_exp = freqs_exp - f0

    # Pad spectrum edges if FT grid extends beyond the measured range
    df_exp = np.median(np.diff(freqs_exp))
    if freqs_FT[0] < freqs_exp[0]:
        n_pad = int(np.ceil((freqs_exp[0] - freqs_FT[0]) / df_exp))
        pad_f = freqs_exp[0] + df_exp * np.arange(-n_pad, 0)
        bg = np.mean(gfrog_data[:5, :])
        freqs_exp = np.concatenate((pad_f, freqs_exp))
        gfrog_data = np.concatenate((bg * np.ones((n_pad, N)), gfrog_data), axis=0)
    if freqs_FT[-1] > freqs_exp[-1]:
        n_pad = int(np.ceil((freqs_FT[-1] - freqs_exp[-1]) / df_exp))
        pad_f = freqs_exp[-1] + df_exp * np.arange(1, n_pad + 1)
        bg = np.mean(gfrog_data[-5:, :])
        freqs_exp = np.concatenate((freqs_exp, pad_f))
        gfrog_data = np.concatenate((gfrog_data, bg * np.ones((n_pad, N))), axis=0)

    # CubicSpline interpolation onto Fourier frequency grid
    gfrog_interp = np.zeros((N, N))
    for i in range(N):
        cs = CubicSpline(freqs_exp, gfrog_data[:, i])
        gfrog_interp[:, i] = cs(freqs_FT)
    gfrog_interp = np.clip(gfrog_interp, 0, None)  # remove spline ringing artefacts

    # Backgrounding
    mad_bg = 1.4826 * np.median(np.abs(bg_region - bg_val))
    noise = mad_bg
    threshold = N_thresh * noise

    gfrog_interp = gfrog_interp - bg_val
    gfrog_interp = np.where(gfrog_interp < threshold, 1e-12, gfrog_interp)
    gfrog_interp /= np.max(gfrog_interp)

    # Centre frequency axis at spectral CoM
    freq_marginal_2 = np.sum(gfrog_interp, axis=1)
    com_freq = np.sum(freq_marginal_2 * freqs_FT) / np.sum(freq_marginal_2)
    gfrog_interp = _shift(gfrog_interp, -int(round(com_freq / (freqs_FT[1] - freqs_FT[0]))), axis=0)

    input_spectrum = np.mean(gfrog_interp[:, :N//6], axis=1)

    GFROG_exp = gfrog_interp / np.max(gfrog_interp)

    t_P = taus * 1e15
    t_G = np.arange(0, 2*N - 1) * np.diff(t_P)[0]
    t_G -= np.mean(t_G)
    return taus, freqs_FT, GFROG_exp, f0, t_P, t_G, input_spectrum


def phase_blanking(ts, ps, p_errs, amps=None, err_max=np.pi/2, amp_min=0.01):
    """
    Blank the PROBE phase where it is not meaningful. Never use this on the gate G.
    A point is blanked if
      - its phase error is > err_max [rad] (default pi/2), or
      - amps is given and the amplitude is < amp_min of its peak (default 1% of max |amp|).
    Blanked points are set to NaN (arrays keep their length, so plots show gaps instead of
    joining across them). Returns ts, ps, p_errs.
    """
    p_errs = np.asarray(p_errs, float)
    mask = p_errs <= err_max  # True for points to keep
    if amps is not None:
        amps = np.abs(np.asarray(amps))
        mask &= amps >= amp_min * np.nanmax(amps)
    ps_masked = np.where(mask, ps, np.nan)
    errs_masked = np.where(mask, p_errs, np.nan)

    return ts, ps_masked, errs_masked


# Aligning retrieved fields in time (cross-correlation of |E|^2 against a reference)
def align_field_shift(E, E_err, E_ref):
    I  = np.abs(E)**2
    Iref = np.abs(E_ref)**2

    corr = correlate(I, Iref, mode='full')
    shift = np.argmax(corr) - (len(I) - 1)

    return np.roll(E, -shift), np.roll(E_err, -shift), shift
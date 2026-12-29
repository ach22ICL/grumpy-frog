"""
Retrieve a synthetic scan with a known probe and modulation.

    python tests/test_synthetic.py            run the check
    python tests/test_synthetic.py out.npz    only write the synthetic scan, in the lab file format
"""
import os
import sys
import tempfile

import numpy as np
from scipy.special import erf

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from grumpy_frog.GROG import GRUMPY_FROG, detilt_phase, gaussian_pulse
from grumpy_frog.GROG_data import c, prep_dataset, prep_probe

N, DT, T_PUMP = 180, 33.3, 800.0   # delay points, delay step [fs], pump arrival on t_G [fs]
FWHM = 136.0                       # probe duration [fs]


def true_probe(t):
    return np.exp(-2*np.log(2)*(t/FWHM)**2 + 2e-5j*t**2)


def true_modulation(t_G):
    s = T_PUMP - t_G               # time after the pump (pre-pump is at positive t_G)
    m = 0.5*(1 + erf(s/80))*np.exp(-np.clip(s, 0, None)/400)
    return (1 - 0.6*m)*np.exp(1.2j*m)


def write_scan(path, seed=0):
    t = (np.arange(N) - N//2)*DT
    G = true_modulation((np.arange(2*N - 1) - (N - 1))*DT)
    wls = np.linspace(1256.5, 1382.95, 640)
    detuning = c/(wls*1e-9) - c/1300e-9
    kernel = np.exp(-2j*np.pi*np.outer(detuning, t*1e-15))
    fields = np.array([true_probe(t)*G[N-k-1:2*N-k-1] for k in range(N)])
    counts = np.abs(fields @ kernel.T)**2
    counts = 600 + 4e4*counts/counts.max()
    counts = np.random.default_rng(seed).normal(counts, 10)
    np.savez(path, x=t*1e-15*c/2*1e3, y=counts, z=wls)


def test_retrieval():
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, 'scan.npz')
        write_scan(path)
        _, _, I, _, t_P, t_G, _ = prep_dataset(path, 2.5)

    P0 = np.sqrt(gaussian_pulse(t_P, 150, 0, 0)['A']) + 0j
    _, G, _, M = GRUMPY_FROG(P0, np.ones(len(t_G)) + 0j, I, 1e-4, 500)

    ref = (1300, 2800)
    amp = np.abs(G)/np.mean(np.abs(G)[(t_G > ref[0]) & (t_G < ref[1])])
    phase, _ = detilt_phase(G, t_G, ref)
    G_true = true_modulation(t_G)
    valid = np.abs(t_G) < 2800
    amp_err = np.sqrt(np.mean((amp - np.abs(G_true))[valid]**2))
    phase_err = np.sqrt(np.mean((phase - np.angle(G_true))[valid]**2))
    print(f'trace rms {M[-1]:.1e}, |G| rms error {amp_err:.3f}, phase rms error {phase_err:.3f} rad')
    assert M[-1] < 5e-3
    assert amp_err < 0.05
    assert phase_err < 0.1


def test_known_probe():
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, 'scan.npz')
        write_scan(path)
        _, _, I, _, t_P, t_G, spectrum = prep_dataset(path, 2.5)

    t = np.linspace(-600, 600, 1201)
    probe = true_probe(t)
    P0 = prep_probe(t, np.abs(probe)**2, np.unwrap(np.angle(probe)), t_P, spectrum=spectrum)
    P, G, _, M = GRUMPY_FROG(P0, np.ones(len(t_G)) + 0j, I, 1e-4, 500, mode='KNOWN_PROBE')

    ref = (1300, 2800)
    amp = np.abs(G)/np.mean(np.abs(G)[(t_G > ref[0]) & (t_G < ref[1])])
    phase, _ = detilt_phase(G, t_G, ref)
    G_true = true_modulation(t_G)
    valid = np.abs(t_G) < 2800
    amp_err = np.sqrt(np.mean((amp - np.abs(G_true))[valid]**2))
    phase_err = np.sqrt(np.mean((phase - np.angle(G_true))[valid]**2))
    print(f'known probe: trace rms {M[-1]:.1e}, |G| rms error {amp_err:.3f}, phase rms error {phase_err:.3f} rad')
    assert np.allclose(np.abs(np.vdot(P, P0)), np.vdot(P0, P0).real)   # probe left unchanged
    assert M[-1] < 5e-3
    assert amp_err < 0.05
    assert phase_err < 0.1


if __name__ == '__main__':
    if len(sys.argv) > 1:
        write_scan(sys.argv[1])
    else:
        test_retrieval()
        test_known_probe()

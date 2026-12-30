# GRUMPY FROG

> **Work in progress.** This code is still being developed, so functions, defaults and results may change.

**Generalised Retrieval of Ultrafast Modulations from Pump-probe Yields Frequency-Resolved Optical Gating**

Frequency-resolved optical gating (FROG) is one of the standard ways to measure an ultrashort laser pulse. The pulse is mixed with a delayed copy of itself in a nonlinear crystal, and the spectrum of the light that comes out is recorded at each delay to build up a spectrogram. For second-harmonic generation, the generated field is

$$E_\mathrm{SHG}(t, \tau) \propto E(t)\,E(t - \tau).$$

The spectrometer only sees intensity, but because we know how the generated field depends on the pulse, an iterative phase-retrieval algorithm can work backwards from the spectrogram to recover both the amplitude and phase of $E(t)$ (see R. Trebino, *Frequency-Resolved Optical Gating*, Springer, 2000).

GRUMPY FROG borrows the same idea but swaps the nonlinear crystal for a pumped sample, so the probe pulse is now gated by the ultrafast change in the sample's reflection or transmission. From a single pump-probe spectrogram, the algorithm retrieves the complex, time-varying modulation of the sample together with the complex probe pulse. The main assumption is that the sample response is non-dispersive across the probe bandwidth.

This repository contains the retrieval code, a guided notebook, one experimental scan of a 310 nm indium tin oxide film from our Optica paper, and a separate FROG measurement of the probe.

## How it works

If the sample responds instantaneously across the probe bandwidth, the reflected or transmitted field is the product of the probe $P(t)$ and the sample's time-varying Fresnel coefficient $r(t)$, with $r(t)$ shifted by the pump-probe delay $\tau$.

$$E_\mathrm{out}(t, \tau) = P(t)\,r(t - \tau)$$

The spectrum of this field at each delay forms a spectrogram, which constrains $P$ and $r$ in the same way as the nonlinear signal in FROG. The retrieved modulation $G$ is relative to the unpumped sample, so $|G| = 1$ and its phase is zero before the pump arrives. To obtain the absolute $r(t)$, multiply $G$ by a separately measured static coefficient.

## Getting started

You need Python 3.9 or later. Download the repository with **Code > Download ZIP** and unzip it, or clone it with Git.

```
git clone https://github.com/ach22ICL/grumpy-frog.git
```

Open a terminal (Anaconda Prompt on Windows) in the downloaded folder, which is the one that contains this README, and run the following.

```
pip install -r requirements.txt
python tests/test_synthetic.py
jupyter lab GRUMPY_FROG.ipynb
```

The test retrieves a synthetic scan with a known answer and takes under a minute. The notebook takes a few minutes to run in full, mostly for the error bars, and setting `bootstrap_iterations = 0` makes it much faster. It runs on the example scan as supplied and explains each step, the file format, and how to judge a retrieval. Its saved outputs show the expected result, with an rms error of about 0.0034.

To use the functions in your own scripts, install the package directly from GitHub.

```
pip install git+https://github.com/ach22ICL/grumpy-frog.git
```

```python
import numpy as np
from grumpy_frog import GRUMPY_FROG, gaussian_pulse, prep_dataset

# Load and prepare the scan (2.5 is the background threshold, N_thresh)
taus, freqs, I_exp, f0, t_P, t_G, input_spectrum = prep_dataset('data/R_100mW_1300nm.npz', 2.5)

# Starting guesses, a 136 fs Gaussian probe and no modulation
P_guess = np.sqrt(gaussian_pulse(t_P, 136, 0, 0)['A']) + 0j
G_guess = np.ones(len(t_G)) + 0j

P, G, I_ret, rms = GRUMPY_FROG(P_guess, G_guess, I_exp, 1e-4, 1000)
```

| Path | Contents |
|---|---|
| `GRUMPY_FROG.ipynb` | Guided retrieval of a single scan |
| `grumpy_frog/GROG.py` | Retrieval algorithm, phase referencing and error estimation |
| `grumpy_frog/GROG_data.py` | Loading and preparation of measured scans |
| `data/` | Example scan, measured probe and their description |
| `tests/test_synthetic.py` | Retrieval check against a known probe and modulation |

## Using your own data

Each scan is a single `.npz` file with the following arrays.

| Key | Contents |
|---|---|
| `x` | Delay-stage position in mm, converted to delay assuming a double pass |
| `y` | Measured spectra, one row per delay and one column per wavelength |
| `z` | Wavelength in nm (optional, but the default axis is specific to our spectrometer) |

A good dataset has

- a flat pre-pump region, which is used as the reference
- delay steps no larger than $1/(1.25\,\Delta\nu)$, where $\Delta\nu$ is the full bandwidth of the measured signal
- no coherent artefacts, which is best achieved with a cross-polarised or non-degenerate pump and probe
- no pump scatter reaching the spectrometer
- a high signal-to-noise ratio
- free-space coupling to the spectrometer, because multi-mode fibres add speckle that the model cannot reproduce

The parameters depend on the dataset and the defaults suit only the example scan. Check these first.

- `PUMP_START` must end the reference window before the pump arrives, because the retrieval sets the modulation to unity and its phase to zero there. A window that overlaps the pump gives a wrong answer without an error message.
- `N_thresh` sets the background cut. Raise it if noise remains around the trace and lower it if signal is lost.
- `Probe_FWHM` should be close to the real probe duration.
- `iter_per_scan` should be large enough for the rms error to plateau.
- The phase long after the pump is only weakly constrained by the trace. In the example scan it changes by a few tenths of a radian with `N_thresh`, the number of iterations and how the probe is constrained, while |G| at late times is unaffected. Include this in the uncertainty before interpreting it.
- `bootstrap_iterations` should be at least 10 for meaningful error bars.

## Using a measured probe

By default the retrieval is blind, meaning that it finds the probe and the modulation together. If the probe has been measured separately, for example with FROG, set `probe_file` in Step 3 of the notebook (the example is `data/probe_FROG.npz`), or use `mode='KNOWN_PROBE'` in a script, to hold the probe fixed and retrieve only the modulation.

Continuing from the script above,

```python
from grumpy_frog import prep_probe

probe = np.load('data/probe_FROG.npz')
P_probe = prep_probe(probe['t'], probe['intensity'], probe['phase_mean'], t_P,
                     t_phase=probe['t_phase'], spectrum=input_spectrum)
P, G, I_ret, rms = GRUMPY_FROG(P_probe, G_guess, I_exp, 1e-4, 1000, mode='KNOWN_PROBE')
```

With `spectrum` given, the probe takes its spectral amplitude from the pre-pump part of the scan and only its spectral phase from the measurement. This matters when the two were not taken at the same time, because a small difference in the spectrum gives a poor fit.

## Changes from earlier versions

Earlier versions of this code read the gate one delay step late in `next_P`, which made the retrieved modulation drift in time as the iterations accumulated. They also estimated errors by interpolating over randomly removed pixels, whereas this version resamples pixels with replacement and adds a resolution error estimated from the pre-pump region. Results may therefore differ slightly from those in the paper.

## Citation

Please cite the paper if you use this code or data.

- A. C. Harwood *et al.*, "Competing Auger-Like and Intraband Excitations Drive Anomalous Modulations in Indium Tin Oxide," *Optica* **13**, 1943-1950 (2026), https://opg.optica.org/optica/fulltext.cfm?uri=optica-13-10-1943
- A. C. Harwood, *Nature Reviews Physics* **8**, 772 (2026), https://doi.org/10.1038/s42254-026-01015-7

## Acknowledgements

GRUMPY FROG grew out of the FROG chapter of an excellent interactive online book, and several of the core functions are adapted from it with the authors' permission.

> P. D. Keathley and W. P. Putnam, *Basics of Ultrafast Optics with Computational Examples* (2022), [Chapter 6](https://dkeathley.github.io/JPyBOOK-basics-of-ultrafast-optics-w-computational-examples/chapter-6.html).

We recommend it to anyone who wants to learn how these retrieval algorithms work.

## Licence

The code is released under the MIT licence (see `LICENSE`).

## Contact

Anthony C. Harwood, a.harwood22@imperial.ac.uk

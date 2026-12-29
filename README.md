# GRUMPY FROG

> **Work in progress.** This code is still being developed, so functions, defaults and results may change.

**Generalised Retrieval of Ultrafast Modulations from Pump-probe Yields Frequency-Resolved Optical Gating**

GRUMPY FROG retrieves the complex, time-varying modulation of a sample's reflection or transmission coefficient, together with the complex probe pulse, from a single pump-probe spectrogram. The method assumes that the sample response is non-dispersive across the probe bandwidth, so the measured field is the product of the probe and the modulation.

This repository contains the retrieval code, a guided notebook, and one experimental scan of a 310 nm indium tin oxide film from our Optica paper.

## Getting started

```
pip install -r requirements.txt
python tests/test_synthetic.py
jupyter lab GRUMPY_FROG.ipynb
```

The test retrieves a synthetic scan with a known answer and takes a few seconds. The notebook runs on the example scan as supplied and explains each step, the file format, and how to judge a retrieval. Its saved outputs show the expected result, with an rms error of about 0.0034.

To use the functions in your own scripts, install the package directly from GitHub.

```
pip install git+https://github.com/ach22ICL/grumpy-frog.git
```

```python
from grumpy_frog import GRUMPY_FROG, prep_dataset
```

| Path | Contents |
|---|---|
| `GRUMPY_FROG.ipynb` | Guided retrieval of a single scan |
| `grumpy_frog/GROG.py` | Retrieval algorithm, phase referencing and error estimation |
| `grumpy_frog/GROG_data.py` | Loading and preparation of measured scans |
| `data/` | Example scan, measured probe and their description |
| `tests/test_synthetic.py` | Retrieval check against a known probe and modulation |

## Using your own data

The parameters depend on the dataset and the defaults suit only the example scan. Check these first.

- `PUMP_START` must end the reference window before the pump arrives, because the retrieval sets the modulation to unity and its phase to zero there. A window that overlaps the pump gives a wrong answer without an error message.
- `N_thresh` sets the background cut. Raise it if noise remains around the trace and lower it if signal is lost.
- `Probe_FWHM` should be close to the real probe duration.
- `iter_per_scan` should be large enough for the rms error to plateau.
- The phase long after the pump is only weakly constrained by the trace. In the example scan it changes by a few tenths of a radian with `N_thresh`, the number of iterations and how the probe is constrained, while |G| at late times is unaffected. Include this in the uncertainty before interpreting it.
- `bootstrap_iterations` should be at least 10 for meaningful error bars.

## Using a measured probe

By default the retrieval is blind, meaning that it finds the probe and the modulation together. If the probe has been measured separately, for example with FROG, set `probe_file` in Step 3 of the notebook (the example is `data/probe_FROG.npz`), or use `mode='KNOWN_PROBE'` in a script, to hold the probe fixed and retrieve only the modulation.

```python
P = prep_probe(t, intensity, phase, t_P, spectrum=input_spectrum)
P, G, I_ret, rms = GRUMPY_FROG(P, G_guess, I_exp, 1e-4, 1000, mode='KNOWN_PROBE')
```

With `spectrum` given, the probe takes its spectral amplitude from the pre-pump part of the scan and only its spectral phase from the measurement. This matters when the two were not taken at the same time, because a small difference in the spectrum gives a poor fit.

## Changes from earlier versions

Earlier versions of this code read the gate one delay step late in `next_P`, which made the retrieved modulation drift in time as the iterations accumulated. They also estimated errors by interpolating over randomly removed pixels, whereas this version resamples pixels with replacement and adds a resolution error estimated from the pre-pump region. Results may therefore differ slightly from those in the paper.

## Citation

Please cite the paper if you use this code or data.

- A. C. Harwood *et al.*, "Intraband and Interband Competition Drives Ultrafast Modulations of Indium Tin Oxide," *Optica* **13**, 1943-1950 (2026).
- A. C. Harwood, *Nature Reviews Physics* **8**, 772 (2026), https://doi.org/10.1038/s42254-026-01015-7

## Acknowledgements

GRUMPY FROG grew out of the FROG chapter of an excellent interactive online book, and several of the core functions are adapted from it with the authors' permission.

> P. D. Keathley and W. P. Putnam, *Basics of Ultrafast Optics with Computational Examples* (2022), [Chapter 6](https://dkeathley.github.io/JPyBOOK-basics-of-ultrafast-optics-w-computational-examples/chapter-6.html).

We recommend it to anyone who wants to learn how these retrieval algorithms work.

## Licence

The code is released under the MIT licence (see `LICENSE`).

## Contact

Anthony C. Harwood, a.harwood22@imperial.ac.uk

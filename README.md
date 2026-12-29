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
| `data/` | Example scan and its description |
| `tests/test_synthetic.py` | Retrieval check against a known probe and modulation |

## Using your own data

The parameters depend on the dataset and the defaults suit only the example scan. Check these first.

- `PUMP_START` must end the reference window before the pump arrives, because the retrieval sets the modulation to unity and its phase to zero there. A window that overlaps the pump gives a wrong answer without an error message.
- `N_thresh` sets the background cut. Raise it if noise remains around the trace and lower it if signal is lost.
- `Probe_FWHM` should be close to the real probe duration.
- `iter_per_scan` should be large enough for the rms error to plateau.
- The phase long after the pump converges much more slowly than the rms error and also depends on `N_thresh`. In the example scan it is still changing after the rms error has plateaued, so repeat the retrieval with more iterations and a different threshold before interpreting it. The retrieval stops early when the rms error stalls, which is set by `rel_tol` and `stall_iters` in `GRUMPY_FROG`.
- `bootstrap_iterations` should be at least 10 for meaningful error bars.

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

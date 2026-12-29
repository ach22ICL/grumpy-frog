# Example data

## Pump-probe scan

`R_100mW_1300nm.npz` is a degenerate, cross-polarised pump-probe reflection scan of a 310 nm indium tin oxide film on glass, taken at a pump power of 100 mW, which corresponds to a fluence of about 95 mJ/cm².

| Quantity | Value |
|---|---|
| Pump and probe centre wavelength | 1300 nm |
| Pulse duration | 136 fs |
| Probe and pump angles of incidence | 4° and 8° |
| Repetition rate | 20 Hz |
| Delay points and step | 180 points, 33 fs |

| Key | Contents |
|---|---|
| `x` | Delay-stage position in mm (double pass) |
| `y` | Spectra in counts, one row per delay and one column per wavelength |
| `z` | Wavelength in nm |

## Measured probe

`probe_FROG.npz` is an independent FROG measurement of the probe pulse, with a duration of 136 fs (FWHM). It agrees well with the probe from the blind retrieval and can be used to try the measured-probe mode, which takes the spectral amplitude from the scan and the spectral phase from this file.

| Key | Contents |
|---|---|
| `t` | Time in fs |
| `intensity`, `intensity_std` | Mean intensity, normalised to a peak of 1, and its standard deviation |
| `t_phase` | Time in fs for the phase, which is given only where the pulse is bright enough |
| `phase_mean`, `phase_std` | Mean phase in rad and its standard deviation |

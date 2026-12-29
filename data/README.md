# Example scan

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

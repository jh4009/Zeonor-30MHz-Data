# Zeonor acoustic characterization — representative 30 MHz measurement

Supporting example for **Frequency-Dependent Attenuation and Acoustic Properties of a Zeonor Film Measured by 15–40 MHz Scanning Acoustic Microscopy**.

## Files

- `zeonor_30MHz.h5`: original, unprocessed target A-scan.
- `glass_30MHz.h5`: original, unprocessed glass-reference A-scan.
- `Zeonor_30MHz.m`: self-contained MATLAB implementation of the representative single-point calculation. All processing and equations are visible in the script; no custom helper files are required.

Each HDF5 file contains exactly one 1024-sample `int16` vector at `/data`, with acquisition and extraction metadata as root attributes. The samples were copied directly from the source files without averaging, scaling, filtering or time gating. The stored sampling frequency is 400 MHz (2.5 ns sample spacing). The source raster metadata records 51 × 51 points and 0.02 mm lateral steps for these particular files. The time axis follows the original analysis convention, starting at sample zero.

## Run

Extract all files into the same directory. Open `Zeonor_30MHz.m` in MATLAB and run it. Signal Processing Toolbox is required for `tukeywin` and `findpeaks`. No external datasets or absolute file paths are required.

The code retains the original time gates, 5–55 MHz analysis band, 2048-point FFT, smoothing, exponential approximation, IFFT period estimation, phase convention, minimum selection, extrema pairing and positive-root attenuation calculation. Equation numbers refer to the revised manuscript. Diagnostic plots, C-scan generation, candidate tables, figure caches and unused functions have been removed. The program reports one representative measurement, not the spatial mean or SD of a complete scan.

## Reference numerical output

An independent Python implementation of the supplied algorithm gave the following values for the included traces. MATLAB execution was not available in the preparation environment; small differences from library implementations or floating-point rounding are possible.

| Parameter | Value |
|---|---:|
| Fm (MHz) | 22.265625 |
| Phase (rad) | 16.537663 |
| N | 8 |
| Delta f (MHz) | 5.690404 |
| Thickness (µm) | 220.416791 |
| Longitudinal velocity (m/s) | 2453.858811 |
| Am | 0.36809279 |
| k | 0.36630322 |
| Impedance (MRayl) | 2.687099 |
| m | 0.75400404 |
| Frequency-normalized attenuation (dB/(MHz cm)) | 3.136530 |
| Nominal 30 MHz attenuation (dB/cm) | 94.095898 |
| Positive numerical solutions | 7 |


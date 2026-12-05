Figure 1: Readme

Code that produces panels C, D and E of Figure 1. 
Panels A and B are a vector illustration and an optical micrograph, and have no associated code.

1. System requirements

MATLAB R2020a or later.
Signal Processing Toolbox

No platform-specific requirements. Validated in MATLAB R2025a on MacOS 26 (Tahoe)

2. Installation guide

a. Install MATLAB with the Signal Processing Toolbox.
b. Place `emg_response_single_muscles.m`, `plot_emg_responses.m` and the three
   demo data files `5.mat`, `6.mat` and `135.mat` in one folder.
c. In MATLAB, `cd` to that folder.

Both scripts call `addpath(pwd)` and read and write in the current folder, so no path configuration is needed.

3. Demo:
There are 3 datafiles that correspond to the actual experimental data. The other panels are simulated data.

panel c:
| `6.mat` | Stimulation Condition: 150 µA / 968 Hz / 500 µs; C2 200 µA / 1 kHz / 500 µs | panel c |

panel d:
| `5.mat` | c5, July 11; both contacts 150 µA / 300 µs, offset present | panel d |

panel e: 
| `135.mat` | c135, July 11; both contacts 150 µA / 300 µs, no offset | panel e |

Expected output: eight JPEG files at 1200 dpi, written to the working folder

a. | `Response Waveform.jpg` | panel c, interference waveform
b. | `968Hz Waveform.jpg` | panel c, lower-frequency, 968 Hz train
c. | `1kHz Waveform.jpg` | panel c, higher-frequency train | 1000 Hz train
d. | `Tibialis Interference Response.jpg` | panel c, measured trace, channel 8
e. | `Left Biceps Interference Response.jpg` | panel c, measured trace, channel 2
f. | `Response Charge per Phase.jpg` | panel c, charge per negative phase
g. | `EMG Responses All.jpg` | panel d, 14-muscle stack, with offset
h. | `EMG Responses No Offset All.jpg` | panel e, 14-muscle stack, no offset

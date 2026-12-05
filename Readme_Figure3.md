Figure 3: Readme
Panel a is example voltage traces, not analyzed data.
Panel b is the analyzed spinal N1/P1 data.
Panel d and e are simulations run in the NEURON environment.

1. System requirements
Python 3.9 or later with:
    neuron        the simulator, with the three mechanism files compiled (see 2c)
    numpy
    matplotlib
    scipy         brentq, used only in the notebook

MATLAB R2022a or later. 
External toolboxes: Signal Processing Toolbox, Statistics and Machine Learning Toolbox


2. Installation guide
a. Install the dependencies above: pip install neuron numpy matplotlib scipy

b. Place these files in one folder:

   package      acmneuron/__init__.py
                acmneuron/models.py       PatchModel, MyelinatedAxon, CompactNeuron,
                                          DRGNeuron - the model classes
                acmneuron/geom.py
                acmneuron/stimuli.py      square(), sine(), timebase(), dwell_fraction()
                acmneuron/measure.py      simulate()
                acmneuron/loader.py       ensure_mechanisms()
                acmneuron/fields.py       used by the field scripts, not by D or E

   mechanisms   AXNODE.mod, MOTONEURON.mod, vecevent.mod

   scripts      scurve_response.py        one tau, one carrier; exports run() and scurve_ratio(), which panel E imports
                scurve_panels.py          panel E
                scurve_tau_ratios.py      the ratio sweep behind panel D
                05_scurve_tau_ratios.ipynb   the same sweep as a notebook, with the closed-form checks and the tau reference table

c. Compile the mechanisms in the folder that holds the .mod files:
       nrnivmodl
   The scripts call loader.ensure_mechanisms(), which expects the compiled library beside them.

3. Demo:
panel a: 
script_spine_data.m: Reads every subfolder of the data folder, takes the first .rhs in each, and cuts the record from 0.1 s before the first stimulation rising edge to 1 s after the last. The following files are needed: Impedance Spinal.csv per-channel impedance; contacts above 50 kOhm at 1 kHz are dropped. Ascending_Contacts.xlsx Intan channel names for the rostral array Descending_Contacts.xlsx Intan channel names for the caudal array d_parameters.csv one row per condition, joined by folder order Writes one <n>_spinal.mat per condition, holding the two contact blocks, the digital lines, fs, the time vector and that condition's parameter row.

script_spine_plotv02.m: Loads one condition (84_spinal.mat as written), forms six bipolar pairs per direction by subtracting adjacent contacts, band-passes 8-190 Hz with a 2nd-order Butterworth run through filtfilt, and stacks the six traces with a fixed offset. The ascending block is windowed to 10 ms and the descending block to the full record, which is how the panel shows both the full trace and the onset inset. The grey patch is the stimulation artifact. Expected output: Descending eCAPs Figure.jpg at 1200 dpi. The ascending export is present but commented out.

spanel b: 
script_parameter_analysis.m: Runs over every <n>_spinal.mat, forms the same six pairs per direction with the same filter, then takes a 100 ms analysis window beginning 1 s before the end of the record - which is the end of stimulation, because step 1 cut the record exactly 1 s after the last rising edge. Within that window each channel is median-subtracted and peaks are detected with findpeaks at a prominence of max(4 x MAD(baseline), 20) and a 1 ms minimum separation; the earliest trough is N1 and the earliest peak P1. Offset conditions are those with Var3 ~= Var4. Expected outputs: Ascending Descending Latency ACM.jpg, Paired Latency All.jpg, Paired Latency High.jpg, Paired Latency Reasonable.jpg, Paired Latency Reasonable v02.jpg, and a_metrics.mat.

panel d:
python scurve_tau_ratios.py: Sweeps x = tau_m / T over 16 points from 0.02 to 20 and compares the simulated square/sine peak ratio against the closed form
      R(x) = tanh(1/(4x)) * sqrt(1 + (2 pi x)^2)

  with limits R -> 1 as x -> 0 (follower) and R -> pi/2 = 1.5708 as x -> infinity (integrator). At a 1 kHz carrier T = 1 ms, so x is numerically tau_m in ms. 
Expected output: results/scurve_tau_ratios.csv and .npz
    
panel e:
python scurve_panels.py: tau_slow = 2.0 ms (motoneuron), tau_fast = 0.2 ms (myelinated node), 1 kHz carrier, 0.02 nA peak, 12 cycles simulated and 6 displayed. The carrier is drawn in its own strip above each response rather than overlaid on it. 
Expected output: figures/scurve_panels.png and results/scurve_panels.npz



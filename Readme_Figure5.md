Figure 5: Readme

Code that produces panels b, c and d of Figure 5. Panel a is an illustration with two photographs and a surgical micrograph, and has no associated code.

The condition parameter list printed beside panel c - Condition 1 to 4 with the two contacts' current, pulse width and frequency - is `pig_condition_key.csv`, written by the
same script.

1. System requirements
MATLAB R2020a or later with the Signal Processing Toolbox.
   
2. Installation guide
a. Install MATLAB with the Signal Processing Toolbox.
b. Place both files in one folder:
   pig_emg_extraction.m   detection and per-condition scoring -> <k>_calculated.mat
   pig_figures.m          all three panels, from <k>_calculated.mat
c. In MATLAB, cd to that folder.

3. Demo:
pig_emg_extraction('Segmented Data', 'Processed Data')
Each input .mat contains
    `emg_data`    nConditions x nChannels x nTime, in uV
    `parameters`  nConditions x >=3 table, Var1 and Var2 the two currents, Var3 the
                  pulse width
    `fs`          sampling rate
    `baseline`    nChannels x nTime response-free recording, for the threshold
    `stim_ttl`
  Detection is identical to the rodent rule.

  The 12 channels are LGM LVL LRF LTF LBF LS RGM RVL RRF RTF RBF RS, which is the row order of panels c and d.
    Expected output: <k>_calculated.mat per input file, each holding all_responses with .responses (one row per muscle per pulse) and .summary (one row per muscle).

step 2:
    pig_figures('Processed Data', 'Figures', 1)
    Expected output: traces/<cond>.pdf (panel B), fig2a_selectivity.pdf (panel C),
    fig2d_recruitment.pdf (panel D), pig_condition_key.csv (the parameter list beside
    panel C).

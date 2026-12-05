Figure 2: Readme

Code that produces panels A, C, D and E of Figure 2.
Panel B is a vector illustration of the electrode with the stimulation conditions listed beside it, and has no associated code.


1. System requirements
MATLAB R2022a or later. 
External toolboxes: Signal Processing Toolbox, Statistics and Machine Learning Toolbox

2. Installation guide
a. Install MATLAB with the Signal Processing Toolbox and the Statistics and Machine
   Learning Toolbox.
b. Place these files in one folder. The first group has no execution order and simply has
   to be on the path; the second group runs in sequence.
c. In MATLAB, cd to that folder.

3. Demo:
panel a and panel e(i):
|`<Case>_responses.mat`| all_responses from emg_params_calc_v08.m, one record per stimulation condition.
Set case_number at the top of plot_selectivityindex_amplitude_v5.m (1 = Dec10, 2 = Jul11, 3 = Apr30). 

panel c:
| `all_emg_responses.mat` | struct array all_results from emg_response_extraction.m, one entry per condition of the frequency x pulse width x amplitude sweep.
Call as plot_sweep_figure('all_emg_responses.mat', {'R Tibialis','R Vastus'}, 'response_ratio'). Called with no arguments it draws all eight recorded muscles on one shared colour scale; the published panel shows two of them.

panel d:
| `Case01_responses.mat`, `Case02_responses.mat`, `Case03_responses.mat` | the same files as panel A, all three animals.
Call as plot_best_si_across_animals_v5([1 2 3], 'grouped', '', 'concentration').

panel e(ii):
| `a2_emg_data.mat`, `b_emg_data.mat`, `b2_emg_data.mat`, `c_emg_data.mat`, `c2_emg_data.mat` | 
emg_vals and parameters from emg_annotation.m, concatenated by the LFS script and masked to the 5 Hz set.

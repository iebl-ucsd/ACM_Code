function [par, pfile] = acm_case_params(C, folder_index)
%ACM_CASE_PARAMS  Reduced parameter table [I1 I2 f1 f2 PW] for one folder.
%
% Applies this case's file-name rule and column mapping together, so the two
% can never drift apart. Errors rather than returning empty when the file is
% missing: an empty table silently reads as "no conditions" / "no controls".

f = C.condition_folders{folder_index};
pfile = fullfile(C.parameter_path, [f C.param_suffix]);
if ~isfile(pfile)
    error('acm_case_params:missing', ...
          'parameter file not found: %s\n(case %d expects the suffix %s)', ...
          pfile, C.case_number, C.param_suffix);
end
raw = readmatrix(pfile);
if isempty(C.param_cols)
    par = raw(:, 3:end);                 % case 3
else
    par = raw(:, C.param_cols);
end
if size(par,2) < 5
    error('acm_case_params:shape', '%s reduced to %d columns, expected >= 5', pfile, size(par,2));
end
par = par(:, 1:5);
par(:, C.col_pw) = par(:, C.col_pw) * C.pw_scale;
end

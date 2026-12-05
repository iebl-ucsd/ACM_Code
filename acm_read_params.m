function T = acm_read_params(C, folder_index)
%ACM_READ_PARAMS  Parameter table for one folder, read safely.
%
%   T.par        N x 5 double, [I1 I2 f1 f2 PW]  (PW already in microseconds)
%   T.delivered  N x 1 logical, false where the stimulation software skipped
%                the condition (all true when the case has no flag column)
%   T.index      N x 1 double, the condition number the .mat is named by
%   T.contact    N x 2 string, stimulating contact pair ("" when not recorded)
%   T.is_control N x 1 logical, f1 == f2
%   T.file, T.n_rows
%
% WHY NOT readmatrix. Two of these files are not plain numeric tables:
%
%   L1R1_parameters.csv (Apr30)  1500 x 7, columns 1-2 are TEXT contact
%       labels ('a-016','d-013'). readmatrix returns NaN for text, but its
%       import detection can also decide the first row is a HEADER when that
%       row contains text in the same columns as the rest - and the first row
%       here does. Losing row 1 shifts every parameter row against its .mat
%       file by one and the pipeline has no way to notice.
%
%   a_parameters.csv (Jul11)  144 x 8, columns 6-8 are a random sort key, a
%       delivered flag, and the original condition index. The file is in
%       randomised presentation order; the index column, not the row number,
%       is what the .mat is named by. They coincide in folder 'a' - this
%       function asserts that rather than assuming it.
%
% So: read with ReadVariableNames false and NumHeaderLines 0, never letting
% detection decide, then convert the columns we need.

f = C.condition_folders{folder_index};
T.file = fullfile(C.parameter_path, [f C.param_suffix]);
if ~isfile(T.file)
    error('acm_read_params:missing', ...
          ['parameter file not found:\n  %s\ncase %d expects the suffix ''%s''. ' ...
           'Note the suffix rule is per case and was wrong for Apr30 until the ' ...
           'files were inspected - check acm_case.m before assuming the path.'], ...
          T.file, C.case_number, C.param_suffix);
end

% Header handling is DECLARED per case, never detected. Apr30 has no header
% and its first row contains text, so detection would eat a data row; Dec10's
% 'Step 1_a2_activation.csv' does have one ('Channel,Amplitude,PW,Frequency,
% Activation'), so forcing no-header there would turn the header into a row
% of NaN. Guessing is wrong in one direction or the other for every file.
hdr = 0;
if isfield(C,'param_header') && C.param_header, hdr = 1; end
opts = detectImportOptions(T.file, 'FileType','text', ...
                           'ReadVariableNames', false, 'NumHeaderLines', hdr);
opts.VariableNamingRule = 'preserve';
tb = readtable(T.file, opts);
T.n_rows = height(tb);
nCol = width(tb);

need = max([C.param_cols, C.col_delivered, C.col_index, C.col_contact]);
if nCol < need
    error('acm_read_params:shape', ...
          '%s has %d columns; the case %d mapping needs at least %d', ...
          T.file, nCol, C.case_number, need);
end

T.par = zeros(T.n_rows, 5);
for k = 1:5
    T.par(:,k) = local_num(tb{:, C.param_cols(k)});
end
T.par(:, C.col_pw) = T.par(:, C.col_pw) * C.pw_scale;

% Frequency units. Dec10 stores the stimulation PERIOD IN SECONDS in the
% column the other cases use for hertz (0.030333 s = 32.97 Hz). Converting is
% a one-liner; failing to convert turns 33 Hz into 0.03 Hz and every
% downstream beat calculation with it.
fu = 'Hz'; if isfield(C,'freq_unit') && ~isempty(C.freq_unit), fu = C.freq_unit; end
if strcmpi(fu, 's')
    for k = [C.col_f1, C.col_f2]
        nz = T.par(:,k) ~= 0 & isfinite(T.par(:,k));
        T.par(nz,k) = 1 ./ T.par(nz,k);
    end
end

% Unit sanity guard, independent of the declaration. A carrier in this study
% is hundreds of hertz; a value below 10 in a column declared as hertz is
% almost certainly a period in seconds, and vice versa.
fv = T.par(:, [C.col_f1 C.col_f2]); fv = fv(isfinite(fv) & fv ~= 0);
if ~isempty(fv)
    if strcmpi(fu,'Hz') && all(fv < 10)
        warning('acm_read_params:units', ...
            ['%s: every frequency value is below 10 while freq_unit is ''Hz''. ' ...
             'This column is probably a PERIOD IN SECONDS - set C.freq_unit = ''s''.'], T.file);
    elseif strcmpi(fu,'s') && all(fv > 10)
        warning('acm_read_params:units', ...
            ['%s: frequencies already exceed 10 Hz after inverting, so the column ' ...
             'was probably in hertz already - check C.freq_unit.'], T.file);
    end
end

% A parameter mapping that has never been checked against a real file is a
% silent failure waiting to happen - three have already occurred in this
% pipeline. Say so rather than proceeding quietly.
if isfield(C,'param_verified') && ~C.param_verified
    warning('acm_read_params:unverified', ...
        ['case %d (%s): the parameter column mapping has NOT been verified against ' ...
         'a real file of this type. Check T.par before trusting any result.'], ...
        C.case_number, C.case_name);
end

if ~isempty(C.col_delivered)
    T.delivered = local_num(tb{:, C.col_delivered}) ~= 0;
else
    T.delivered = true(T.n_rows, 1);
end

if ~isempty(C.col_index)
    T.index = local_num(tb{:, C.col_index});
    if ~isequal(T.index(:), (1:T.n_rows)')
        warning('acm_read_params:index', ...
            ['%s: the condition-index column is NOT 1..N in order. The .mat files ' ...
             'are named by that index, so rows must be addressed through T.index, ' ...
             'not by row position.'], T.file);
    end
else
    T.index = (1:T.n_rows)';
end

if ~isempty(C.col_contact)
    T.contact = strings(T.n_rows, numel(C.col_contact));
    for k = 1:numel(C.col_contact)
        T.contact(:,k) = string(local_str(tb{:, C.col_contact(k)}));
    end
else
    T.contact = strings(T.n_rows, 0);
end

T.is_control = T.par(:, C.col_f1) == T.par(:, C.col_f2);

if any(~isfinite(T.par(:)))
    warning('acm_read_params:nan', ...
        '%s: %d non-finite entries in the reduced parameter table - check C.param_cols', ...
        T.file, sum(~isfinite(T.par(:))));
end
end

function v = local_num(col)
if iscell(col),        v = str2double(col);
elseif isstring(col),  v = str2double(col);
elseif istable(col),   v = str2double(string(col{:,1}));
else,                  v = double(col);
end
v = v(:);
end

function s = local_str(col)
if iscell(col),      s = col;
elseif isstring(col),s = cellstr(col);
else,                s = cellstr(string(col));
end
s = s(:);
end

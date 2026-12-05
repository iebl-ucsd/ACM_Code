function varargout = acm_prepare_signals(mode, varargin)
%ACM_PREPARE_SIGNALS  Shared record unpacking and filtering for the ACM scripts.
%
%   [raw, ttl, fs] = acm_prepare_signals('unpack', S, C);
%   [clean, carr]  = acm_prepare_signals('filter', raw, fs, carrier_hz, P);
%
% One copy of both operations. Duplicated filter chains across scripts have
% already produced silent disagreements in this pipeline; any script that
% reads a raw record must come through here.

switch lower(mode)
    case 'unpack'
        [varargout{1}, varargout{2}, varargout{3}] = local_unpack(varargin{:});
    case 'filter'
        [varargout{1}, varargout{2}] = local_filter(varargin{:});
    otherwise
        error('acm_prepare_signals: unknown mode %s', mode);
end
end

%% ---------------------------------------------------------------------
function [raw, ttl, fs] = local_unpack(S, C)
raw = []; ttl = []; fs = [];
v = C.vars;   % {time, emg, dig, fs} field names for this case
if isfield(S, v{2}), raw = double(S.(v{2})); end
if isfield(S, v{3}), ttl = S.(v{3}); end
if isfield(S, v{4}), fs  = double(S.(v{4})); end
if isempty(fs), fs = 30000; warning('sample rate not found, assuming 30 kHz'); end
end

function [clean, carr] = local_filter(raw, fs, fCar, P)
% Identical chain to emg_params_calc_v08: optional band-pass and line notch,
% then the order-8 carrier low-pass that every response statistic depends on.
nCh = size(raw,1);
wide = zeros(size(raw));
if P.prefiltered
    wide = raw;
else
    [bBp,aBp] = butter(P.bp_order, P.bp./(fs/2), 'bandpass');
    w0 = P.notch_line/(fs/2); [bNo,aNo] = iirnotch(w0, w0/P.notch_q);
    for ch = 1:nCh
        wide(ch,:) = filtfilt(bNo, aNo, filtfilt(bBp, aBp, raw(ch,:)'))';
    end
end
[bLp,aLp] = butter(P.carrier_lp_order, P.carrier_lp/(fs/2), 'low');
if ~all(isfinite(fCar)), fCar = [900 1000]; end
cb = [max(min(fCar)-P.carrier_pad,1), min(max(fCar)+P.carrier_pad, fs/2-1)];
[bCa,aCa] = butter(4, cb./(fs/2), 'bandpass');
clean = zeros(size(wide)); carr = zeros(size(wide));
for ch = 1:nCh
    clean(ch,:) = filtfilt(bLp, aLp, wide(ch,:)')';
    carr(ch,:)  = filtfilt(bCa, aCa, wide(ch,:)')';
end
end

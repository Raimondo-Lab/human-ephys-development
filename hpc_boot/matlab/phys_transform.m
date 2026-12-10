function v = phys_transform(v, tr, flip, shift)
% PHYS_TRANSFORM  Maps a fit-scale ephys value to physical units, before log10.
%   v = phys_transform(v, tr, flip, shift): tr 'exp' (log link: exp(v) + shift, for a model of
%   log(y - shift); default shift 0), '1'/'identity' (none) or a numeric multiplier as text (e.g. '10');
%   flip multiplies by -1 (negative-valued features).
    if nargin < 4 || isempty(shift); shift = 0; end
    switch lower(tr)
        case 'exp';            v = exp(v) + shift;     % log link, plus the optional shift
        case {'1', 'identity'} % no change
        otherwise
            m = str2double(tr);
            if ~isnan(m); v = v * m; end
    end
    if flip; v = -v; end
end

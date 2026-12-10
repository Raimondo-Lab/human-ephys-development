function [R, W] = brainvol_dtw(human_structure, mouse_structure, opts)
% BRAINVOL_DTW  Time scaling between the human and mouse brain-volume growth curves, by DTW.
%   [R, W] = brainvol_dtw(human_structure, mouse_structure, Name=Value): aligns the max-normalised curves
%   up to end_vol; the scale factor (human days per mouse day) is the slope of the warp path from
%   youngest_human_age to end_vol. R: one row, also written to output/dtw/ unless out_dir is 'none'; W: curves, path.

    arguments
        human_structure (1, :) char = 'TCV'
        mouse_structure (1, :) char = 'cerebrum'
        opts.youngest_human_age (1, 1) double = 0.91
        opts.end_vol            (1, 1) double = 0.99
        opts.end_human_age      (1, 1) double = 55
        opts.end_mouse_age      (1, 1) double = 65
        opts.sex                (1, :) char   = 'Male'
        opts.interp_n           (1, 1) double = 10000
        opts.out_dir            (1, :) char   = ''
    end

    DAYS_PER_YEAR = 365;   % converts the human-years-per-mouse-day slope to human days

    here = fileparts(mfilename('fullpath')); addpath(here);
    repo = fileparts(fileparts(here));
    ev = opts.end_vol;

    [hv, ha] = brainGrowthCurve_human(human_structure, [0 opts.end_human_age], opts.sex, true, false);
    [mv, ma] = brainGrowthCurve_mouse(mouse_structure, [0 opts.end_mouse_age], true, false);

    hai = linspace(min(ha), max(ha), opts.interp_n);
    mai = linspace(min(ma), max(ma), opts.interp_n);
    [hn, hage] = trim_at_vol(interp1(ha, hv, hai, 'pchip'), hai, ev);
    [mn, mage] = trim_at_vol(interp1(ma, mv, mai, 'pchip'), mai, ev);

    [d, ix, iy] = dtw(hn(:), mn(:));
    hw = hage(ix); mw = mage(iy);                     % warped age pairs
    hvw = hn(ix);                                     % human volume along the path

    start_vol = interp1(hage, hn, opts.youngest_human_age);
    s = find(hvw >= start_vol, 1); if isempty(s); s = 1; end
    e = find(hvw >= ev, 1);        if isempty(e); e = numel(ix); end
    hwf = hw(s:e); mwf = mw(s:e);
    X = [mwf(:), ones(numel(mwf), 1)];
    b = X \ hwf(:);                                   % human years ~ mouse days
    yfit = X * b;
    sf  = b(1) * DAYS_PER_YEAR;                       % human days per mouse day
    rsq = 1 - sum((hwf(:) - yfit).^2) / sum((hwf(:) - mean(hwf)).^2);

    % The analyses use the scale factor in whole days, as reported.
    R = table(string(human_structure), string(mouse_structure), opts.youngest_human_age, ...
              start_vol, ev, hwf(1), hwf(end), mwf(1), mwf(end), sf, round(sf), rsq, d, ...
              'VariableNames', {'human_structure', 'mouse_structure', 'youngest_human_age', ...
              'start_vol', 'end_vol', 'fit_human_age_from', 'fit_human_age_to', ...
              'fit_mouse_age_from', 'fit_mouse_age_to', 'scale_factor', 'scale_factor_days', ...
              'rsq', 'dtw_dist'});
    W = struct('hn', hn, 'hage', hage, 'mn', mn, 'mage', mage, 'ix', ix, 'iy', iy, ...
               'hw', hw, 'mw', mw, 'hwf', hwf, 'mwf', mwf, 'b', b, 'start_vol', start_vol);

    out_dir = opts.out_dir;
    if strcmp(out_dir, 'none'); return; end
    if isempty(out_dir); out_dir = fullfile(repo, 'output', 'dtw'); end
    if ~isfolder(out_dir); mkdir(out_dir); end
    writetable(R, fullfile(out_dir, sprintf('brainvol_scale_factor_%s_%s.csv', human_structure, mouse_structure)));
end

% ---- local functions ----
function [c, a] = trim_at_vol(curve, age, vol_thresh)
% Keep the rising curve up to and including the first point that reaches vol_thresh.
    curve = curve(:)'; age = age(:)';
    pk = find(curve >= vol_thresh, 1);
    if isempty(pk); pk = numel(curve); end
    c = curve(1:pk); a = age(1:pk);
end

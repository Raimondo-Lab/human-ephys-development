function W = age_equivalence(opts)
% AGE_EQUIVALENCE  Human-mouse age-equivalence windows per feature, from the mean fitted curves.
%   W = age_equivalence(Name=Value): each mean curve is scaled to its adult value, and the window
%   start is the one with the least RMS gap between the two scaled curves (least squares). Sag
%   ratio, which has no shared window, is scaled to its youngest value in each species.

    arguments
        opts.proc_dir (1, :) char = ''
    end

    here = fileparts(mfilename('fullpath')); addpath(here);
    repo = fileparts(fileparts(here));
    proc_dir = opts.proc_dir; if isempty(proc_dir); proc_dir = fullfile(repo, 'hpc_boot', 'processed_boot_res'); end

    FEATURES = {'basevm', 'input_resistance', 'tau', 'sag_ratio', 'rheobase', 'chronaxie', ...
                'threshold', 'amplitude', 'halfwidth', 'maxdvdt', 'mindvdt', 'ap_stability'};
    INFANT_ANCHOR = {'sag_ratio'};    % scaled to the youngest value, no shared window

    W = struct([]);
    for k = 1:numel(FEATURES)
        key    = FEATURES{k};
        infant = any(strcmpi(key, INFANT_ANCHOR));
        H = load_norm(proc_dir, 'human', key, infant);
        M = load_norm(proc_dir, 'mouse', key, infant);
        mmin = M.age(1);

        hhi = H.ref_age; mhi = M.ref_age; rmsfit = NaN;
        if infant
            hlo = H.age(1); hhi = H.age(end);
            mlo = mmin;     mhi = M.age(end);        side = 'infant';
        else
            [hlo, mlo, rmsfit, side] = bestfit_windows(H, M, H.age(1), hhi, mmin, mhi);
        end

        R0  = interp1(H.age, H.r, hlo);
        rec = struct('feature', key, 'anchor', side, 'rms_pct', rmsfit, 'start_pct_of_ref', 100 * R0, ...
                     'human_lo', hlo, 'human_hi', hhi, 'human_ref_value', H.vref, 'human_ref_src', H.ref_src, ...
                     'mouse_lo', mlo, 'mouse_hi', mhi, 'mouse_ref_value', M.vref, 'mouse_ref_src', M.ref_src);
        if isempty(W); W = rec; else; W(end + 1) = rec; end %#ok<AGROW>

        fprintf(['[age_equivalence] %-16s anchor=%-9s start=%5.1f%% rms=%5.2f | human %.1f-%.1f y (ref %s, %.3g) ' ...
                 '| mouse P%.1f-P%.1f (ref %s, %.3g)\n'], key, side, 100 * R0, rmsfit, hlo, hhi, ...
                 H.ref_src, H.vref, mlo, mhi, M.ref_src, M.vref);
    end
end

% ---- local functions ----
function S = load_norm(proc_dir, species, key, infant)
% Mean curve and CI as a fraction of the adult value: the fitted mean at the plateau of the mean
% curve, else at the grid end; for sag ratio, the youngest value.
    f = fullfile(proc_dir, sprintf('%s_%s_core.csv', species, key));    % intrinsic features
    if ~isfile(f)
        f = fullfile(proc_dir, sprintf('%s_%s_ap1.csv', species, key)); % AP-waveform features
    end
    T = readtable(f);
    S.age = T.age(:);
    v     = T.full_model_mean_means_orig(:);
    lo    = T.full_model_mean_ci_lower_orig(:);
    hi    = T.full_model_mean_ci_upper_orig(:);

    vn = 'ri'; if strcmpi(key, 'sag_ratio'); vn = 'sag'; end     % 'sag' disables peak finding
    ws = warning('off', 'all');      % silences warnings for curves without a plateau
    a   = namedargs2cell(norm_opts(species));
    res = find_plateau(v(:)', S.age(:)', a{:}, 'disable', strcmp(vn, 'sag'));
    res.peak_found = res.peak_found & ~res.excluded;       % a wrong-way mean curve has no plateau
    warning(ws);
    if res.peak_found(1)
        S.ref_age = res.adult_ages(1); S.ref_src = 'mean_curve_plateau';
    else
        S.ref_age = S.age(end);        S.ref_src = 'grid_end';
    end
    S.ref_age = min(S.ref_age, S.age(end));
    if infant
        S.vref = interp1(S.age, v, S.age(1)); S.ref_src = 'youngest_value';
    else
        S.vref = interp1(S.age, v, S.ref_age);
    end
    S.v = v; S.r = v / S.vref; S.lo = lo / S.vref; S.hi = hi / S.vref;
end

function [hlo, mlo, e, side] = bestfit_windows(H, M, hlo0, hhi, mmin, mhi)
% Window start that minimises the RMS gap; the mouse or the human start moves, whichever fits better.
    BESTFIT_STEP = 0.05;   % grid step of the window start (years in human, days in mouse)
    MIN_WINDOW   = 0.5;    % shortest window (years in human, days in mouse)

    gm = mmin:BESTFIT_STEP:(mhi - MIN_WINDOW);
    em = arrayfun(@(m0) rms_gap(H, M, hlo0, hhi, m0, mhi), gm);
    [e1, i1] = min(em);

    gh = hlo0:BESTFIT_STEP:(hhi - MIN_WINDOW);
    eh = arrayfun(@(h0) rms_gap(H, M, h0, hhi, mmin, mhi), gh);
    [e2, i2] = min(eh);

    if isempty(gm) || e1 <= e2
        hlo = hlo0; mlo = gm(i1); e = e1; side = 'bestfit';
    else
        hlo = gh(i2); mlo = mmin;  e = e2; side = 'bestfit_h';
    end
end

function e = rms_gap(H, M, hlo, hhi, mlo, mhi)
% RMS difference in percentage points of adult, over the window mapped onto [0 1].
    N_POINTS = 200;        % points over the window

    t  = linspace(0, 1, N_POINTS)';
    yh = interp1(H.age, H.r, hlo + t * (hhi - hlo));
    ym = interp1(M.age, M.r, mlo + t * (mhi - mlo));
    e  = sqrt(mean((100 * (yh - ym)) .^ 2, 'omitnan'));
end

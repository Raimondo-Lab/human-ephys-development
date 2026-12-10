function R = dtw_replicates(feature, structure, opts)
% DTW_REPLICATES  Human vs mouse time scaling by DTW of index-paired bootstrap replicates of a feature.
%   R = dtw_replicates(feature, structure, Name=Value): re-anchors the normalised curves (_norm.mat) at
%   youngest_human_age and its brain-volume-equivalent mouse age, aligns pair i with i; sf = 365 * slope.
%   R (saved as matlab_out/dtw_<feature>_<human_variant>_<structure>.mat): per-pair sf, DTW distance, R^2.

    arguments
        feature   (1, :) char = 'input_resistance'
        structure (1, :) char = 'cerebrum'
        opts.human_variant (1, :) char = 'fixdepth'   % 'fixdepth' (main) or an infant_*_fixdepth model
        opts.mouse_variant (1, :) char = 'fixdepth'
        opts.youngest_human_age (1, 1) double = NaN   % NaN: youngest age of the human curve
        opts.matlab_out (1, :) char = ''
    end

    MIN_POINTS    = 3;     % fewest rising-portion points per curve for the time warping
    DAYS_PER_YEAR = 365;   % converts the human-years-per-mouse-day slope to human days

    here = fileparts(mfilename('fullpath'));
    addpath(here);
    out_dir = opts.matlab_out;
    if isempty(out_dir); out_dir = fullfile(fileparts(here), 'matlab_out'); end

    % normalized fixdepth curves are at matlab_out/<species>_<feature>_<variant>_norm.mat
    H = load_norm(out_dir, sprintf('human_%s_%s_norm.mat', feature, opts.human_variant));
    M = load_norm(out_dir, sprintf('mouse_%s_%s_norm.mat', feature, opts.mouse_variant));

    yha = opts.youngest_human_age;
    if isnan(yha); yha = min(H.age); end
    eq_mouse_age = convertBrainAge(yha, 'human', structure);
    fprintf('[dtw] %s | human=%s vs mouse=%s | structure=%s | youngest human %.3f yr <-> mouse %.2f d\n', ...
            feature, opts.human_variant, opts.mouse_variant, structure, yha, eq_mouse_age);

    [Hc, Hage, Hok] = renorm_replicates(H.norm_mtx, H.age, yha);
    [Mc, Mage, Mok] = renorm_replicates(M.norm_mtx, M.age, eq_mouse_age);
    % replicates excluded by the plateau rule drop out of their pair
    if isfield(H, 'excluded'); Hok = Hok & ~H.excluded(:); end
    if isfield(M, 'excluded'); Mok = Mok & ~M.excluded(:); end
    nH = size(H.norm_mtx, 1); nM = size(M.norm_mtx, 1); B = min(nH, nM);
    fprintf('[dtw] human %d reps (%d renorm-ok), mouse %d reps (%d ok) -> %d linear pairs\n', ...
            nH, nnz(Hok), nM, nnz(Mok), B);

    sf = nan(B, 1); dist = nan(B, 1); rsq = nan(B, 1);
    for i = 1:B
        if ~(Hok(i) && Mok(i)); continue; end
        [hn, ha] = trim_at_peak(Hc(i, :), Hage);
        [mn, ma] = trim_at_peak(Mc(i, :), Mage);
        if numel(hn) < MIN_POINTS || numel(mn) < MIN_POINTS; continue; end

        [d, ix, iy] = dtw(hn(:), mn(:));               % align rising portions
        hw = ha(ix); mw = ma(iy);                       % warped age pairs
        X = [mw(:), ones(numel(mw), 1)];
        b = X \ hw(:);                                  % human_yr ~ mouse_day
        yfit = X * b;
        sse = sum((hw(:) - yfit).^2); sst = sum((hw(:) - mean(hw)).^2);

        sf(i)   = b(1) * DAYS_PER_YEAR;                 % human-days per mouse-day
        dist(i) = d;
        rsq(i)  = 1 - sse / sst;

    end

    ok = ~isnan(sf);
    R = struct('feature', feature, 'structure', structure, ...
               'human_variant', opts.human_variant, 'mouse_variant', opts.mouse_variant, ...
               'youngest_human_age', yha, 'eq_mouse_age', eq_mouse_age, ...
               'n_pairs', B, 'n_scaled', nnz(ok), 'sf', sf, 'dist', dist, 'rsq', rsq);
    if any(ok)
        fprintf('[dtw] %d/%d pairs scaled | sf median=%.1f [%.1f, %.1f] human-days/mouse-day | R^2 median=%.3f\n', ...
                nnz(ok), B, median(sf(ok)), prctile(sf(ok), 2.5), prctile(sf(ok), 97.5), median(rsq(ok)));
    else
        warning('dtw_replicates:nopairs', 'no pairs could be aligned');
    end

    if ~isfolder(out_dir); mkdir(out_dir); end
    out_file = fullfile(out_dir, sprintf('dtw_%s_%s_%s.mat', feature, opts.human_variant, structure));
    save(out_file, 'R', '-mat');
    fprintf('[dtw] wrote %s\n', out_file);
end

% ---- local functions ----
function res = load_norm(dir_, fname)
% The normalised curves (res) of a _norm.mat; errors if the file is missing.
    f = fullfile(dir_, fname);
    if ~isfile(f)
        error('dtw_replicates:missing', ...
              'normalized curves not found: %s\nRun developmental_trajectories for this species/feature first.', f);
    end
    S = load(f); res = S.res;
end

function [C, age_out, ok] = renorm_replicates(norm_mtx, age, target_age)
% Re-anchor every replicate (row) at target_age. All successful rows share the same
% length (target_age index : end), so they stack into one matrix; failed rows stay
% NaN with ok=false.
    n = size(norm_mtx, 1);
    ok = false(n, 1); C = []; age_out = [];
    for i = 1:n
        [rc, ao, w] = renormalize_curve_at_age(age, norm_mtx(i, :), target_age);
        if isempty(w)
            if isempty(C); C = nan(n, numel(rc)); age_out = ao(:)'; end
            C(i, :) = rc(:)'; ok(i) = true;
        end
    end
    if isempty(C); C = nan(n, 1); age_out = age(:)'; end
end

function [c, a] = trim_at_peak(curve, age)
% Keep the rising portion up to and including the first point at the plateau (>= 0.999);
% drop the plateau after it.
    PLATEAU_LEVEL = 0.999; % normalised value taken as the plateau

    curve = curve(:)'; age = age(:)';
    pk = find(curve >= PLATEAU_LEVEL, 1);
    if isempty(pk); pk = numel(curve); end
    c = curve(1:pk); a = age(1:pk);
end

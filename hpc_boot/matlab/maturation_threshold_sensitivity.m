function [T, S] = maturation_threshold_sensitivity(opts)
% MATURATION_THRESHOLD_SENSITIVITY  Maturation ages and time-warping scale factors of the 11 peak
% features with the plateau threshold at 2.5, 5 and 10% of the steepest slope (stage 'warp', 'summary', 'all').
%   Reads proc_dir and matlab_out (matlab_out/threshold_<per mille>/ for the other thresholds, made by 'warp').
%   Writes output/maturation_peaks/threshold_sensitivity.csv and threshold_sensitivity_summary.csv.

    arguments
        opts.stage      (1, :) char   = 'all'           % 'warp' | 'summary' | 'all'
        opts.perc       (1, :) double = [0.05 0.025 0.10]   % thresholds; the first is the rule's
        opts.features   cell          = {}             % subset of feature keys ({} = all 11)
        opts.structure  (1, :) char   = 'cerebrum'     % mouse brain structure of the age mapping
        opts.proc_dir   (1, :) char   = ''
        opts.matlab_out (1, :) char   = ''
        opts.out_dir    (1, :) char   = ''
    end

    here = fileparts(mfilename('fullpath')); addpath(here);
    repo = fileparts(fileparts(here));
    proc = opts.proc_dir;   if isempty(proc); proc = fullfile(repo, 'hpc_boot', 'processed_boot_res'); end
    mout = opts.matlab_out; if isempty(mout); mout = fullfile(repo, 'hpc_boot', 'matlab_out'); end
    out  = opts.out_dir;    if isempty(out);  out  = fullfile(repo, 'output', 'maturation_peaks'); end
    o0 = norm_opts('human'); rule_perc = o0.perc_lim;
    assert(opts.perc(1) == rule_perc, 'the first threshold must be the rule''s (%g)', rule_perc);

    F = peak_features();
    if ~isempty(opts.features); F = F(ismember(F(:, 2), opts.features), :); end

    if any(strcmp(opts.stage, {'warp', 'all'}))
        for p = opts.perc(2:end)
            for k = 1:size(F, 1); warp(F(k, :), p, proc, warp_dir(mout, p, rule_perc), opts.structure); end
        end
    end
    if ~any(strcmp(opts.stage, {'summary', 'all'})); T = table(); S = table(); return; end

    % ---- one row per quantity x feature x threshold --------------------------------
    sp = {'human', 'mouse'}; unit = {'years', 'days'};
    rows = {};
    for k = 1:size(F, 1)
        [label, key, variant] = F{k, :};
        for s = 1:2
            C = load_fixdepth_curves(proc, sprintf('%s_%s_%s', sp{s}, key, variant));
            conv = C.converged; cur = C.curves(conv, :);
            if isfield(C, 'ringing'); ring = C.ringing(conv); else; ring = is_ringing(cur); end
            cur = cur(~ring, :); grid_end = max(C.age); n = size(cur, 1);
            for p = opts.perc
                o = namedargs2cell(norm_opts(sp{s}, struct('perc_lim', p)));
                pk = find_plateau(cur, C.age, o{:});
                keep = ~pk.excluded;
                km = km_plateau_stats(pk.adult_ages(keep), grid_end);
                rows(end+1, :) = {[sp{s} '_age'], label, key, variant, unit{s}, p, ...
                    km.p2_5, km.q1, km.median, km.q3, km.p97_5, n, km.n, nnz(pk.excluded), ...
                    nnz(pk.excluded) / n, km.n_censored, grid_end}; %#ok<AGROW>
            end
        end
        for p = opts.perc
            R = load(fullfile(warp_dir(mout, p, rule_perc), ...
                     sprintf('dtw_%s_%s_%s.mat', key, variant, opts.structure)), 'R');
            sf = R.R.sf(isfinite(R.R.sf));
            q = prctile(sf, [2.5 25 50 75 97.5]);
            rows(end+1, :) = {'scale_factor', label, key, variant, 'human days per mouse day', p, ...
                q(1), q(2), q(3), q(4), q(5), numel(R.R.sf), numel(sf), NaN, NaN, NaN, NaN}; %#ok<AGROW>
        end
    end
    T = cell2table(rows, 'VariableNames', {'quantity', 'feature', 'feature_key', 'variant', 'unit', ...
        'perc_lim', 'p2_5', 'q1', 'median', 'q3', 'p97_5', 'n_total', 'n_used', 'n_excluded', ...
        'excluded_frac', 'n_censored', 'grid_end'});
    if ~isfolder(out); mkdir(out); end
    write_stats_csv(T, fullfile(out, 'threshold_sensitivity.csv'));

    % ---- change of each median from the rule's threshold, range over features ------
    % A feature enters a comparison only if its median is reached at both thresholds.
    qs = {'human_age', 'mouse_age', 'scale_factor'};
    srows = {};
    for i = 1:numel(qs)
        t = T(strcmp(T.quantity, qs{i}), :);
        v0 = t.median(t.perc_lim == rule_perc);
        names = t.feature(t.perc_lim == rule_perc);
        for p = opts.perc(2:end)
            v = t.median(t.perc_lim == p);
            d = 100 * (v - v0) ./ v0; ok = ~isnan(d);
            [~, im] = max(abs(d .* ok));
            srows(end+1, :) = {qs{i}, 100 * rule_perc, 100 * p, nnz(ok), min(d(ok)), max(d(ok)), ...
                median(abs(d(ok))), names{im}, d(im), v0(im), v(im)}; %#ok<AGROW>
        end
    end
    S = cell2table(srows, 'VariableNames', {'quantity', 'from_pct', 'to_pct', 'n_features', ...
        'change_pct_min', 'change_pct_max', 'change_pct_abs_median', ...
        'largest_change_feature', 'largest_change_pct', 'largest_change_from', 'largest_change_to'});
    write_stats_csv(S, fullfile(out, 'threshold_sensitivity_summary.csv'));
    fprintf('[threshold] wrote %s\n', fullfile(out, 'threshold_sensitivity.csv'));
end

% ---- local functions ----
function d = warp_dir(mout, p, rule_perc)
% Warping results of the rule live in matlab_out; those of another threshold in a subfolder.
    if p == rule_perc; d = mout; else; d = fullfile(mout, sprintf('threshold_%03d', round(1000 * p))); end
end

function warp(f, p, proc, out, structure)
% Normalised trajectories of both species at threshold p, then replicate time warping.
    [~, key, variant] = f{:};
    if ~isfolder(out); mkdir(out); end
    for s = {'human', 'mouse'}
        developmental_trajectories(proc, sprintf('%s_%s_%s', s{1}, key, variant), key, ...
            'setting', struct('perc_lim', p), 'out_dir', out);
    end
    dtw_replicates(key, structure, 'human_variant', variant, 'mouse_variant', variant, 'matlab_out', out);
    for s = {'human', 'mouse'}
        delete(fullfile(out, sprintf('%s_%s_%s_norm.mat', s{1}, key, variant)));
    end
end

function F = peak_features()
% The 11 features with a maturation peak: {label, key, fixed-depth variant}.
    F = {
        'Base Vm',          'basevm',           'fixdepth'
        'Input resistance', 'input_resistance', 'fixdepth'
        'Tau',              'tau',              'fixdepth'
        'Rheobase',         'rheobase',         'fixdepth'
        'Chronaxie',        'chronaxie',        'fixdepth'
        'AP stability',     'ap_stability',     'fixdepth'
        'Threshold',        'threshold',        'ap1_fixdepth'
        'Amplitude',        'amplitude',        'ap1_fixdepth'
        'Halfwidth',        'halfwidth',        'ap1_fixdepth'
        'MaxDvdt',          'maxdvdt',          'ap1_fixdepth'
        'MinDvdt',          'mindvdt',          'ap1_fixdepth'
    };
end

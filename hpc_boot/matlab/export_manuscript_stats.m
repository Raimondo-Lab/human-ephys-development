function export_manuscript_stats(opts)
% EXPORT_MANUSCRIPT_STATS  Writes the summary tables of the DTW scale factor and the maturation-peak age.
%   export_manuscript_stats(Name=Value): output/dtw/dtw_developmental_scaling_<structure>.csv (sf and
%   sf/brainvol_sf: median, IQR, 2.5 and 97.5 percentiles; sig_both) and output/maturation_peaks/
%   maturation_peak_age.csv (Kaplan-Meier quantiles of the peak age; NaN where not reached).

    arguments
        opts.structure   (1, :) char    = 'cerebrum'
        opts.brainvol_sf (1, 1) double  = brainvol_scale_factor()
        opts.matlab_out  (1, :) char    = ''
        opts.out_root    (1, :) char    = ''
        opts.sig_csv     (1, :) char    = ''
        opts.sig_alpha   (1, 1) double  = 0.05
        opts.save        (1, 1) logical = true
    end

    here = fileparts(mfilename('fullpath')); addpath(here);
    repo = fileparts(fileparts(here));
    matlab_out = opts.matlab_out; if isempty(matlab_out); matlab_out = fullfile(repo, 'hpc_boot', 'matlab_out'); end
    out_root   = opts.out_root;   if isempty(out_root);   out_root   = fullfile(repo, 'output'); end
    sig_csv    = opts.sig_csv;    if isempty(sig_csv);    sig_csv    = fullfile(repo, 'output', 'age_effect_wald_tests.csv'); end

    % {label, feature, variant}; AP-waveform features use the first-AP fixdepth curve
    FEATURES = {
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
    nF = size(FEATURES, 1);

    sig = load_sig_both(sig_csv, opts.sig_alpha);   % containers.Map feature-key -> logical

    % ---- DTW developmental scale factor ----
    fprintf('==== DTW developmental scale factor (%s, brainvol sf=%g) ====\n', opts.structure, opts.brainvol_sf);
    D = struct('feature', {}, 'feature_key', {}, 'variant', {}, 'ap1_only', {}, 'n_pairs', {}, ...
               'sig_both', {}, 'sf_median', {}, 'sf_q1', {}, 'sf_q3', {}, 'sf_p2_5', {}, 'sf_p97_5', {});
    missing = {};
    for k = 1:nF
        label = FEATURES{k,1}; feat = FEATURES{k,2}; variant = FEATURES{k,3};
        s = dtw_sf_stats(matlab_out, feat, variant, opts.structure);
        if ~s.ok; missing{end+1} = feat; continue; end %#ok<AGROW>
        sb = false; if isKey(sig, feat); sb = sig(feat); end
        D(end+1) = struct('feature', label, 'feature_key', feat, 'variant', variant, ...
            'ap1_only', strcmp(variant, 'ap1_fixdepth'), 'n_pairs', s.nrep, 'sig_both', sb, ...
            'sf_median', s.med, 'sf_q1', s.q1, 'sf_q3', s.q3, 'sf_p2_5', s.lo, 'sf_p97_5', s.hi); %#ok<AGROW>
    end
    if ~isempty(missing); fprintf('[export] DTW: no dtw_*.mat for: %s\n', strjoin(missing, ', ')); end

    if ~isempty(D)
        [~, ord] = sort([D.sf_median], 'descend'); D = D(ord);   % largest sf first
        Td = struct2table(D);
        bs = opts.brainvol_sf;
        Td.coef_median = Td.sf_median / bs; Td.coef_q1 = Td.sf_q1 / bs; Td.coef_q3 = Td.sf_q3 / bs;
        Td.coef_p2_5 = Td.sf_p2_5 / bs;     Td.coef_p97_5 = Td.sf_p97_5 / bs;
        Td.brainvol_sf = repmat(bs, height(Td), 1);
        for i = 1:height(Td)
            fprintf('[dtw] %-16s sf med=%7.1f IQR[%7.1f,%7.1f] 95%%[%6.1f,%7.1f] | /%g coef=%.2f n=%d%s\n', ...
                Td.feature{i}, Td.sf_median(i), Td.sf_q1(i), Td.sf_q3(i), Td.sf_p2_5(i), Td.sf_p97_5(i), ...
                bs, Td.coef_median(i), Td.n_pairs(i), tern(Td.sig_both(i), '', '  (n.s. one species)'));
        end
        if opts.save
            dtw_dir = fullfile(out_root, 'dtw'); if ~isfolder(dtw_dir); mkdir(dtw_dir); end
            f = fullfile(dtw_dir, sprintf('dtw_developmental_scaling_%s.csv', opts.structure));
            write_stats_csv(Td, f); fprintf('[export] wrote %s\n', f);
        end
    end

    % ---- maturation-peak age ----
    fprintf('\n==== maturation-peak (adult-plateau) age ====\n');
    SPECIES = {'human', 'years'; 'mouse', 'days'};
    P = struct('feature', {}, 'feature_key', {}, 'species', {}, 'variant', {}, 'age_unit', {}, ...
               'age_median', {}, 'age_q1', {}, 'age_q3', {}, 'age_p2_5', {}, 'age_p97_5', {}, ...
               'grid_end', {}, 'n_rep', {}, 'n_censored', {}, 'peak_found_frac', {}, 'n_excluded', {});
    missing2 = {};
    for k = 1:nF
        label = FEATURES{k,1}; feat = FEATURES{k,2}; variant = FEATURES{k,3};
        for sp = 1:size(SPECIES, 1)
            species = SPECIES{sp,1}; unit = SPECIES{sp,2};
            a = plateau_stats(matlab_out, species, feat, variant);
            if ~a.ok; missing2{end+1} = sprintf('%s/%s', species, feat); continue; end %#ok<AGROW>
            P(end+1) = struct('feature', label, 'feature_key', feat, 'species', species, ...
                'variant', variant, 'age_unit', unit, ...
                'age_median', a.age_med, 'age_q1', a.age_q1, 'age_q3', a.age_q3, 'age_p2_5', a.age_p025, 'age_p97_5', a.age_p975, ...
                'grid_end', a.amax, 'n_rep', a.nrep, 'n_censored', a.ncens, 'peak_found_frac', a.peakfrac, 'n_excluded', a.nexcl); %#ok<AGROW>
            fprintf('[peak] %-16s %-5s med=%s IQR[%s,%s] 95%%[%s,%s] %s (grid<=%.4g, %d/%d cens)\n', ...
                label, species, g(a.age_med), g(a.age_q1), g(a.age_q3), g(a.age_p025), g(a.age_p975), unit, a.amax, a.ncens, a.nrep);
        end
    end
    if ~isempty(missing2); fprintf('[export] peaks: no *_norm.mat for: %s\n', strjoin(missing2, ', ')); end

    if ~isempty(P) && opts.save
        Tp = struct2table(P);
        mat_dir = fullfile(out_root, 'maturation_peaks'); if ~isfolder(mat_dir); mkdir(mat_dir); end
        f = fullfile(mat_dir, 'maturation_peak_age.csv');
        write_stats_csv(Tp, f); fprintf('[export] wrote %s\n', f);
    end
end

% ---- local functions ----
function m = load_sig_both(sig_csv, alpha)
% Map feature key -> true when the age effect has p < alpha in both species.
    m = containers.Map('KeyType', 'char', 'ValueType', 'logical');
    if ~isfile(sig_csv); return; end
    T = readtable(sig_csv, 'TextType', 'char');
    feats = unique(T.feature);
    for i = 1:numel(feats)
        f = feats{i};
        ph = T.wald_p(strcmpi(T.species, 'Human') & strcmp(T.feature, f));
        pm = T.wald_p(strcmpi(T.species, 'Mouse') & strcmp(T.feature, f));
        m(f) = ~isempty(ph) && ~isempty(pm) && all(isfinite([ph; pm])) && all([ph; pm] < alpha);
    end
end

function s = tern(c, a, b); if c; s = a; else; s = b; end; end
function s = g(v); if isnan(v); s = '>grid_end'; else; s = sprintf('%.4g', v); end; end

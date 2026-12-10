function T = infant_model_peak_age_table(opts)
% INFANT_MODEL_PEAK_AGE_TABLE  Maturation-peak age of each human infant-extension model, from the _norm.mat.
%   T = infant_model_peak_age_table(Name=Value): per feature and model, the Kaplan-Meier median, IQR,
%   2.5 and 97.5 percentiles, earliest peak, grid end, and replicate, censored and excluded counts.
%   Writes output/maturation_peaks/infant_model_peak_age.csv unless save=false.
    arguments
        opts.matlab_out (1, :) char    = ''
        opts.out_dir    (1, :) char    = ''
        opts.save       (1, 1) logical = true
    end
    here = fileparts(mfilename('fullpath')); addpath(here);
    repo = fileparts(fileparts(here));
    mo = opts.matlab_out; if isempty(mo); mo = fullfile(repo, 'hpc_boot', 'matlab_out'); end
    od = opts.out_dir;    if isempty(od); od = fullfile(repo, 'output', 'maturation_peaks'); end

    FEATS = {'basevm', 'input_resistance', 'tau', 'rheobase'};
    VAR   = {'fixdepth', 'main'; 'infant_ns2_fixdepth', 'df2'
             'infant_ns3_fixdepth', 'df3'; 'infant_gamlss_df5_fixdepth', 'gamlss'};

    rows = {}; missing = {};
    for i = 1:numel(FEATS)
        f = FEATS{i};
        for v = 1:size(VAR, 1)
            variant = VAR{v, 1}; model = VAR{v, 2};
            p = fullfile(mo, sprintf('human_%s_%s_norm.mat', f, variant));
            if ~isfile(p); missing{end+1} = sprintf('%s/%s', f, variant); continue; end %#ok<AGROW>
            S = load(p); res = plateau_kept(S.res); km = res.km;
            pk = res.adult_ages(:); found = logical(res.peak_found(:));
            rows{end+1} = struct( ...
                'feature', string(f), 'variant', string(variant), 'model', string(model), ...
                'km_median', km.median, 'km_q1', km.q1, 'km_q3', km.q3, ...
                'km_p2_5',  km_cross(km.x, km.f, 0.975), ...
                'km_p97_5', km_cross(km.x, km.f, 0.025), ...
                'min_peak', min(pk(found)), 'grid_end', max(res.age), ...
                'n_rep', numel(pk), 'n_censored', sum(~found), 'n_excluded', res.n_excluded); %#ok<AGROW>
            fprintf('[peakage] %-18s %-28s median=%.4f  n=%d  censored=%d\n', ...
                    f, variant, km.median, numel(pk), sum(~found));
        end
    end
    if isempty(rows); error('infant_model_peak_age_table:none', 'no norm.mat found in %s', mo); end
    T = struct2table([rows{:}]);
    if ~isempty(missing); fprintf(2, '[peakage] MISSING norm.mat: %s\n', strjoin(missing, ', ')); end
    if opts.save
        if ~isfolder(od); mkdir(od); end
        write_stats_csv(T, fullfile(od, 'infant_model_peak_age.csv'));
        fprintf('[peakage] wrote %s\n', fullfile(od, 'infant_model_peak_age.csv'));
    end
end


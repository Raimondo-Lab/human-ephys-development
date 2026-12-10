function S = dtw_infant_model_stats(structure, opts)
% DTW_INFANT_MODEL_STATS  DTW scaling factor and coefficient per human fit model of a feature.
%   S = dtw_infant_model_stats(structure, Name=Value): main vs infant df2, df3, gamlss df5; per feature
%   and model, the median, quartiles and 95% interval of the scale factor and the coefficient.
%   Writes output/dtw/dtw_infant_scaling_stats_<structure>.csv.

    arguments
        structure (1, :) char = 'cerebrum'
        opts.brainvol_sf (1, 1) double  = brainvol_scale_factor()
        opts.matlab_out  (1, :) char    = ''
        opts.csv_dir     (1, :) char    = ''
        opts.save        (1, 1) logical = true
    end

    MIN_PAIRS = 3;         % fewest finite replicate pairs for a model's statistics
    CI_PCT = [2.5 97.5];   % percentiles of the 95% interval

    here = fileparts(mfilename('fullpath')); addpath(here);
    repo = fileparts(fileparts(here));
    matlab_out = opts.matlab_out; if isempty(matlab_out); matlab_out = fullfile(repo, 'hpc_boot', 'matlab_out'); end
    csv_dir    = opts.csv_dir;    if isempty(csv_dir);    csv_dir    = fullfile(repo, 'output', 'dtw'); end
    bsf = opts.brainvol_sf;

    FEATURES = {
        'Base Vm',          'basevm'
        'Input resistance', 'input_resistance'
        'Tau',              'tau'
        'Rheobase',         'rheobase'
    };
    VARIANTS = {
        'main',       'fixdepth'
        'df2',        'infant_ns2_fixdepth'
        'df3',        'infant_ns3_fixdepth'
        'gamlss df5', 'infant_gamlss_df5_fixdepth'
    };
    nf = size(FEATURES, 1); nv = size(VARIANTS, 1);

    % box statistics per feature x model, over the finite replicate pairs: median, IQR, 2.5 and
    % 97.5 percentiles of the scale factor; the coefficient is the scale factor / bsf
    brows = {};
    for fi = 1:nf
        for vi = 1:nv
            sf = load_sf(matlab_out, FEATURES{fi, 2}, VARIANTS{vi, 2}, structure);
            st = [NaN NaN NaN NaN NaN];
            if numel(sf) >= MIN_PAIRS
                st = [median(sf), prctile(sf, 25), prctile(sf, 75), prctile(sf, CI_PCT(1)), prctile(sf, CI_PCT(2))];
            end
            brows(end+1, :) = {FEATURES{fi, 2}, FEATURES{fi, 1}, VARIANTS{vi, 1}, VARIANTS{vi, 2}, ...
                               numel(sf), st(1), st(2), st(3), st(4), st(5), ...
                               st(1) / bsf, st(2) / bsf, st(3) / bsf}; %#ok<AGROW>
        end
    end
    S = cell2table(brows, 'VariableNames', {'feature', 'feature_label', 'model', 'variant', 'n_pairs', ...
        'sf_median', 'sf_q1', 'sf_q3', 'sf_p2_5', 'sf_p97_5', 'coef_median', 'coef_q1', 'coef_q3'});

    if opts.save
        if ~isfolder(csv_dir); mkdir(csv_dir); end
        csv = fullfile(csv_dir, sprintf('dtw_infant_scaling_stats_%s.csv', structure));
        write_stats_csv(S, csv);
        fprintf('[stat] wrote %s\n', csv);
    end
end

% ---- local functions ----
function sf = load_sf(matlab_out, feature, variant, structure)
% Finite per-replicate scale factors saved by dtw_replicates; [] if the file is absent.
    sf = [];
    f = fullfile(matlab_out, sprintf('dtw_%s_%s_%s.mat', feature, variant, structure));
    if ~isfile(f); return; end
    L = load(f); v = L.R.sf(:); sf = v(isfinite(v));
end

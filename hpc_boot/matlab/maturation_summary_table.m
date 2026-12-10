function T = maturation_summary_table(opts)
% MATURATION_SUMMARY_TABLE  Maturation-peak age and plateau value per feature and species.
%   T = maturation_summary_table(Name=Value): from the _norm.mat files, Kaplan-Meier quantiles of the plateau
%   age and quantiles of the plateau value. Writes <csv_dir>/maturation_summary_table.csv (one row per feature).

    arguments
        opts.matlab_out (1, :) char    = ''
        opts.csv_dir    (1, :) char    = ''
        opts.save       (1, 1) logical = true
    end

    here = fileparts(mfilename('fullpath')); addpath(here);
    repo = fileparts(fileparts(here));
    matlab_out = opts.matlab_out; if isempty(matlab_out); matlab_out = fullfile(repo, 'hpc_boot', 'matlab_out'); end
    csv_dir    = opts.csv_dir;    if isempty(csv_dir);    csv_dir    = fullfile(repo, 'output', 'maturation_peaks'); end

    % {label, feature, variant, value unit}; '' = no unit
    FEATURES = {
        'Base Vm',          'basevm',           'fixdepth',     'mV'
        'Input resistance', 'input_resistance', 'fixdepth',     'MOhm'
        'Tau',              'tau',              'fixdepth',     'ms'
        'Rheobase',         'rheobase',         'fixdepth',     'pA'
        'Chronaxie',        'chronaxie',        'fixdepth',     'ms'
        'AP stability',     'ap_stability',     'fixdepth',     ''
        'Threshold',        'threshold',        'ap1_fixdepth', 'mV'
        'Amplitude',        'amplitude',        'ap1_fixdepth', 'mV'
        'Halfwidth',        'halfwidth',        'ap1_fixdepth', 'ms'
        'MaxDvdt',          'maxdvdt',          'ap1_fixdepth', 'mV/ms'
        'MinDvdt',          'mindvdt',          'ap1_fixdepth', 'mV/ms'
    };
    nF = size(FEATURES, 1);

    rows = {};
    missing_both = {};

    fprintf('==== maturation summary table ====\n');
    for k = 1:nF
        label = FEATURES{k,1}; feat = FEATURES{k,2}; variant = FEATURES{k,3}; unit = FEATURES{k,4};
        sm = plateau_stats(matlab_out, 'mouse', feat, variant);
        sh = plateau_stats(matlab_out, 'human', feat, variant);
        if ~sm.ok && ~sh.ok; missing_both{end+1} = feat; continue; end %#ok<AGROW>

        % NaN in an age column: the Kaplan-Meier survivor never reaches that level within the grid
        r = struct( ...
            'feature', label, 'variant', variant, 'value_unit', unit, ...
            'mouse_age_days_median', sm.age_med, 'mouse_age_days_q1', sm.age_q1, 'mouse_age_days_q3', sm.age_q3, ...
            'mouse_age_days_p2_5', sm.age_p025, 'mouse_age_days_p97_5', sm.age_p975, ...
            'human_age_years_median', sh.age_med, 'human_age_years_q1', sh.age_q1, 'human_age_years_q3', sh.age_q3, ...
            'human_age_years_p2_5', sh.age_p025, 'human_age_years_p97_5', sh.age_p975, ...
            'mouse_value_median', sm.val_med, 'mouse_value_q1', sm.val_q1, 'mouse_value_q3', sm.val_q3, ...
            'mouse_value_p2_5', sm.val_p025, 'mouse_value_p97_5', sm.val_p975, ...
            'human_value_median', sh.val_med, 'human_value_q1', sh.val_q1, 'human_value_q3', sh.val_q3, ...
            'human_value_p2_5', sh.val_p025, 'human_value_p97_5', sh.val_p975, ...
            'mouse_nrep', sm.nrep, 'mouse_ncens', sm.ncens, 'human_nrep', sh.nrep, 'human_ncens', sh.ncens);
        rows{end+1} = r; %#ok<AGROW>

        % console summary: median [IQR]; an age quantile not reached shows as >grid end
        fprintf('[mat-table] %-16s (%s)   median [IQR]\n', label, variant);
        fprintf('            age   : mouse %s d   | human %s yr\n', fmt_age(sm.age_med, sm.age_q1, sm.age_q3, sm.amax), fmt_age(sh.age_med, sh.age_q1, sh.age_q3, sh.amax));
        ut = unit; if isempty(ut); ut = '(orig units)'; end
        fprintf('            value : mouse %s | human %s  [%s]\n', fmt_iqr(sm.val_med, sm.val_q1, sm.val_q3), fmt_iqr(sh.val_med, sh.val_q1, sh.val_q3), ut);
        fprintf('            n     : mouse %d (%d cens) | human %d (%d cens)\n', sm.nrep, sm.ncens, sh.nrep, sh.ncens);
    end

    if isempty(rows)
        fprintf(2, '[mat-table] no feature *_norm.mat files in %s -- run run_analysis(stage = ''feature'') first; nothing to tabulate\n', matlab_out);
        T = table();
        return;
    end
    if ~isempty(missing_both)
        fprintf('[mat-table] not yet processed for either species (run run_analysis(stage = ''feature'') first): %s\n', strjoin(missing_both, ', '));
    end

    T = struct2table([rows{:}]);

    if opts.save
        if ~isfolder(csv_dir); mkdir(csv_dir); end
        wide_csv = fullfile(csv_dir, 'maturation_summary_table.csv');
        write_stats_csv(T, wide_csv);
        fprintf('[mat-table] wrote %s\n', wide_csv);
    end

end

% ---- local functions ----
function s = fmt_iqr(med, q1, q3); s = sprintf('%.4g [%.4g, %.4g]', med, q1, q3); end

function s = fmt_age(med, q1, q3, amax)
% median [q1, q3] of a Kaplan-Meier age; a quantile not reached shows as ">grid end".
    s = sprintf('%s [%s, %s]', age_g(med, amax), age_g(q1, amax), age_g(q3, amax));
end

function t = age_g(v, amax)
    if isnan(v); t = sprintf('>%.4g', amax); else; t = sprintf('%.4g', v); end
end

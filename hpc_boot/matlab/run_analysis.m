function run_analysis(opts)
% RUN_ANALYSIS  The MATLAB analysis, from the processed bootstrap results to the reported tables.
%   run_analysis(stage = 'all' | 'feature' | 'summary', features = {...}): per feature, maturation peaks
%   and time warping; then the summary tables (with the allometry), which need
%   output/age_effect_wald_tests.csv (hpc_boot/rcode/age_effect_wald.R). Reads proc_dir; writes
%   hpc_boot/matlab_out and output/.

    arguments
        opts.stage     (1, :) char = 'all'
        opts.features  (1, :) cell = {'amplitude', 'ap_stability', 'basevm', 'chronaxie', 'halfwidth', ...
                                      'input_resistance', 'maxdvdt', 'mindvdt', 'rheobase', 'sag_ratio', ...
                                      'tau', 'threshold'}
        opts.structure (1, :) char = 'cerebrum'
        opts.proc_dir  (1, :) char = ''
    end

    here = fileparts(mfilename('fullpath')); addpath(here);
    repo = fileparts(fileparts(here));
    proc = opts.proc_dir; if isempty(proc); proc = fullfile(repo, 'hpc_boot', 'processed_boot_res'); end
    st = opts.structure;

    if any(strcmp(opts.stage, {'all', 'feature'}))
        for k = 1:numel(opts.features)
            analyse_feature(opts.features{k}, st, proc, repo);
        end
    end
    if any(strcmp(opts.stage, {'all', 'summary'}))
        summary_tables(st, proc);
    end
end

% ---- local functions ----
function analyse_feature(feature, st, proc, repo)
% Maturation peaks and normalisation, and time warping, of one feature.
    INFANT_DTW = {'infant_ns2_fixdepth', 'infant_ns3_fixdepth', 'infant_gamlss_df5_fixdepth'};
    FLAT = {'mouse_sag_ratio'};                       % no change with age: no normalised trajectory

    vn = feature; if contains(feature, 'sag'); vn = 'sag'; end    % 'sag' switches off peak finding
    hv = discover(proc, 'human', feature, repo);
    mv = discover(proc, 'mouse', feature, repo);
    mainvar = 'fixdepth';                             % AP-waveform features: first AP only
    if ~any(strcmp([hv mv], 'fixdepth')) && any(strcmp([hv mv], 'ap1_fixdepth')); mainvar = 'ap1_fixdepth'; end
    fprintf('==== %s | main variant %s ====\n', feature, mainvar);

    % 1. maturation peak and normalisation
    for i = 1:numel(hv); developmental_trajectories(proc, sprintf('human_%s_%s', feature, hv{i}), vn); end
    for i = 1:numel(mv)
        stub = sprintf('mouse_%s_%s', feature, mv{i});
        if any(startsWith(stub, strcat(FLAT, '_'))); fprintf('[run_analysis] %s: no normalised trajectory\n', stub); continue; end
        developmental_trajectories(proc, stub, vn);
    end

    % 2. time warping
    if any(strcmp(hv, mainvar)) && any(strcmp(mv, mainvar)) && ~strcmp(vn, 'sag')
        dtw_replicates(feature, st, 'human_variant', mainvar, 'mouse_variant', mainvar);
        for v = intersect(INFANT_DTW, hv, 'stable')
            dtw_replicates(feature, st, 'human_variant', v{1});
        end
    end
end

function summary_tables(st, proc)
% The summary tables, in dependency order; the allometry mixed models read the observed cells
% and the maturation peaks of the feature stage.
    fprintf('==== summary tables ====\n');
    brainvol_dtw('TCV', st);
    allometry_lmm_compare('proc_dir', proc);
    allometry_lmm_infant('proc_dir', proc);
    maturation_summary_table();
    export_manuscript_stats('structure', st);
    infant_model_peak_age_table();
    dtw_infant_model_stats(st);
    export_age_equivalence('proc_dir', proc);
end

function v = discover(proc, species, feature, repo)
% Fixed-depth variants present for a species and feature, from <species>_<feature>_<variant>_curves.csv.
% Features whose names extend this one (mindvdt_ratio for mindvdt) share the prefix and are left out.
    d = dir(fullfile(proc, sprintf('%s_%s_*fixdepth_curves.csv', species, feature)));
    pat = sprintf('^%s_%s_(.+)_curves\\.csv$', regexptranslate('escape', species), regexptranslate('escape', feature));
    longer = dir(fullfile(repo, 'models', [feature '_*']));
    longer = {longer([longer.isdir]).name};
    v = {};
    for i = 1:numel(d)
        t = regexp(d(i).name, pat, 'tokens', 'once');
        if isempty(t); continue; end
        if ~isempty(longer) && any(startsWith([feature '_' t{1}], strcat(longer, '_'))); continue; end
        v{end+1} = t{1}; %#ok<AGROW>
    end
end

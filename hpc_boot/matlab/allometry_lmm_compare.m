function T = allometry_lmm_compare(opts)
% ALLOMETRY_LMM_COMPARE  Allometric slope from a mixed model on the observed cells, human vs mouse.
%   T = allometry_lmm_compare(Name=Value): per feature and species, fitlme of log10(feature) ~
%   log10(brain volume) [+ soma depth, human] + (1|subject): alpha, 95% CI, marginal R2, Wald p.
%   Writes output/allometry/allometry_lmm_<structure>.csv.

    arguments
        opts.structure   (1, :) char    = 'cerebrum'
        opts.bvlim_human (1, 1) double  = NaN        % NaN: brain_vol_lim_default('human')
        opts.bvlim_mouse (1, 1) double  = NaN        % NaN: brain_vol_lim_default('mouse')
        opts.proc_dir    (1, :) char    = ''
        opts.matlab_out  (1, :) char    = ''
        opts.out_dir     (1, :) char    = ''
        opts.save        (1, 1) logical = true
    end

    here = fileparts(mfilename('fullpath')); addpath(here);
    repo = fileparts(fileparts(here));
    proc = def(opts.proc_dir,   fullfile(repo, 'hpc_boot', 'processed_boot_res'));
    mo   = def(opts.matlab_out, fullfile(repo, 'hpc_boot', 'matlab_out'));
    od   = def(opts.out_dir,    fullfile(repo, 'output', 'allometry'));
    st = opts.structure;
    if isnan(opts.bvlim_human); opts.bvlim_human = brain_vol_lim_default('human'); end
    if isnan(opts.bvlim_mouse); opts.bvlim_mouse = brain_vol_lim_default('mouse'); end

    F = {
        'Base V_m',         'basevm',           'fixdepth'
        'Input resistance', 'input_resistance', 'fixdepth'
        '\tau_m',           'tau',              'fixdepth'
        'Rheobase',         'rheobase',         'fixdepth'
        'Chronaxie',        'chronaxie',        'fixdepth'
        'AP stability',     'ap_stability',     'fixdepth'
        'Threshold',        'threshold',        'ap1_fixdepth'
        'AP amplitude',     'amplitude',        'ap1_fixdepth'
        'AP half-width',    'halfwidth',        'ap1_fixdepth'
        'Max dV/dt',        'maxdvdt',          'ap1_fixdepth'
        'Min dV/dt',        'mindvdt',          'ap1_fixdepth'
    };

    fprintf('==== allometry LMM  log10(feat) ~ log10(BV) + soma_depth + (1|subject)  [%s] ====\n', st);
    rows = {};
    for k = 1:size(F, 1)
        lab = F{k, 1}; feat = F{k, 2}; var = F{k, 3};
        [tr, fl] = read_tf(proc, feat, var);
        H = fit_one(proc, mo, 'human', feat, var, tr, fl, st, opts.bvlim_human);
        M = fit_one(proc, mo, 'mouse', feat, var, tr, fl, st, opts.bvlim_mouse);

        dA = H.alpha - M.alpha; seD = sqrt(H.se^2 + M.se^2);
        p_subj = 2 * (1 - normcdf(abs(dA / seD)));                        % Wald test of the species difference

        rows{end+1} = struct('feature', lab, ...
            'n_h', H.n, 'nsubj_h', H.nsubj, 'n_m', M.n, 'nsubj_m', M.nsubj, ...
            'lmm_alpha_h', H.alpha, 'lmm_h_lo', H.lo, 'lmm_h_hi', H.hi, 'r2m_h', H.r2m, 'depth_h', H.depth_used, ...
            'lmm_alpha_m', M.alpha, 'lmm_m_lo', M.lo, 'lmm_m_hi', M.hi, 'r2m_m', M.r2m, 'depth_m', M.depth_used, ...
            'lmm_dalpha', dA, 'p_subject_lmm', p_subj); %#ok<AGROW>

        fprintf(['%-16s | H a=%+.2f [%+.2f,%+.2f] R2m=%.2f (depth=%d) | ', ...
                 'M a=%+.2f [%+.2f,%+.2f] R2m=%.2f (depth=%d) | dA=%+.2f  p=%.4f  [winH=%.1f winM=%.1f]\n'], ...
                lab, H.alpha, H.lo, H.hi, H.r2m, H.depth_used, ...
                M.alpha, M.lo, M.hi, M.r2m, M.depth_used, dA, p_subj, H.age_lim, M.age_lim);
    end
    T = struct2table([rows{:}]);

    if opts.save
        if ~isfolder(od); mkdir(od); end
        csv = fullfile(od, sprintf('allometry_lmm_%s.csv', st));
        writetable(T, csv);
        fprintf('[lmm] wrote %s\n', csv);
    end
end

% ---- local functions ----
function S = fit_one(proc, mo, species, feat, variant, tr, fl, st, bvlim)
% Mixed-model fit of one feature and species in the growth window.
    stub = sprintf('%s_%s_%s', species, feat, variant);
    cm = read_allom_cells(proc, stub);                    % all observed cells (not only the model's)
    age = cm.age(:);
    y   = phys_transform(cm.obs(:), tr, fl, 0);
    d   = cm.soma_depth; if ~isnumeric(d); d = str2double(string(d)); end; d = d(:);
    subj = string(cm.SubjectSerial);

    % window: youngest cell to min(maturation peak, bvlim brain volume)
    nf = fullfile(mo, [stub '_norm.mat']);
    if ~isfile(nf)
        error('allometry_lmm_compare:missing', ['%s not found: run the feature stage first ' ...
              '(run_analysis(stage = ''feature''))'], nf);
    end
    Sv = load(nf); peak = Sv.res.km.median;
    if isnan(peak); peak = max(age); end          % median not reached: the brain-volume limit bounds the window
    rng_ = [floor(min(age)), ceil(max(age))];
    if strcmpi(species, 'mouse'); [bv, bd] = brainGrowthCurve_mouse(st, rng_, false, false);
    else;                         [bv, bd] = brainGrowthCurve_human(st, rng_, 'Male', false, false); bv = bv * 1000; end
    [bvmax, imx] = max(bv); idx = find(bv(1:imx) <= bvlim * bvmax);
    age_lim = peak; if ~isempty(idx); age_lim = min(peak, bd(idx(end))); end
    S.age_lim = age_lim;

    % soma depth: human only, where it is a model term (depth_coef finite)
    depth_in_model = false;
    if ~strcmpi(species, 'mouse') && ismember('depth_coef', cm.Properties.VariableNames)
        dc = cm.depth_coef; if ~isnumeric(dc); dc = str2double(string(dc)); end
        depth_in_model = any(isfinite(dc));
    end

    valid = age <= age_lim;                        % youngest cell is the lower bound
    logBV = log10(interp1(bd, bv, age(valid)));
    logF  = log10(y(valid));
    dv = d(valid); sv = subj(valid);
    ok = isfinite(logBV) & isfinite(logF);
    logBV = logBV(ok); logF = logF(ok); dv = dv(ok); sv = sv(ok);

    use_depth = depth_in_model && nnz(isfinite(dv)) > 2 && max(dv, [], 'omitnan') > min(dv, [], 'omitnan');
    if use_depth                                   % complete-case on the depth column
        cc = isfinite(dv); logBV = logBV(cc); logF = logF(cc); dv = dv(cc); sv = sv(cc);
    end
    S.n = numel(logF); S.nsubj = numel(unique(sv)); S.depth_used = use_depth;

    if use_depth
        tbl = table(logF, logBV, dv - mean(dv), categorical(sv), 'VariableNames', {'logF', 'logBV', 'depth_c', 'subj'});
        formula = 'logF ~ logBV + depth_c + (1|subj)';
    else
        tbl = table(logF, logBV, categorical(sv), 'VariableNames', {'logF', 'logBV', 'subj'});
        formula = 'logF ~ logBV + (1|subj)';
    end

    ws = warning('off', 'all'); c = onCleanup(@() warning(ws));
    lme = fitlme(tbl, formula);

    C = lme.Coefficients;                          % table: Name, Estimate, SE, Lower, Upper, ...
    i = strcmp(C.Name, 'logBV');
    S.alpha = C.Estimate(i); S.se = C.SE(i); S.lo = C.Lower(i); S.hi = C.Upper(i);

    % Nakagawa marginal R^2
    yhat_f = predict(lme, tbl, 'Conditional', false);   % fixed effects only
    s2f = var(yhat_f);
    [psi, s2e] = covarianceParameters(lme);             % psi{1} = subject var, s2e = residual var
    s2u = 0; if ~isempty(psi); s2u = psi{1}(1); end
    tot = s2f + s2u + s2e;
    S.r2m = s2f / tot;
end

function [tr, fl] = read_tf(proc, feat, var)
% Transform of the fit, from the sidecar the R processing writes, and whether the feature is
% negative-valued (log10 is then taken of the magnitude). Stops when either input is missing.
    tr = 'exp'; fl = false;
    bf = fullfile(proc, sprintf('%s_backtransform.csv', feat));
    if ~isfile(bf)
        error('allometry_lmm_compare:missing', ['%s not found: process the bootstrap results first ' ...
              '(hpc_boot/rcode/process_boot_res.R)'], bf);
    end
    B = readtable(bf);
    if ismember('transform', B.Properties.VariableNames); tr = char(strtrim(string(B.transform(1)))); end
    f = fullfile(proc, sprintf('human_%s_%s.csv', feat, var));
    if ~isfile(f); f = fullfile(proc, sprintf('mouse_%s_%s.csv', feat, var)); end
    if ~isfile(f)
        error('allometry_lmm_compare:missing', 'no processed %s_%s curves in %s', feat, var, proc);
    end
    T = readtable(f);
    fl = ismember('mean_means_orig', T.Properties.VariableNames) && median(T.mean_means_orig, 'omitnan') < 0;
end

function d = def(d, fb); if isempty(d); d = fb; end; end

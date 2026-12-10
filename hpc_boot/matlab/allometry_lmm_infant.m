function T = allometry_lmm_infant(opts)
% ALLOMETRY_LMM_INFANT  Allometry mixed model of the human cells with and without the infant cells.
%   T = allometry_lmm_infant(Name=Value): per feature with an infant extension, fits human main cells and
%   main plus infant cells (with soma depth) and mouse (without), and Wald-tests each human slope vs mouse.
%   Writes output/allometry/allometry_lmm_infant_extension_<structure>.csv (fixed decimals).

    arguments
        opts.structure   (1, :) char    = 'cerebrum'
        opts.bvlim_human (1, 1) double  = NaN
        opts.bvlim_mouse (1, 1) double  = NaN
        opts.proc_dir    (1, :) char    = ''
        opts.matlab_out  (1, :) char    = ''
        opts.infant_dir  (1, :) char    = ''
        opts.out_dir     (1, :) char    = ''
        opts.save        (1, 1) logical = true
    end

    here = fileparts(mfilename('fullpath')); addpath(here);
    repo = fileparts(fileparts(here));
    proc = def(opts.proc_dir,   fullfile(repo, 'hpc_boot', 'processed_boot_res'));
    mo   = def(opts.matlab_out, fullfile(repo, 'hpc_boot', 'matlab_out'));
    idir = def(opts.infant_dir, fullfile(repo, 'output', 'allometry_cells_infant'));
    od   = def(opts.out_dir,    fullfile(repo, 'output', 'allometry'));
    st = opts.structure;
    if isnan(opts.bvlim_human); opts.bvlim_human = brain_vol_lim_default('human'); end
    if isnan(opts.bvlim_mouse); opts.bvlim_mouse = brain_vol_lim_default('mouse'); end

    % features with a human infant extension
    F = {
        'Base V_m',         'basevm'
        'Input resistance', 'input_resistance'
        '\tau_m',           'tau'
        'Rheobase',         'rheobase'
    };

    fprintf(['==== allometry LMM, infant extension [%s]  log10(feat) ~ log10(BV) + soma_depth + (1|subj)\n' ...
             '     human window = %.1f%% BV (depth in model) | mouse window = %.1f%% BV (no depth) ====\n'], ...
            st, 100 * opts.bvlim_human, 100 * opts.bvlim_mouse);

    rows = {};
    for k = 1:size(F, 1)
        lab = F{k, 1}; feat = F{k, 2};
        [tr, fl] = read_tf(proc, feat, 'fixdepth');
        E = read_infant(idir, feat);                                   % the extra infant cells only

        M  = fit_lmm(proc, mo, 'mouse', feat, tr, fl, st, opts.bvlim_mouse, false, []);
        Hm = fit_lmm(proc, mo, 'human', feat, tr, fl, st, opts.bvlim_human, true,  []);
        Hi = fit_lmm(proc, mo, 'human', feat, tr, fl, st, opts.bvlim_human, true,  E);

        p_main = wald_p(Hm, M);
        p_inf  = wald_p(Hi, M);

        rows{end+1} = struct('feature', lab, 'key', feat, ...
            'n_mouse', M.n, 'nsubj_mouse', M.nsubj, 'n_human_main', Hm.n, 'nsubj_human_main', Hm.nsubj, ...
            'n_human_inf', Hi.n, 'n_infant_added', Hi.n - Hm.n, 'nsubj_human_inf', Hi.nsubj, ...
            'human_main_alpha', Hm.a, 'human_main_lo', Hm.lo, 'human_main_hi', Hm.hi, 'human_main_r2m', Hm.r2m, ...
            'human_inf_alpha',  Hi.a, 'human_inf_lo',  Hi.lo, 'human_inf_hi',  Hi.hi, 'human_inf_r2m',  Hi.r2m, ...
            'mouse_alpha', M.a, 'mouse_lo', M.lo, 'mouse_hi', M.hi, 'mouse_r2m', M.r2m, ...
            'd_alpha_infant', Hi.a - Hm.a, 'd_r2m_infant', Hi.r2m - Hm.r2m, ...
            'ratio_mouse_over_human_main', abs(M.a) / abs(Hm.a), 'ratio_mouse_over_human_inf', abs(M.a) / abs(Hi.a), ...
            'p_main_vs_mouse', p_main, 'p_inf_vs_mouse', p_inf, ...
            'age_lim_human', Hm.age_lim, 'age_lim_mouse', M.age_lim); %#ok<AGROW>

        fprintf(['%-16s | H main a=%+.3f [%+.3f,%+.3f] R2=%.3f (n=%d)  ->  +inf a=%+.3f [%+.3f,%+.3f] R2=%.3f (n=%d, +%d)\n' ...
                 '%18s| M a=%+.3f [%+.3f,%+.3f] R2=%.3f (n=%d) | p(main vs M)=%.3g  p(+inf vs M)=%.3g\n'], ...
                lab, Hm.a, Hm.lo, Hm.hi, Hm.r2m, Hm.n, Hi.a, Hi.lo, Hi.hi, Hi.r2m, Hi.n, Hi.n - Hm.n, ...
                '', M.a, M.lo, M.hi, M.r2m, M.n, p_main, p_inf);
    end
    T = struct2table([rows{:}]);

    if opts.save
        if ~isfolder(od); mkdir(od); end
        csv = fullfile(od, sprintf('allometry_lmm_infant_extension_%s.csv', st));
        write_fixed(csv, T);
        fprintf('[lmm-infant] wrote %s\n', csv);
    end
end

% ---- local functions ----
function S = fit_lmm(proc, mo, species, feat, tr, fl, st, bvlim, use_depth, E)
% Allometry mixed model, optionally with the extra infant cells E appended.
    stub = sprintf('%s_%s_fixdepth', species, feat);
    cm = read_allom_cells(proc, stub);                                 % all observed cells (not only the model's)
    age  = cm.age(:);
    y    = phys_transform(cm.obs(:), tr, fl, 0);                       % obs is fit-scale
    d    = cm.soma_depth; if ~isnumeric(d); d = str2double(string(d)); end; d = d(:);
    subj = string(cm.SubjectSerial);

    if ~isempty(E)                                                     % infant cells: already physical, depth in mm
        v = E.value(:); if fl; v = -v; end                             % same magnitude convention as phys_transform
        age  = [age;  E.age(:)];
        y    = [y;    v];
        d    = [d;    E.soma_depth(:)];
        subj = [subj; string(E.subject(:))];
    end

    % window: youngest cell -> min(maturation peak, bvlim of adult brain volume)
    peak = NaN; nf = fullfile(mo, [stub '_norm.mat']);
    if isfile(nf); L = load(nf); peak = L.res.km.median; end
    if isnan(peak); peak = max(age); end
    rng_ = [floor(min(age)), ceil(max(age))];
    if strcmpi(species, 'mouse'); [bv, bd] = brainGrowthCurve_mouse(st, rng_, false, false);
    else;                         [bv, bd] = brainGrowthCurve_human(st, rng_, 'Male', false, false); bv = bv * 1000; end
    [bvmax, imx] = max(bv); idx = find(bv(1:imx) <= bvlim * bvmax);
    age_lim = peak; if ~isempty(idx); age_lim = min(peak, bd(idx(end))); end
    S.age_lim = age_lim;

    logBV = log10(interp1(bd, bv, age)); logF = log10(y);
    ok = age <= age_lim & isfinite(logBV) & isfinite(logF);
    if use_depth; ok = ok & isfinite(d); end
    logBV = logBV(ok); logF = logF(ok); dv = d(ok); sv = subj(ok);

    S.n = numel(logF); S.nsubj = numel(unique(sv));
    ws = warning('off', 'all'); c = onCleanup(@() warning(ws)); %#ok<NASGU>
    if use_depth
        tbl = table(logF, logBV, dv - mean(dv), categorical(sv), 'VariableNames', {'logF', 'logBV', 'depth_c', 'subj'});
        lme = fitlme(tbl, 'logF ~ logBV + depth_c + (1|subj)');
    else
        tbl = table(logF, logBV, categorical(sv), 'VariableNames', {'logF', 'logBV', 'subj'});
        lme = fitlme(tbl, 'logF ~ logBV + (1|subj)');
    end
    C = lme.Coefficients; j = strcmp(C.Name, 'logBV');
    S.a = C.Estimate(j); S.se = C.SE(j); S.lo = C.Lower(j); S.hi = C.Upper(j);

    yhat = predict(lme, tbl, 'Conditional', false); s2f = var(yhat);   % Nakagawa marginal R^2
    [psi, s2e] = covarianceParameters(lme);
    s2u = 0; if ~isempty(psi); s2u = psi{1}(1); end
    S.r2m = s2f / (s2f + s2u + s2e);
end

function p = wald_p(A, B)
    p = 2 * (1 - normcdf(abs(A.a - B.a) / sqrt(A.se ^ 2 + B.se ^ 2)));
end

function E = read_infant(idir, feat)
% The extra infant cells only (source "BAR infant" or "Own infant": the rows the export marks as not
% in the core table); [] when the feature has no extension.
    E = [];
    f = fullfile(idir, sprintf('human_%s_allomcells.csv', feat));
    if ~isfile(f); return; end
    T = readtable(f, 'TextType', 'string');
    if ~ismember('source', T.Properties.VariableNames); return; end
    m = ~ismissing(T.source) & contains(T.source, "infant", 'IgnoreCase', true);
    if ~any(m); return; end
    E = T(m, :);
    need = {'age', 'value', 'soma_depth', 'subject'};
    if ~all(ismember(need, E.Properties.VariableNames))
        error('allometry_lmm_infant:cols', ['%s lacks %s -- re-run ' ...
              'hpc_boot/rcode/export_infant_allom_cells.R'], f, strjoin(need, '/'));
    end
end

function [tr, fl] = read_tf(proc, feat, v)
% Transform of the fit, from the sidecar the R processing writes (default exp), and whether the
% feature is negative-valued (log10 is then taken of the magnitude).
    tr = 'exp'; fl = false;
    bf = fullfile(proc, sprintf('%s_backtransform.csv', feat));
    if isfile(bf)
        B = readtable(bf);
        if ismember('transform', B.Properties.VariableNames); tr = char(strtrim(string(B.transform(1)))); end
    end
    f = fullfile(proc, sprintf('human_%s_%s.csv', feat, v));
    if ~isfile(f); f = fullfile(proc, sprintf('mouse_%s_%s.csv', feat, v)); end
    if isfile(f)
        T = readtable(f);
        fl = ismember('mean_means_orig', T.Properties.VariableNames) && median(T.mean_means_orig, 'omitnan') < 0;
    end
end

function write_fixed(csv, T)
% Writes T as CSV in fixed decimals (no scientific notation); p_ columns get 10 decimals.
    vn = T.Properties.VariableNames;
    fid = fopen(csv, 'w'); if fid < 0; warning('allometry_lmm_infant:io', 'cannot write %s', csv); return; end
    fprintf(fid, '%s\n', strjoin(vn, ','));
    for i = 1:height(T)
        s = cell(1, numel(vn));
        for j = 1:numel(vn)
            v = T{i, j}; if iscell(v); v = v{1}; end
            if isnumeric(v)
                if v == round(v) && abs(v) < 1e6; s{j} = sprintf('%d', v);
                elseif startsWith(vn{j}, 'p_');   s{j} = sprintf('%.10f', v);
                else;                             s{j} = sprintf('%.5f', v); end
            else
                s{j} = char(string(v));
            end
        end
        fprintf(fid, '%s\n', strjoin(s, ','));
    end
    fclose(fid);
end

function d = def(d, fb); if isempty(d); d = fb; end; end

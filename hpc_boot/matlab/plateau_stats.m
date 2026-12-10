function st = plateau_stats(matlab_out, species, feature, variant)
% PLATEAU_STATS  Maturation-peak age and plateau value of one feature and variant, from its _norm.mat.
%   st = plateau_stats(matlab_out, species, feature, variant): over the kept replicates, Kaplan-Meier
%   quantiles of the age (NaN if not reached; p2.5 then the youngest peak) and quantiles of the
%   plateau value (vals). ok is false when the file or its KM fit is missing.
    st = struct('ok', false, 'amax', NaN, ...
                'age_med', NaN, 'age_q1', NaN, 'age_q3', NaN, 'age_p025', NaN, 'age_p975', NaN, ...
                'val_med', NaN, 'val_q1', NaN, 'val_q3', NaN, 'val_p025', NaN, 'val_p975', NaN, ...
                'vals', [], 'nrep', 0, 'ncens', 0, 'peakfrac', NaN, 'nexcl', 0);
    nf = fullfile(matlab_out, sprintf('%s_%s_%s_norm.mat', species, feature, variant));
    if ~isfile(nf); return; end
    L = load(nf); res = plateau_kept(L.res);
    if ~isfield(res, 'km'); return; end
    pk   = res.adult_ages(:);
    vals = res.adult_values(:);
    st.amax     = max(res.age);
    st.nrep     = numel(pk);
    st.ncens    = nnz(~logical(res.peak_found(:)));
    st.nexcl    = res.n_excluded;                        % excluded by the rule; not in nrep
    st.peakfrac = nnz(logical(res.peak_found(:))) / max(1, st.nrep);
    st.age_med  = res.km.median;
    st.age_q1   = res.km.q1;
    st.age_q3   = res.km.q3;
    st.age_p025 = km_cross(res.km.x, res.km.f, 0.975);
    st.age_p975 = km_cross(res.km.x, res.km.f, 0.025);
    if isnan(st.age_p025); st.age_p025 = min(pk); end
    v = vals(isfinite(vals));
    st.val_med = median(v);
    qi = prctile(v, [25 75]);    st.val_q1 = qi(1);   st.val_q3 = qi(2);
    qo = prctile(v, [2.5 97.5]); st.val_p025 = qo(1); st.val_p975 = qo(2);
    st.vals = v;
    st.ok = true;
end

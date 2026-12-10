function st = dtw_sf_stats(matlab_out, feature, variant, structure)
% DTW_SF_STATS  Median, quartiles and 2.5/97.5 percentiles of the per-replicate-pair time-warping
% scale factor (finite pairs only), from matlab_out/dtw_<feature>_<variant>_<structure>.mat.
% ok is false when the file is missing or holds fewer than 3 finite pairs.
    MIN_PAIRS = 3;         % fewest finite pairs for the statistics

    st = struct('ok', false, 'med', NaN, 'q1', NaN, 'q3', NaN, 'lo', NaN, 'hi', NaN, 'nrep', 0);
    f = fullfile(matlab_out, sprintf('dtw_%s_%s_%s.mat', feature, variant, structure));
    if ~isfile(f); return; end
    L = load(f); R = L.R;
    sf = R.sf(:); sf = sf(isfinite(sf));
    if numel(sf) < MIN_PAIRS; return; end
    st.med = median(sf); st.q1 = prctile(sf, 25); st.q3 = prctile(sf, 75);
    st.lo  = prctile(sf, 2.5); st.hi = prctile(sf, 97.5);
    st.nrep = numel(sf); st.ok = true;
end

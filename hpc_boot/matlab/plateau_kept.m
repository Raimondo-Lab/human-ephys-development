function res = plateau_kept(res)
% PLATEAU_KEPT  Drops the replicates excluded by the plateau rule from a _norm.mat result.
%   res = plateau_kept(res): removes the excluded rows of the per-replicate arrays (adult_ages,
%   adult_values, peak_found, norm_mtx, ...) and adds n_excluded and n_rule (kept + excluded).
%   Used before counting or summarising replicates; res without .excluded is returned as is.

    n = numel(res.adult_ages);
    res.n_rule = n; res.n_excluded = 0;
    if ~isfield(res, 'excluded') || ~any(res.excluded); return; end
    drop = logical(res.excluded(:));
    assert(numel(drop) == n, 'plateau_kept: .excluded has %d rows, .adult_ages %d', numel(drop), n);
    fn = {'adult_ages', 'adult_values', 'peak_found', 'norm_mtx', 'saddle_rejected', ...
          'first_cand_age', 'search_on_age', 'open_end'};
    for i = 1:numel(fn)
        if isfield(res, fn{i}) && size(res.(fn{i}), 1) == n
            res.(fn{i}) = res.(fn{i})(~drop, :);
        end
    end
    res.excluded   = false(nnz(~drop), 1);
    res.n_excluded = nnz(drop);
end

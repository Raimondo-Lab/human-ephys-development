function km = km_plateau_stats(adult_ages, grid_end)
% KM_PLATEAU_STATS  Kaplan-Meier summary of plateau ages, right-censored at grid_end.
%   km = km_plateau_stats(adult_ages, grid_end): survivor curve (x, f, flo, fup), median, q1, q3, p2_5,
%   p97_5, n, n_censored, censored_frac. A quantile never reached is NaN (later than the age grid),
%   except p2_5, which then is the youngest plateau age.

    adult_ages = adult_ages(:);
    censored   = adult_ages >= grid_end;
    [f, x, flo, fup] = ecdf(adult_ages, 'censoring', censored, 'function', 'survivor');
    km = struct('x', x, 'f', f, 'flo', flo, 'fup', fup, ...
                'median', km_cross(x, f, 0.5), ...
                'q1',     km_cross(x, f, 0.75), ...
                'q3',     km_cross(x, f, 0.25));
    km.p2_5  = km_cross(x, f, 0.975);
    km.p97_5 = km_cross(x, f, 0.025);
    if isnan(km.p2_5); km.p2_5 = min(adult_ages); end
    km.n             = numel(adult_ages);
    km.n_censored    = nnz(censored);
    km.censored_frac = km.n_censored / max(1, km.n);
end


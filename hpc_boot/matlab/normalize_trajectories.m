function res = normalize_trajectories(curves, age, var_name, opts)
% NORMALIZE_TRAJECTORIES  Per-replicate maturation normalisation: 0 at the start value, 1 at the plateau.
%   res = normalize_trajectories(curves, age, var_name, Name=Value): finds the plateau of each row of
%   curves (find_plateau, options as in norm_opts; var_name 'sag' disables it) and rescales the row.
%   res: norm_mtx, adult_ages, adult_values, peak_found, excluded and other plateau fields, km, vals_median.

    arguments
        curves            double
        age               (1, :) double
        var_name          (1, :) char
        opts.perc_lim          (1, 1) double = 0.05
        opts.min_adult_age     (1, 1) double = 12
        opts.direction_ref_age (1, 1) double = 25
    end

    if size(curves, 2) ~= numel(age)
        error('normalize_trajectories:size', ...
            'curves have %d columns but age has %d points', size(curves, 2), numel(age));
    end
    if ~any(age >= opts.min_adult_age)
        error('normalize_trajectories:noadult', ...
            'no ages >= min_adult_age (%.3g) in the grid', opts.min_adult_age);
    end

    args = namedargs2cell(opts);
    pk = find_plateau(curves, age, args{:}, 'disable', strcmp(var_name, 'sag'));

    % min-max normalise each row so the start maps to 0 and the plateau to 1, rising or falling
    norm_mtx = zeros(size(curves));
    for ii = 1:size(curves, 1)
        datai     = curves(ii, :);
        start_val = datai(1);
        adult_val = pk.adult_values(ii);
        if start_val > adult_val
            norm_mtx(ii, :) = (start_val - datai) / (start_val - adult_val);
        else
            norm_mtx(ii, :) = (datai - start_val) / (adult_val - start_val);
        end
    end

    % Kaplan-Meier survivor of plateau ages, right-censored at the grid end, without excluded replicates
    keep = ~pk.excluded;
    km = km_plateau_stats(pk.adult_ages(keep), max(age));

    [vmed, vq, ~] = get_median_stats(pk.adult_values(keep));

    res = struct();
    res.var_name     = var_name;
    res.age          = age;
    res.norm_mtx     = norm_mtx;
    res.adult_ages   = pk.adult_ages;
    res.adult_values = pk.adult_values;
    res.peak_found   = pk.peak_found;
    res.saddle_rejected = pk.rejected;
    res.first_cand_age  = pk.first_cand_age;
    res.search_on_age   = pk.search_on_age;
    res.excluded        = pk.excluded;      % left out of km / vals_median and of the time warping
    res.open_end        = pk.open_end;
    res.km           = km;
    res.vals_median         = vmed;
    res.vals_median_q_lower = vq(1);
    res.vals_median_q_upper = vq(2);
    res.opts         = opts;
end

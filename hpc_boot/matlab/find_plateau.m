function pk = find_plateau(curves, age, opts)
% FIND_PLATEAU  Adult plateau (maturation age) of each replicate trajectory (rows of curves, on age).
%   pk = find_plateau(curves, age, Name=Value): first age from min_adult_age where |slope| < perc_lim x the
%   steepest slope from there on; a curve on the wrong side of its start or against the majority is excluded.
%   pk: adult_idx, adult_ages, adult_values, peak_found, first_cand_age, rejected, search_on_age, excluded.

    arguments
        curves                 double
        age                    (1, :) double
        opts.perc_lim          (1, 1) double  = 0.05
        opts.min_adult_age     (1, 1) double  = 12
        opts.direction_ref_age (1, 1) double  = 25
        opts.disable           (1, 1) logical = false
    end

    if size(curves, 2) ~= numel(age)
        error('find_plateau:size', 'curves have %d columns but age has %d points', ...
              size(curves, 2), numel(age));
    end
    R = size(curves, 1);

    adult_indexes = find(age >= opts.min_adult_age);
    if isempty(adult_indexes)
        error('find_plateau:noadult', 'no ages >= min_adult_age (%.3g) in the grid', opts.min_adult_age);
    end
    A  = adult_indexes(1:end-1);                 % candidate grid positions (slope j -> j+1)
    nA = numel(A);

    ref_idx = find(age <= opts.direction_ref_age, 1, 'last');
    if isempty(ref_idx); ref_idx = numel(age); end

    last_idx   = max(adult_indexes);             % no plateau: the oldest age
    adult_idx  = repmat(last_idx, R, 1);
    peak_found = false(R, 1);
    first_cand = nan(R, 1);
    rejected   = false(R, 1);
    search_on  = nan(R, 1);
    excluded   = false(R, 1);

    if ~opts.disable && nA > 0 && R > 0
        slope_all = abs(diff(curves, 1, 2));     % R x (P-1)
        D = slope_all(:, A);                     % slopes from min_adult_age on
        ref = max(D, [], 2);                     % steepest of them
        below = D < ref * opts.perc_lim;         % R x nA

        vals      = curves(:, A);
        start_val = curves(:, 1);
        end_val   = curves(:, ref_idx);
        up = start_val < end_val; down = start_val > end_val;
        maj_up = nnz(up) >= nnz(down);           % majority direction
        wrong_way = (maj_up & down) | (~maj_up & up);
        up(:) = maj_up; down(:) = ~maj_up;

        % a candidate at the start value lies on neither side and cannot be normalised
        wrong_side = (up & vals < start_val) | (down & vals > start_val) | (vals == start_val);
        acceptable = below & ~wrong_side;

        [has_c, ic] = max(below, [], 2);         % first candidate
        [has_a, ia] = max(acceptable, [], 2);    % first acceptable candidate
        lin = sub2ind([R, nA], (1:R)', ic);
        first_ok = has_c & acceptable(lin);

        age_A = age(A); age_A = age_A(:);
        first_cand(has_c) = age_A(ic(has_c));
        rejected          = has_c & ~first_ok;
        search_on(has_a)  = age_A(ia(has_a));

        peak_found = first_ok;
        adult_idx(first_ok) = A(ic(first_ok));
        excluded = rejected | wrong_way;
    end

    pk = struct();
    pk.adult_idx      = adult_idx;
    pk.adult_ages     = reshape(age(adult_idx), R, 1);
    pk.adult_values   = curves(sub2ind(size(curves), (1:R)', adult_idx));
    pk.peak_found     = peak_found;
    pk.first_cand_age = first_cand;
    pk.rejected       = rejected;
    pk.search_on_age  = search_on;
    pk.excluded       = excluded;
    pk.open_end       = false(R, 1);
    pk.opts           = opts;
end

function [tf, n_turns] = is_ringing(curves, opts)
% IS_RINGING  Flags over-fit "ringing" replicate curves by their number of prominent turning points.
%   [tf, n_turns] = is_ringing(curves, Name=Value): per row of curves (R x P), counts the local maxima
%   and minima with prominence above min_prom x the curve's range; tf is true where n_turns > max_turns.

    arguments
        curves double
        opts.min_prom  (1, 1) double = 0.03         % fraction of the curve's range
        opts.max_turns (1, 1) double = 2
    end

    R = size(curves, 1);
    n_turns = zeros(R, 1);
    for i = 1:R
        c = curves(i, :);
        span = max(c) - min(c);
        if ~(span > 0); continue; end                % flat (or NaN) -> no turns
        p = opts.min_prom * span;
        n_turns(i) = nnz(islocalmax(c, 'MinProminence', p)) + ...
                     nnz(islocalmin(c, 'MinProminence', p));
    end
    tf = n_turns > opts.max_turns;
end

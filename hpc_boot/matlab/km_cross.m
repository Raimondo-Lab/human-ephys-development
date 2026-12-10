function v = km_cross(x, f, level)
% KM_CROSS  First age at which the Kaplan-Meier survivor f(x) drops to or below `level`;
% NaN if it never does.
    idx = find(f <= level, 1, 'first');
    if isempty(idx); v = NaN; else; v = x(idx); end
end

function [median_val, quartiles, ci_median] = get_median_stats(data, nboot)
% GET_MEDIAN_STATS  Median, IQR and a bootstrap 95% CI of the median of a vector.
%   [median_val, quartiles, ci_median] = get_median_stats(data, nboot): quartiles = [25th 75th]
%   percentiles; ci_median = [2.5th 97.5th] percentiles of nboot (default 1000) bootstrap medians.

    if nargin < 2 || isempty(nboot); nboot = 1000; end

    data       = data(:);
    median_val = median(data);
    quartiles  = prctile(data, [25 75]);

    n = numel(data);
    boot_medians = zeros(nboot, 1);
    for i = 1:nboot
        boot_medians(i) = median(data(randi(n, n, 1)));
    end
    ci_median = prctile(boot_medians, [2.5 97.5]);
end

function write_stats_csv(T, csv_file, opts)
% WRITE_STATS_CSV  Writes a table to CSV with every number in fixed decimals (no scientific notation).
%   write_stats_csv(T, csv_file, Name=Value): numeric columns get sig (default 12) significant digits,
%   trailing zeros trimmed; NaN becomes an empty cell (nan_blank, default true), Inf stays "Inf";
%   text, categorical and logical columns pass through.

    arguments
        T                  table
        csv_file    (1, :) char
        opts.sig    (1, 1) double  = 12
        opts.nan_blank (1, 1) logical = true
    end

    for j = 1:width(T)
        c = T.(j);
        if ~isnumeric(c) || islogical(c) || size(c, 2) ~= 1; continue; end
        s = cell(numel(c), 1);
        for i = 1:numel(c)
            s{i} = fixed_str(double(c(i)), opts.sig, opts.nan_blank);
        end
        T.(j) = s;
    end
    writetable(T, csv_file, 'QuoteStrings', false);
end

% ---- local functions ----
function s = fixed_str(v, sig, nan_blank)
% One double -> a plain-decimal string with `sig` significant digits, no exponent.
    MAX_DECIMALS = 340;    % the smallest double is about 1e-324

    if isnan(v)
        if nan_blank; s = ''; else; s = 'NaN'; end
        return;
    end
    if isinf(v);  s = sprintf('%d', v); return; end   % Inf / -Inf
    if v == 0;    s = '0';               return; end

    % decimals needed so that `sig` significant digits survive: for |v| >= 1 the
    % integer part already carries floor(log10)+1 of them; at most MAX_DECIMALS
    d = sig - floor(log10(abs(v))) - 1;
    d = min(max(d, 0), MAX_DECIMALS);
    s = sprintf('%.*f', d, v);
    if contains(s, '.')
        s = regexprep(s, '0+$', '');      % 10000.0000000 -> 10000.
        s = regexprep(s, '\.$', '');      %              -> 10000
    end
    if isempty(s) || strcmp(s, '-'); s = '0'; end
end

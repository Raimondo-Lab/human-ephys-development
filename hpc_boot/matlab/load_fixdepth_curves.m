function S = load_fixdepth_curves(proc_dir, stub)
% LOAD_FIXDEPTH_CURVES  Reads the processed bootstrap output of one fixdepth variant.
%   S = load_fixdepth_curves(proc_dir, stub): from process_boot_res.R, <stub>.csv (age grid, years),
%   <stub>_curves.csv (every fit, original scale) and <stub>_repmeta.csv (per-replicate flags).
%   S: age (1 x P), curves (R x P), converged (pdHess), ringing (if present), replicate, warnings, stub.

    f_summary = fullfile(proc_dir, [stub '.csv']);
    f_curves  = fullfile(proc_dir, [stub '_curves.csv']);
    f_repmeta = fullfile(proc_dir, [stub '_repmeta.csv']);
    for f = {f_summary, f_curves, f_repmeta}
        if ~isfile(f{1}); error('load_fixdepth_curves:missing', 'not found: %s', f{1}); end
    end

    summ   = readtable(f_summary);
    curves = readmatrix(f_curves);          % header row V1..VP is auto-skipped
    rep    = readtable(f_repmeta);

    age = summ.age(:)';                      % row vector
    if size(curves, 2) ~= numel(age)
        error('load_fixdepth_curves:size', ...
            '%s: curves have %d columns but the age grid has %d points', ...
            stub, size(curves, 2), numel(age));
    end
    if size(curves, 1) ~= height(rep)
        error('load_fixdepth_curves:size', ...
            '%s: %d curve rows vs %d repmeta rows', ...
            stub, size(curves, 1), height(rep));
    end

    S = struct();
    S.age       = age;
    S.curves    = curves;
    S.converged = coerce_logical(rep.converged);   % R writes TRUE/FALSE
    if ismember('ringing', rep.Properties.VariableNames)
        S.ringing = coerce_logical(rep.ringing);   % over-fit "ringing" flag of process_boot_res.R
    end
    S.replicate = double(rep.replicate);
    if ismember('warnings', rep.Properties.VariableNames)
        S.warnings = string(rep.warnings);
    else
        S.warnings = strings(height(rep), 1);
    end
    S.stub = stub;
end

function tf = coerce_logical(x)
% Accept logical, numeric, or R's TRUE/FALSE text and return a logical column.
    if islogical(x)
        tf = x(:);
    elseif isnumeric(x)
        tf = x(:) ~= 0;
    else
        tf = strcmpi(string(x(:)), "TRUE");
    end
end

function res = developmental_trajectories(proc_dir, stub, var_name, opts)
% DEVELOPMENTAL_TRAJECTORIES  Loads and normalises the fixdepth bootstrap curves of one feature.
%   res = developmental_trajectories(proc_dir, stub, var_name, Name=Value): keeps the converged,
%   non-ringing replicates and runs normalize_trajectories with norm_opts(species, setting).
%   Saves res to <out_dir>/<stub>_norm.mat. Usage: matlab -batch "developmental_trajectories"

    arguments
        proc_dir (1, :) char = ''
        stub     (1, :) char = 'human_input_resistance_fixdepth'
        var_name (1, :) char = 'ri'
        opts.setting           = struct()           % plateau-option overrides for norm_opts
        opts.out_dir (1, :) char    = ''           % '' = hpc_boot/matlab_out
        opts.save    (1, 1) logical = true
    end

    here = fileparts(mfilename('fullpath'));
    addpath(here);                                      % loader + helpers
    if isempty(proc_dir)
        proc_dir = fullfile(fileparts(here), 'processed_boot_res');   % repo/hpc_boot/processed_boot_res
    end

    species = regexp(stub, '^[a-z]+', 'match', 'once');     % 'human' / 'mouse' from the stub
    o       = norm_opts(species, opts.setting);
    unit    = age_unit(species);
    fprintf('[devtraj] proc_dir = %s\n', proc_dir);
    fprintf('[devtraj] stub     = %s  (var = %s, species = %s)\n', stub, var_name, species);
    fprintf('[devtraj] plateau rule: perc_lim=%.3g min_adult=%.3g dir_ref=%.3g\n', ...
            o.perc_lim, o.min_adult_age, o.direction_ref_age);

    S    = load_fixdepth_curves(proc_dir, stub);
    conv = S.converged;
    Cc   = S.curves(conv, :);                          % converged curves (peak-finder input)
    if isfield(S, 'ringing')                           % ringing flag of process_boot_res.R,
        ring = S.ringing(conv);                        % as used for the mean and CI
    else
        ring = is_ringing(Cc);                         % CSVs without a ringing column
    end
    fprintf('[devtraj] replicates: %d total, %d converged (%d non-conv), %d ringing dropped -> %d used\n', ...
            numel(conv), nnz(conv), nnz(~conv), nnz(ring), nnz(conv) - nnz(ring));
    fprintf('[devtraj] age grid: %.3f .. %.3f %s (%d points)\n', ...
            min(S.age), max(S.age), unit, numel(S.age));

    oargs = namedargs2cell(o);                         % every plateau option, by name
    res = normalize_trajectories(Cc(~ring, :), S.age, var_name, oargs{:});
    res.stub      = stub;
    res.species   = species;
    res.ringing   = ring;            % logical over the converged replicates
    res.n_ringing = nnz(ring);
    res.n_used    = nnz(conv) - nnz(ring);

    % ---- summary and checks ----
    mean_norm = mean(res.norm_mtx, 1);
    fprintf('[devtraj] plateau age (KM): median=%.2f q1=%.2f q3=%.2f %s\n', ...
            res.km.median, res.km.q1, res.km.q3, unit);
    fprintf('[devtraj] plateau value: median=%.4g [%.4g, %.4g] (orig scale)\n', ...
            res.vals_median, res.vals_median_q_lower, res.vals_median_q_upper);
    fprintf('[devtraj] peak found in %d/%d replicates\n', nnz(res.peak_found), res.n_used);
    if any(res.excluded)
        fprintf('[devtraj] %d replicates excluded by the rule (left out of the summary and the time warping)\n', nnz(res.excluded));
    end
    fprintf('[devtraj] mean normalized curve: start=%.3f  end=%.3f  max=%.3f\n', ...
            mean_norm(1), mean_norm(end), max(mean_norm));

    assert(all(isfinite(res.norm_mtx(:))), 'normalized curve has non-finite values');
    assert(abs(mean_norm(1)) < 1e-9, 'normalized curves should start at 0 (got %.3g)', mean_norm(1));

    % ---- save ----
    if opts.save
        out_dir = opts.out_dir;
        if isempty(out_dir); out_dir = fullfile(fileparts(here), 'matlab_out'); end
        if ~isfolder(out_dir); mkdir(out_dir); end
        out_file = fullfile(out_dir, [stub '_norm.mat']);
        save(out_file, 'res', '-mat');
        fprintf('[devtraj] wrote %s\n', out_file);
    end
end

% ---- local functions ----
function u = age_unit(species)
    if strcmp(species, 'mouse'); u = 'days'; else; u = 'years'; end
end

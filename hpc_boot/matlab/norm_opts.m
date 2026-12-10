function o = norm_opts(species, setting)
% NORM_OPTS  Plateau-rule options for normalize_trajectories and find_plateau ('human' or 'mouse').
%   o = norm_opts(species, setting): perc_lim 0.05 (plateau where |slope| < perc_lim x steepest slope),
%   min_adult_age 12 (earliest plateau age; years in human, days in mouse), direction_ref_age 25 (age
%   at which the direction of change is read). setting: struct of overrides, e.g. struct('perc_lim', 0.1).
    if nargin < 2 || isempty(setting); setting = struct(); end
    assert(any(strcmp(species, {'human', 'mouse'})), 'norm_opts: species must be human or mouse');
    if ~isstruct(setting)
        error('norm_opts:setting', 'setting must be a struct of overrides');
    end

    o = struct('perc_lim', 0.05, 'min_adult_age', 12, 'direction_ref_age', 25);

    fn = fieldnames(setting);
    for i = 1:numel(fn)
        if ~isfield(o, fn{i})
            error('norm_opts:field', 'unknown plateau option "%s"', fn{i});
        end
        o.(fn{i}) = setting.(fn{i});
    end
end

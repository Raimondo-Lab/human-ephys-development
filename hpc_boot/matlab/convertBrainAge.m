function [eq_age, eq_vol] = convertBrainAge(age, species, structure)
% CONVERTBRAINAGE  Mouse age equivalent to a human age, by matched normalised cerebrum volume.
%   [eq_age, eq_vol] = convertBrainAge(age, 'human', structure): human age (years) -> eq_age, the mouse
%   age (days) at which the mouse cerebrum reaches the same fraction of adult volume eq_vol.
%   structure: 'cerebrum'.

    if ~strcmpi(species, 'human')
        error('Species must be ''human'' (human age to mouse age)');
    end

    human_ages = linspace(0, 65, 1000);    % years
    mouse_ages = linspace(0, 65, 1000);    % days
    human_sex_pref = 'Male';

    [orig_curve, orig_ages] = brainGrowthCurve_human(structure, [min(human_ages) max(human_ages)], human_sex_pref, true, false);
    orig_vol = interp1(orig_ages, orig_curve, age);

    [other_curve, other_ages] = brainGrowthCurve_mouse(structure, [min(mouse_ages) max(mouse_ages)], true, false);
    eq_age = interp1(other_curve, other_ages, orig_vol);
    eq_vol = orig_vol;

    if isnan(eq_age)
        warning('convertBrainAge: equivalent age not found (volume outside the mouse range)');
    end
end

function [volumes, ages] = brainGrowthCurve_human(structure, ageRange, sex, normalize, ~)
% BRAINGROWTHCURVE_HUMAN  Human cerebrum volume growth curve from the fitted Bethlehem charts (data/brain_volume/).
%   [volumes, ages] = brainGrowthCurve_human(structure, ageRange, sex, normalize, ~)
%   structure: 'TCV' or 'cerebrum' (total cerebrum volume); ageRange in years; sex 'Male' or 'Female'.
%   volumes: volume per age, max-normalised if normalize; ages in years.
%   The fifth argument is not used.

    AGE_STEP = 0.1;                             % interpolation step (years)

    basePath = fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), 'data', 'brain_volume');

    if ~ismember(lower(structure), {'tcv', 'cerebrum'})
        error('Structure must be ''TCV'' or ''cerebrum''');
    end
    if ~ismember(sex, {'Male', 'Female'})
        error('Sex must be either ''Male'' or ''Female''');
    end
    if numel(ageRange) ~= 2 || ageRange(1) > ageRange(2)
        error('ageRange must be a 2-element vector [start_age end_age]');
    end

    data = readtable(fullfile(basePath, 'Fitted_Curves_TCV.xlsx'));
    ages    = data.UntransformedAge;
    volumes = data.(sex);
    if any(ageRange ~= [min(ages) max(ages)])
        ages_interp = ageRange(1):AGE_STEP:ageRange(2);
        volumes = interp1(ages, volumes, ages_interp, 'pchip');
        ages = ages_interp;
    end

    if normalize
        volumes = volumes / max(volumes);
    end
end

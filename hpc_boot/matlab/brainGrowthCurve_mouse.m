function [volumes, days] = brainGrowthCurve_mouse(structure, ageRange, normalize, ~)
% BRAINGROWTHCURVE_MOUSE  Mouse cerebrum volume growth curve from the logistic fits of Chuang et al. 2011, Table 2.
%   [volumes, days] = brainGrowthCurve_mouse(structure, ageRange, normalize, ~)
%   structure: 'cerebrum' (brain minus cerebellum); ageRange in postnatal days.
%   volumes: volume per day, max-normalised if normalize; days: postnatal days.
%   The fourth argument is not used.

    params = struct();
    params.brain      = struct('a', 429, 'b', 4.2, 'x0', 24.0);
    params.cerebellum = struct('a', 48,  'b', 3.6, 'x0', 27.0);

    if ~strcmpi(structure, 'cerebrum')
        error('Structure must be ''cerebrum''');
    end
    if numel(ageRange) ~= 2 || ageRange(1) > ageRange(2)
        error('ageRange must be a 2-element vector [start_day end_day]');
    end

    days    = ageRange(1):ageRange(2);
    gestage = 18.5;                                  % gestational age (days)

    brain_vol = params.brain.a      ./ (1 + exp(-((days+gestage) - params.brain.x0)      / params.brain.b));
    cereb_vol = params.cerebellum.a ./ (1 + exp(-((days+gestage) - params.cerebellum.x0) / params.cerebellum.b));
    volumes = brain_vol - cereb_vol;

    if normalize
        volumes = volumes / max(volumes);
    end
end

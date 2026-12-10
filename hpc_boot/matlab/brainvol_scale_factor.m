function sf = brainvol_scale_factor(human_structure, mouse_structure)
% BRAINVOL_SCALE_FACTOR  Brain-volume time scaling in whole human days per mouse day.
%   sf = brainvol_scale_factor(human_structure, mouse_structure)   (defaults 'TCV', 'cerebrum')
%   Reads output/dtw/brainvol_scale_factor_<human>_<mouse>.csv, written by brainvol_dtw.

    arguments
        human_structure (1, :) char = 'TCV'
        mouse_structure (1, :) char = 'cerebrum'
    end

    repo = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    f = fullfile(repo, 'output', 'dtw', sprintf('brainvol_scale_factor_%s_%s.csv', human_structure, mouse_structure));
    if ~isfile(f)
        error('brainvol_scale_factor:missing', '%s not found; run brainvol_dtw(''%s'', ''%s'') first.', ...
              f, human_structure, mouse_structure);
    end
    sf = readtable(f).scale_factor_days(1);
end

function f = brain_vol_lim_default(species)
% BRAIN_VOL_LIM_DEFAULT  Upper end of the allometric growth window, as a fraction of adult brain volume.
%   f = brain_vol_lim_default(species): human 1.0 (the peak of the TCV curve, 12.6 years); mouse 0.999
%   (P34; the logistic curve has no peak). Used by all allometry code, which can override it.
    if strcmpi(species, 'mouse'); f = 0.999; else; f = 1.0; end
end

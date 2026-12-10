function export_age_equivalence(opts)
% EXPORT_AGE_EQUIVALENCE  Writes the human-mouse age-equivalence mapping as CSVs, for the SHERPA app.
%   export_age_equivalence(Name=Value): from age_equivalence, age_equivalence_windows.csv (the matched
%   windows per feature) and age_equivalence_curves.csv (the normalised curves in those windows, as
%   % of adult and % matured), in out_dir (default output/age_equivalence).

    arguments
        opts.out_dir  (1, :) char = ''
        opts.proc_dir (1, :) char = ''
    end

    here = fileparts(mfilename('fullpath')); addpath(here);
    repo = fileparts(fileparts(here));
    proc_dir = opts.proc_dir; if isempty(proc_dir); proc_dir = fullfile(repo, 'hpc_boot', 'processed_boot_res'); end
    out_dir  = opts.out_dir;
    if isempty(out_dir); out_dir = fullfile(repo, 'output', 'age_equivalence'); end
    if ~isfolder(out_dir); mkdir(out_dir); end

    LAB = containers.Map( ...
        {'basevm', 'input_resistance', 'tau', 'sag_ratio', 'rheobase', 'chronaxie', ...
         'threshold', 'amplitude', 'halfwidth', 'maxdvdt', 'mindvdt', 'ap_stability'}, ...
        {'Base Vm', 'Ri', 'tau m', 'Sag ratio', 'Rheobase', 'Chronaxie', ...
         'Threshold', 'AP amplitude', 'AP half-width', 'Max dV/dt', 'Min dV/dt', 'AP stability'} );
    % domain of each feature, in the order of the manuscript figures
    DOM = {'basevm', 1; 'input_resistance', 1; 'tau', 1; 'sag_ratio', 1; ...
           'rheobase', 2; 'chronaxie', 2; ...
           'threshold', 3; 'amplitude', 3; 'halfwidth', 3; 'mindvdt', 3; 'maxdvdt', 3; ...
           'ap_stability', 4};
    DOMNAME = {'Subthreshold', 'Excitability', 'AP waveform', 'AP stability'};

    W = age_equivalence(proc_dir = proc_dir);

    Wt = table(); Ct = table();
    for i = 1:numel(W)
        w = W(i);
        di = DOM{strcmp(DOM(:, 1), w.feature), 2};
        Wt = [Wt; table(string(w.feature), string(feat_label(LAB, w.feature)), ...
                        string(DOMNAME{di}), di, string(w.anchor), w.rms_pct, ...
                        w.human_lo, w.human_hi, w.mouse_lo, w.mouse_hi, ...
                        w.human_ref_value, w.mouse_ref_value, ...
            'VariableNames', {'feature', 'label', 'domain', 'domain_id', 'anchor', 'rms_pct', ...
                              'human_lo', 'human_hi', 'mouse_lo', 'mouse_hi', ...
                              'human_ref_value', 'mouse_ref_value'})]; %#ok<AGROW>

        for sp = {'human', 'mouse'}
            if strcmpi(sp{1}, 'human'); lo = w.human_lo; hi = w.human_hi; vref = w.human_ref_value;
            else;                       lo = w.mouse_lo; hi = w.mouse_hi; vref = w.mouse_ref_value;
            end
            [a, pm, pa] = profile_in_window(proc_dir, sp{1}, w.feature, lo, hi, vref);
            if isempty(a); continue; end
            Ct = [Ct; table(repmat(string(w.feature), numel(a), 1), ...
                            repmat(string(sp{1}), numel(a), 1), a, pa, pm, ...
                'VariableNames', {'feature', 'species', 'age', 'pct_of_adult', 'pct_matured'})]; %#ok<AGROW>
        end
    end

    fw = fullfile(out_dir, 'age_equivalence_windows.csv');
    fc = fullfile(out_dir, 'age_equivalence_curves.csv');
    writetable(Wt, fw); writetable(Ct, fc);
    fprintf('[export_age_eq] %d features -> %s (%d curve rows)\n', height(Wt), fw, height(Ct));
end

% ---- local functions ----
function [a, pm, pa] = profile_in_window(proc_dir, species, key, lo, hi, vref)
% Both normalised scales, trimmed to the window and left in ascending age order.
    a = []; pm = []; pa = [];
    fn = fullfile(proc_dir, sprintf('%s_%s_core.csv', species, key));
    if ~isfile(fn); fn = fullfile(proc_dir, sprintf('%s_%s_ap1.csv', species, key)); end
    if ~isfile(fn); return; end
    T = readtable(fn);
    a = T.age(:); v = T.full_model_mean_means_orig(:) / vref;
    k = a >= lo & a <= hi; a = a(k); v = v(k);
    if numel(a) < 3; a = []; return; end
    pa = 100 * v;                                   % % of that species' adult value
    pm = 100 * (v - v(1)) / (1 - v(1));             % 0 at the window start, 100 at the plateau
end

function s = feat_label(LAB, key)
    if isKey(LAB, key); s = LAB(key); else; s = strrep(key, '_', ' '); end
end

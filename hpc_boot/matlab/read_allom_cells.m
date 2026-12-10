function cm = read_allom_cells(proc_dir, stub, opts)
% READ_ALLOM_CELLS  The observed cells behind the allometry of one <species>_<feature>_<variant>.
%   cm = read_allom_cells(proc_dir, stub, Name=Value): every cell of the dataset, from
%   output/allometry_cells/<species>_<feature>_allomcells.csv (hpc_boot/rcode/export_allom_cells.R).

    arguments
        proc_dir (1, :) char
        stub     (1, :) char
        opts.cells_dir (1, :) char = ''             % '' = output/allometry_cells
    end

    here = fileparts(mfilename('fullpath'));
    repo = fileparts(fileparts(here));
    cells_dir = opts.cells_dir;
    if isempty(cells_dir); cells_dir = fullfile(repo, 'output', 'allometry_cells'); end

    af = '';
    t = regexp(stub, '^(human|mouse)_(.+?)_(ap1_fixdepth|fixdepth)$', 'tokens', 'once');
    if ~isempty(t); af = fullfile(cells_dir, sprintf('%s_%s_allomcells.csv', t{1}, t{2})); end
    if isempty(af) || ~isfile(af)
        error('read_allom_cells:missing', ['%s: output/allometry_cells/<species>_<feature>_allomcells.csv ' ...
              'not found (Rscript hpc_boot/rcode/export_allom_cells.R)'], stub);
    end
    cm = readtable(af);

    cmf = fullfile(proc_dir, [stub '_cellmeta.csv']);   % the cells the model kept, for the console note only
    if isfile(cmf)
        n_cm = height(readtable(cmf));
        if height(cm) ~= n_cm
            fprintf('[allom-cells] %s: %d cells from %s (the model cellmeta holds %d)\n', ...
                    stub, height(cm), af, n_cm);
        end
    end
end

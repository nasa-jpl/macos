function export_d8_template(tdir, name, tag, args, outdir)
%EXPORT_D8_TEMPLATE  Run one lens or camera template as a user does, and keep what it made.
%   export_d8_template(TDIR, NAME, TAG, ARGS, OUTDIR): TDIR the template's folder (holds NAME.m), ARGS a cell of
%   its name-value options (no OUTDIR), OUTDIR an existing folder.  Writes OUTDIR/d8t_TAG.mat, one struct REF
%   (format v7): .name .tag .args .out (the template's output struct, made plain: a Lens becomes the struct of
%   its properties) .printed (everything it printed) .files (a cell: .name .bytes, and .text for a text file)
%   .err (the error report if it stopped, '' if not) .seconds .matlab.
%   The template writes into a scratch folder that is not kept; in every text that folder reads '<OUT>', and
%   the library's own folder (app/mmacos) reads '<LIB>'.  No machine path is stored.
%   One MATLAB session a run, as a user starts a template.  The path must already hold the library.
    addpath(tdir);
    run_dir = fullfile(tempname, tag);  mkdir(run_dir);
    t0 = tic;  ME = [];  out = [];
    a = [args, {'OUTDIR', run_dir}];
    printed = evalc('try, out = feval(name, a{:}); catch ME, end');
    REF = struct('name', name, 'tag', tag, 'args', {args}, 'out', [], 'printed', printed, 'files', {{}}, ...
                 'err', '', 'seconds', toc(t0), 'matlab', version);
    if ~isempty(ME), REF.err = getReport(ME, 'extended', 'hyperlinks', 'off'); end
    REF.out = plain_(out);
    d = dir(run_dir);  d = d(~[d.isdir]);
    [~, k] = sort({d.name});  d = d(k);
    for i = 1:numel(d)
        f = struct('name', d(i).name, 'bytes', d(i).bytes, 'text', '');
        [~, ~, e] = fileparts(d(i).name);
        if any(strcmp(e, {'.in', '.txt'})), f.text = fileread(fullfile(run_dir, d(i).name)); end
        REF.files{end + 1} = f;
    end
    REF = strip_(REF, [run_dir filesep]);
    REF = strip_(REF, run_dir);
    lib = fileparts(fileparts(fileparts(fileparts(which('macos.design.Lens')))));   % .../app/mmacos
    REF = lib_(REF, [lib filesep]);
    save(fullfile(outdir, ['d8t_' tag '.mat']), 'REF', '-v7');
    s = dir(fullfile(outdir, ['d8t_' tag '.mat']));
    fprintf('export_d8_template: %s (%s) %.1f s, %d files, %d bytes, err %d\n', name, tag, REF.seconds, ...
            numel(REF.files), s.bytes, ~isempty(REF.err));
end

function y = plain_(x)
    if isstruct(x)
        y = x;
        f = fieldnames(x);
        for k = 1:numel(x)
            for i = 1:numel(f), y(k).(f{i}) = plain_(x(k).(f{i})); end
        end
    elseif iscell(x)
        y = cellfun(@plain_, x, 'UniformOutput', false);
    elseif isnumeric(x) || islogical(x) || ischar(x)
        y = x;
    elseif isstring(x)
        y = cellstr(x);
    elseif isa(x, 'macos.design.Lens')
        y = struct('R', x.R, 'K', x.K, 't', x.t, 'glass', {plain_(x.glass)}, 'D', x.D, 'semidia', x.semidia, ...
                   'surf_names', {x.surf_names}, 'name', x.name, 'source', x.source);
    elseif isa(x, 'containers.Map')
        y = struct('keys', {keys(x)}, 'values', {plain_(values(x))});
    else
        y = ['<' class(x) '>'];
    end
end

function y = strip_(x, folder)
    if isstruct(x)
        y = x;
        f = fieldnames(x);
        for k = 1:numel(x)
            for i = 1:numel(f), y(k).(f{i}) = strip_(x(k).(f{i}), folder); end
        end
    elseif iscell(x)
        y = cellfun(@(c) strip_(c, folder), x, 'UniformOutput', false);
    elseif ischar(x) && isrow(x)
        y = strrep(x, folder, '<OUT>/');
        y = strrep(y, '<OUT>//', '<OUT>/');
    else
        y = x;
    end
end

function y = lib_(x, folder)
    if isstruct(x)
        y = x;
        f = fieldnames(x);
        for k = 1:numel(x)
            for i = 1:numel(f), y(k).(f{i}) = lib_(x(k).(f{i}), folder); end
        end
    elseif iscell(x)
        y = cellfun(@(c) lib_(c, folder), x, 'UniformOutput', false);
    elseif ischar(x) && isrow(x)
        y = strrep(x, folder, '<LIB>/');
    else
        y = x;
    end
end

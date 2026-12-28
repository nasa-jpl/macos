function export_d5_template(xx_script, xx_outdir)
%EXPORT_D5_TEMPLATE  Run one telescope template as a user does, and keep what it made.
%
%   export_d5_template(SCRIPT, OUTDIR)
%
%   SCRIPT  full path of a template's .m file, inside a tree laid out as the mmacos library:
%           ROOT/templates/10_telescopes/NAME/SCRIPT.m with ROOT/src and ROOT/design beside
%           `templates` (the template adds those two to the path itself, as it does for a
%           user).  `run_d5_templates.sh` makes such a tree in a scratch folder, so that the
%           files a template writes beside itself do not land in the library.
%   OUTDIR  an existing folder.  Written there:
%             SCRIPT.txt       everything the template printed
%             SCRIPT_ws.mat    one struct REF (v7): REF.ws, every variable the template left,
%                              made plain (see plain_ below); REF.err, the error report if the
%                              template stopped ('' if not); REF.seconds; REF.matlab
%           The files the template wrote (.in, .mat, .png) stay beside SCRIPT.  In SCRIPT.txt and
%           in every text of REF.ws the template's own folder is written '<HERE>'.
%
%   One MATLAB session a template: what the class computes can depend on the telescope the
%   engine held before (devnotes/FIXLIST_PYTHON_DESIGN_LAYER.md, A36), and a user starts a template in a new session.
%   Every name of this function starts with xx_, because the template runs in this workspace.

    xx_t0  = tic;
    xx_ME  = [];
    xx_txt = evalc('try, run(xx_script); catch xx_ME, end');
    xx_sec = toc(xx_t0);

    [xx_here, xx_nm] = fileparts(xx_script);
    xx_txt = strrep(xx_txt, xx_here, '<HERE>');
    REF = struct();
    REF.err = '';
    if ~isempty(xx_ME)
        REF.err = getReport(xx_ME, 'extended', 'hyperlinks', 'off');
    end
    REF.seconds = xx_sec;
    REF.matlab  = version;
    REF.script  = xx_nm;

    xx_w  = whos;
    xx_ws = struct();
    for xx_i = 1:numel(xx_w)
        xx_n = xx_w(xx_i).name;
        if strncmp(xx_n, 'xx_', 3) || strcmp(xx_n, 'REF') || strcmp(xx_n, 'ans')
            continue
        end
        xx_ws.(xx_n) = plain_(eval(xx_n), xx_here);
    end
    REF.ws = xx_ws;

    xx_fid = fopen(fullfile(xx_outdir, [xx_nm '.txt']), 'w');
    fwrite(xx_fid, xx_txt);
    fclose(xx_fid);
    save(fullfile(xx_outdir, [xx_nm '_ws.mat']), 'REF', '-v7');
    if ~isempty(xx_ME)
        xx_fid = fopen(fullfile(xx_outdir, [xx_nm '_ERROR.txt']), 'w');
        fprintf(xx_fid, '%s\n', REF.err);
        fclose(xx_fid);
    end
end

function p = plain_(v, here)
%PLAIN_  A value as numbers, text, cells and structs only, so that scipy can read the file.
%   A Telescope becomes struct('class','Telescope','spec',its spec); a string becomes text; a
%   function handle its text; any other object the text '<class name>'.  In a text, the folder of
%   the template (HERE) is written '<HERE>', so that the record holds no machine path.
    if isa(v, 'macos.design.Telescope')
        p = struct('class', 'Telescope', 'spec', {cell(size(v))});
        for k = 1:numel(v)
            p.spec{k} = plain_(v(k).spec, here);
        end
        if isscalar(v), p.spec = p.spec{1}; end
    elseif ischar(v)
        if isrow(v), p = strrep(v, here, '<HERE>'); else, p = v; end
    elseif isnumeric(v) || islogical(v)
        if issparse(v), v = full(v); end
        p = v;
    elseif isstring(v)
        if isscalar(v), p = strrep(char(v), here, '<HERE>'); else, p = strrep(cellstr(v), here, '<HERE>'); end
    elseif iscell(v)
        p = cell(size(v));
        for k = 1:numel(v), p{k} = plain_(v{k}, here); end
    elseif isstruct(v)
        f = fieldnames(v);
        if isempty(f) || isempty(v)
            p = struct();
            p.xx_empty_struct = [size(v), numel(f)];
            return
        end
        p = v;
        for k = 1:numel(v)
            for j = 1:numel(f)
                if strcmp(f{j}, 'rx_path')
                    p(k).(f{j}) = '';          % a temporary file's path: a machine path, and no result
                else
                    p(k).(f{j}) = plain_(v(k).(f{j}), here);
                end
            end
        end
    elseif isa(v, 'function_handle')
        p = func2str(v);
    else
        p = ['<' class(v) '>'];
    end
end

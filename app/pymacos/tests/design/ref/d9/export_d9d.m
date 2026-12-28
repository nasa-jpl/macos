function export_d9d(outdir)
%EXPORT_D9D  Known answers for step D9 of the design port: macos.design.prop_layout, which turns a geometric
%   bench deck into a diffraction deck (it runs the engine throughout: a chief-ray trace, the exit pupil of each
%   focus, a check of the result).
%   export_d9d(OUTDIR) writes OUTDIR/d9d_ref.mat (one variable REF, format v7).  The path must already hold the
%   library (mmacos_setup).  Run once by the lead.  No machine path is stored (a deck is named by its base name).
%   The fixture is the bench of tests/tPropLayout.m: four off-axis parabolas, an apodizer, a focal-plane mask,
%   a Lyot plane and a science detector, in metres at 500 nm.
%
%   REF.fixture   .text (the geometric deck, as macos.design.Bench wrote it) .names (EltName of each element)
%                 .kinds (the label of each element) .model .ngrid
%   REF.cases     a cell: .tag .opts (name-value, without 'out') .out_name (the output deck's base name)
%                 .info (prop_layout's struct: .out as a base name) .text (the output deck) or .err
%   REF.after     for some cases, what the engine gives on the output deck afterwards: .tag .peak_apodizer
%                 .peak_lyot (the largest value of the intensity map at those two elements)
    tmp = tempname;  mkdir(tmp);
    REF = struct();
    REF.made = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm'));
    REF.matlab = version;
    model = 256;  ngrid = 63;
    aoi = 6;  conj_ = @(f) f / cosd(aoi)^2;
    f1 = 0.60;  f2 = 0.45;  f3 = 0.45;  f4 = 0.45;
    back = 0.15;
    b = macos.design.Bench('tprop', 'baseunits', 'm', 'pos', [0; 0; 0], 'dir', [0; 0; 1], 'wavelen', 500e-9, ...
            'aperture', 2 * atan(1 / (2 * 20)), 'ngridpts', ngrid, 'zsource', back);
    b.add_oap(back + conj_(f1), fold_(b.dir, aoi, +1), 'mode', 'collimate', 'f', f1, 'name', 'OAP1');
    b.add_reference(0.10, 'Apodizer');
    b.add_oap(0.10, fold_(b.dir, aoi, -1), 'mode', 'focus', 'f', f2, 'name', 'OAP2');
    b.add_reference(conj_(f2), 'FPM');
    b.add_oap(conj_(f3), fold_(b.dir, aoi, +1), 'mode', 'collimate', 'f', f3, 'name', 'OAP3');
    b.add_reference(0.10, 'Lyot');
    b.add_oap(0.10, fold_(b.dir, aoi, -1), 'mode', 'focus', 'f', f4, 'name', 'OAP4');
    b.add_detector(conj_(f4), 'Science');
    geo = fullfile(tmp, 'tprop_geo.in');
    b.emit(geo);
    nm = regexp(fileread(geo), '^\s*EltName=\s*(\S+)', 'tokens', 'lineanchors');
    nm = cellfun(@(c) c{1}, nm, 'UniformOutput', false);
    kinds = repmat({'optic'}, 1, numel(nm));
    for k = 1:numel(nm)
        switch nm{k}
            case {'Apodizer', 'Lyot'}, kinds{k} = 'marker';
            case 'FPM',                kinds{k} = 'focus';
            case 'Science',            kinds{k} = 'image';
        end
    end
    REF.fixture = struct('text', fileread(geo), 'names', {nm}, 'kinds', {kinds}, 'model', model, 'ngrid', ngrid);

    bad = kinds;  bad{2} = 'pupil';
    C = { {'verify', {'model', model, 'stop_name', 'Apodizer', 'verify', true}, kinds, 'tprop_prop.in'}, ...
          {'noverify', {'model', model, 'stop_name', 'Apodizer', 'verify', false}, kinds, 'tprop_prop.in'}, ...
          {'default_out', {'model', model, 'stop_name', 'Apodizer', 'verify', false}, kinds, ''}, ...
          {'nf_legs', {'model', model, 'stop_name', 'Apodizer', 'verify', false, 'nf_legs', [1 5]}, kinds, 'p2.in'}, ...
          {'nf_none', {'model', model, 'stop_name', 'Apodizer', 'verify', false, 'nf_legs', 8}, kinds, 'p3.in'}, ...
          {'ngrid', {'model', model, 'stop_name', 'Apodizer', 'verify', true, 'ngridpts', 31}, kinds, 'p4.in'}, ...
          {'stop_lyot', {'model', model, 'stop_name', 'Lyot', 'verify', false}, kinds, 'p5.in'}, ...
          {'e_nostop', {'model', model, 'verify', false}, kinds, 'p6.in'}, ...
          {'e_stopname', {'model', model, 'stop_name', 'Nowhere', 'verify', false}, kinds, 'p7.in'}, ...
          {'e_kind', {'model', model, 'stop_name', 'Apodizer'}, bad, 'p8.in'}, ...
          {'e_count', {'model', model, 'stop_name', 'Apodizer'}, kinds(1:end - 1), 'p9.in'}, ...
          {'e_model', {'model', 0, 'stop_name', 'Apodizer'}, kinds, 'p10.in'}, ...
          {'e_file', {'model', model}, kinds, 'p11.in'} };
    REF.cases = cell(1, numel(C));
    REF.after = {};
    for i = 1:numel(C)
        tag = C{i}{1};  a = C{i}{2};  kk = C{i}{3};  on = C{i}{4};
        o = struct('tag', tag, 'opts', {a}, 'kinds', {kk}, 'out_name', on, 'info', [], 'text', '', 'printed', '', 'err', []);
        src = geo;
        if strcmp(tag, 'e_file'), src = fullfile(tmp, 'no_such_deck.in'); end
        if ~isempty(on), a = [a, {'out', fullfile(tmp, on)}]; end %#ok<AGROW>
        try
            info = [];
            o.printed = evalc('info = macos.design.prop_layout(src, kk, a{:});');
            o.text = fileread(info.out);
            o.info = info;
            if any(strcmp(tag, {'noverify', 'nf_legs'}))
                macos.init(model);
                macos.load_rx(info.out);
                macos.intensity(info.ix.Apodizer);
                Ia = macos.intensity(info.ix.Apodizer, 'reset_trace', false);
                Il = macos.intensity(info.ix.Lyot, 'reset_trace', false);
                REF.after{end + 1} = struct('tag', tag, 'peak_apodizer', max(Ia(:)), 'peak_lyot', max(Il(:)), ...
                                            'size', size(Ia));
            end
        catch me
            o.err = struct('id', me.identifier, 'msg', me.message);
        end
        REF.cases{i} = o;
    end
    REF = strip_(REF, [tmp filesep]);
    REF = strip_(REF, tmp);
    REF = scratch_(REF);          % prop_layout's own scratch folder, named in one refusal: written '<SCRATCH>/'
    save(fullfile(outdir, 'd9d_ref.mat'), 'REF', '-v7');
    d = dir(fullfile(outdir, 'd9d_ref.mat'));
    fprintf('export_d9d: wrote d9d_ref.mat, %d bytes\n', d.bytes);
    for i = 1:numel(REF.cases)
        c = REF.cases{i};
        if isempty(c.err)
            ch = '';
            if isstruct(c.info.chk), ch = sprintf(' chief_max %.3g psf_centred %d', c.info.chk.chief_max, c.info.chk.psf_centred); end
            fprintf('export_d9d: %-12s nElt %d, %d lines, R.FPM %.6g, R.ExitPupil %.6g%s\n', c.tag, c.info.nElt, ...
                    numel(strfind(c.text, newline)), c.info.R.FPM, c.info.R.ExitPupil, ch);
        else
            fprintf('export_d9d: %-12s REFUSED [%s] %s\n', c.tag, c.err.id, strrep(c.err.msg(1:min(end, 90)), newline, ' '));
        end
    end
    fprintf('export_d9d: DONE\n');
end

function o = fold_(d, aoi_deg, sgn)
    d = d(:) / norm(d);
    a = [1; 0; 0];  a = a - (a.' * d) * d;
    if norm(a) < 1e-9, a = [0; 1; 0] - ([0; 1; 0].' * d) * d; end
    a = sgn * a / norm(a);
    th = pi - 2 * deg2rad(aoi_deg);
    o = cos(th) * d + sin(th) * a;  o = o / norm(o);
end

function y = strip_(x, folder)
    if isstruct(x)
        y = x;
        f = fieldnames(x);
        for k = 1:numel(x)
            for i = 1:numel(f)
                y(k).(f{i}) = strip_(x(k).(f{i}), folder);
            end
        end
    elseif iscell(x)
        y = cellfun(@(c) strip_(c, folder), x, 'UniformOutput', false);
    elseif ischar(x) && isrow(x)
        y = strrep(x, folder, '');
    else
        y = x;
    end
end

function y = scratch_(x)
    if isstruct(x)
        y = x;
        f = fieldnames(x);
        for k = 1:numel(x)
            for i = 1:numel(f)
                y(k).(f{i}) = scratch_(x(k).(f{i}));
            end
        end
    elseif iscell(x)
        y = cellfun(@scratch_, x, 'UniformOutput', false);
    elseif ischar(x) && isrow(x)
        y = regexprep(x, '/\S*/tp[0-9a-f_]+/', '<SCRATCH>/');
    else
        y = x;
    end
end

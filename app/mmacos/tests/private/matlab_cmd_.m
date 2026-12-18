function cmd = matlab_cmd_(wd, scr, home)
%MATLAB_CMD_  The shell command that runs a script in a nested `matlab -batch`, from folder WD.
%   cmd = MATLAB_CMD_(wd, scr, home) is for system().  HOME is the MACOS_HOME the nested
%   MATLAB gets for macos_param.txt: a non-empty char sets it, '' unsets it.
%
%   Why a helper: the command needs a different shell syntax per platform.  On macOS and
%   Linux a system() from MATLAB drops the parent's environment, so MACOS_HOME is given on
%   the command line (CCMac's Mac gate 2026-10-19), and `env -u` unsets it.  Neither form
%   runs on Windows: cmd.exe has no `NAME=value command` prefix and no `env`, so there the
%   variable is set (or cleared) by a `set` before the command and the folder is entered
%   with `cd /d`.  The POSIX forms are exactly what the tests built inline before.
%
%   See also macos_home_, tRxRefuse, tRxShortCoef, tRxLineEndings, tSaveNewFileQuiet, tDataDir.
matlab_exe = fullfile(matlabroot, 'bin', 'matlab');
if ispc
    if isempty(home)
        setting = 'set "MACOS_HOME=" && ';
    else
        setting = sprintf('set "MACOS_HOME=%s" && ', home);
    end
    cmd = sprintf('cd /d "%s" && %s"%s" -batch "run(''%s'')" 2>&1', wd, setting, matlab_exe, scr);
else
    if isempty(home)
        setting = 'env -u MACOS_HOME ';
    else
        setting = sprintf('MACOS_HOME="%s" ', home);
    end
    cmd = sprintf('cd %s && %s"%s" -batch "run(''%s'')" 2>&1', wd, setting, matlab_exe, scr);
end
end

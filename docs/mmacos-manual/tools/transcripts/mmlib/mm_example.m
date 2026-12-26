function mm_example(name, file)
%MM_EXAMPLE  Hand FILE, a product of this run, to the regenerator as examples/NAME: the copy of it
%  the repository carries (copied only on success).  The regenerator gates it as it gates a listing,
%  so a run that no longer makes the carried file fails.
if ~isfile(file), error('mm_example:missing', 'example %s: %s was not written', name, file); end
fprintf('@@MM|X|%s|%s\n', name, char(java.io.File(file).getAbsolutePath()));
end

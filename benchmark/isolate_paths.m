function isolate_paths(projectRel)
%ISOLATE_PATHS  Put the comparison harness ahead of one project folder.
    root = fileparts(fileparts(mfilename('fullpath')));
    restoredefaultpath();
    addpath(root);
    if nargin >= 1 && ~isempty(projectRel)
        addpath(fullfile(root, projectRel));
    end
    addpath(fullfile(root, 'octave_compat'));
    addpath(fullfile(root, 'benchmark'));
end

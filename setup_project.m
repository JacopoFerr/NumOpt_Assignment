function setup_project()
% Initialize the MATLAB paths for the project.

project_root = fileparts(mfilename('fullpath'));

addpath(project_root);
addpath(genpath(fullfile(project_root, 'functions')));
addpath(genpath(fullfile(project_root, 'problems')));
addpath(genpath(fullfile(project_root, 'tests')));
addpath(genpath(fullfile(project_root, 'experiments')));
addpath(genpath(fullfile(project_root, 'postprocessing')));

end
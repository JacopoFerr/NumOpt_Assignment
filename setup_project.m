function setup_project()
% Initialize the MATLAB paths for the project.

project_root = fileparts(mfilename('fullpath'));

addpath(genpath(fullfile(project_root, 'functions')));
addpath(genpath(fullfile(project_root, 'problems')));
addpath(genpath(fullfile(project_root, 'tests')));

end
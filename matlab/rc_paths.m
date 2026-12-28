function P = rc_paths()
%RC_PATHS  Folders of the repository.
%   P = RC_PATHS() returns the folders and the seed of every random stream.

    here = fileparts(mfilename('fullpath'));
    P.root = fileparts(here);
    P.data = fullfile(P.root, 'data');
    P.res = fullfile(P.root, 'results');
    P.fig = fullfile(P.root, 'figures');
    P.seed = 20261222;
    addpath(fullfile(here, 'fkcl'));
    if ~exist(P.res, 'dir'), mkdir(P.res); end
    if ~exist(P.fig, 'dir'), mkdir(P.fig); end
end

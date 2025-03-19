%% THIS IS AN EXAMPLE FILE
% copy this one and fill in your own datapaths

function myDataPath = diagFND_personalDataPath_example()

% function that contains local data path, is ignored in .gitignore

myDataPath.proj_dirinput = '/datapath/to/EEG/data/in/bids/';
myDataPath.proj_diroutput = '/where/you/would/like/to/save/derivatives/';
myDataPath.figures = '/where/you/would/like/to/save/figures/';

addpath(genpath('/blabla/git_rep/eeglab/'))
addpath('/blabla/git_rep/fieldtrip/')
ft_defaults

end
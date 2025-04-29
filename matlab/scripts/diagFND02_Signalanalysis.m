% Before running this script, you have to run diagFND01_loadEEGdata and
% have selected all the subjects you want to use for analysis. 
clear
close all
clc

% add current path from folder which contains this script
rootPath = matlab.desktop.editor.getActiveFilename;
RepoPath = fileparts(rootPath);
matlabFolder = strfind(RepoPath,'matlab');
addpath(genpath(RepoPath(1:matlabFolder+6)));

% set other paths and get paths where data is collected and where
% derivatives will be saved
myDataPath = diagFND_personalDataPath();

% housekeeping
clear matlabFolder RepoPath rootPath 

%% Selecting the data for analysis 
if exist(fullfile(myDataPath.proj_diroutput,'dataBase.mat'),"file")
    load(fullfile(myDataPath.proj_diroutput,'dataBase.mat'));
else
    error('First run diagFND01_loadEEGdata.m to select patients and save dataBase.mat.')
end

% Loading participant labels
participants = readtable(fullfile(myDataPath.proj_dirinput,'participants.tsv'), ...
                                    'FileType', 'text', 'Delimiter', '\t');

%% (1) Preprocessing data for analysis
% We choose only the standard channels and the events with eyes closed for a minimum of 20 seconds. 
data_select = eeg_dataselect(dataBase, {'Fp1', 'Fp2', 'F9', 'F7', 'F3', 'Fz', 'F4', ...
                                        'F8', 'F10', 'T7', 'C3', 'Cz', 'C4', 'T8', ...
                                        'P9', 'P7', 'P3', 'Pz', 'P4', 'P8', 'P10', ...
                                        'O1', 'O2', 'FT11', 'FT12'}, 'eyes closed', 15);

%% (2) Performing frequency analysis 
% For this analysis you need the functions eeg_freqanalysis and eeg_grouppower

num_subjects = length(data_select);
for subj = 1:num_subjects
    num_events = length(data_select(subj).sub_event);

    for evt = 1:num_events
        data = data_select(subj).sub_event(evt);

        % Choosig the frequency band for the analysis
        powerband = 'alpha';
        data_select(subj).sub_event(evt).(['mean_', powerband])  = eeg_freqanalysis(data, powerband, 'meanpower');
        data_select(subj).sub_event(evt).([powerband, '_band']) = eeg_freqanalysis(data, powerband, 'freqband');
        data_select(subj).sub_event(evt).totalpower  = eeg_freqanalysis(data, powerband, 'totalpower');
        data_select(subj).sub_event(evt).powersec = eeg_freqanalysis(data, powerband, 'power/sec');
 
    end
end

% Clear unwanted data from workspace 
clear data num_events num_subjects evt subj 

%% (3) Mean and relative power per group
groupanalysis.(['subjmean_', powerband]) = eeg_grouppower(data_select, (['mean_', powerband]), 'mean');
groupanalysis.(['groupmean_', powerband]) = eeg_grouppower(data_select, (['mean_', powerband]), 'meangroup');
groupanalysis.FNDepilepsy = eeg_grouppower(data_select, (['mean_', powerband]), 'relative', {{'FND', 'epilepsy'}});
groupanalysis.FNDsyncope = eeg_grouppower(data_select, (['mean_', powerband]), 'relative', {{'FND', 'syncope'}});
groupanalysis.epilepsysyncope = eeg_grouppower(data_select, (['mean_', powerband]), 'relative', {{'epilepsy', 'syncope'}});

%% (4) Performing Connectivity analysis 
% Connectivity of P10
connectivityP10.corr = [
eeg_connectivity(data_select, ([powerband, '_band']), 'FND', 'corr', {'P10'});
eeg_connectivity(data_select, ([powerband, '_band']), 'epilepsy', 'corr', {'P10'});
eeg_connectivity(data_select, ([powerband, '_band']), 'syncope', 'corr', {'P10'});
];
connectivityP10.groupcorr.FND = [
eeg_connectivity(data_select, ([powerband, '_band']), 'FND', 'groupcorr', {'P10'});
];
connectivityP10.groupcorr.Epilepsy = [
eeg_connectivity(data_select, ([powerband, '_band']), 'Epilepsy', 'groupcorr', {'P10'});
];
connectivityP10.groupcorr.Syncope = [
eeg_connectivity(data_select, ([powerband, '_band']), 'Syncope', 'groupcorr', {'P10'});
];

% Connectivity of T8
connectivityT8.corr = [
eeg_connectivity(data_select, ([powerband, '_band']), 'FND', 'corr', {'T8'});
eeg_connectivity(data_select, ([powerband, '_band']), 'epilepsy', 'corr', {'T8'});
eeg_connectivity(data_select, ([powerband, '_band']), 'syncope', 'corr', {'T8'});
];
connectivityT8.groupcorr.FND = [
eeg_connectivity(data_select, ([powerband, '_band']), 'FND', 'groupcorr', {'T8'});
];
connectivityT8.groupcorr.Epilepsy = [
eeg_connectivity(data_select, ([powerband, '_band']), 'Epilepsy', 'groupcorr', {'T8'});
];
connectivityT8.groupcorr.Syncope = [
eeg_connectivity(data_select, ([powerband, '_band']), 'Syncope', 'groupcorr', {'T8'});
];




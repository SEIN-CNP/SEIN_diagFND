% Before running this script, you have to run diagFND01_loadEEGdata and
% have selected all the subjects you want to use for analysis. 
% In your workspace you should have three files: 
%   - cfg           {1x1 struct} 
%   - dataBase      {1xSubjects struct}
%   - myDataPath    {1x1 struct} 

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

% We choose all channels and the events with eyes closed. 
data_select = eeg_dataselect(dataBase, [], 'eyes closed');

%% Performing frequency analysis 
% Initialize a struct to store the results 
result_analysis = struct();

num_subjects = length(data_select);
for subj = 1:num_subjects
    num_events = length(data_select(subj).sub_event);
    subj_results = struct(); % Initialize a struct for the events per subject 

    for evt = 1:num_events
        data = data_select(subj).sub_event(evt);
        % Getting the mean alpha power per second per channel per event 
        powerband = 'alpha';

        result = eeg_freqanalysis(data, powerband, 'meanpower');
        subj_results(evt).results = result; 
    end
    result_analysis(subj).sub_label = data_select(subj).sub_event(evt).sub_label; 
    result_analysis(subj).events = subj_results;
end

%% Statistical analysis  
% We use the FieldTrip and Statistics and Machine Learning toolbox for this 
% statical analysis, so it is important to have those toolbox installed in Matlab.

% (1) Combine the groups to 3 datasets 
groups = {{'group1_FND_data', 1:2}, ...  % FND patients: subjects 1-2
          {'group2_syn_data', 3}, ...    % Syncope patients: subject 3
          {'group3_epi_data', 4}};   % Epilepsy patients: subject 4
% Iterate over groups and subjects
for g = 1:length(groups)
    group_data = groups{g}{1};    % Group data variable name
    subjects = groups{g}{2};      % Subjects for the current group
    for subj = subjects
        num_events = length(result_analysis(subj).events);
        for evt = 1:num_events
            eval([group_data '{end+1} = result_analysis(subj).events(evt).results;']);
        end
    end
end

% (2) Calculate the relative power between groups (Group 1 vs Group 2 and Group 2 vs Group 3)
meanPowerGroup1 = mean(cell2mat(cellfun(@(x) mean(x, 2), group1_FND_data, 'UniformOutput', false)), 2);  
meanPowerGroup2 = mean(cell2mat(cellfun(@(x) mean(x, 2), group2_syn_data, 'UniformOutput', false)), 2);
meanPowerGroup3 = mean(cell2mat(cellfun(@(x) mean(x, 2), group3_epi_data, 'UniformOutput', false)), 2);
relativePower12 = meanPowerGroup1 ./ meanPowerGroup2;
relativePower13 = meanPowerGroup1 ./ meanPowerGroup3;

% (3) PLotting the relative powers
cfg = [];
cfg.layout = 'EEG1010'; cfg.zlim = 'maxabs'; cfg.colorbar = 'yes'; 
    % Relative power group 1 and 2
    data = []; 
    data.label = eegdata(1).ch(:, 1); 
    data.avg = relativePower12; 
    data.dimord = 'chan'; data.dimord = 'chan_time'; data.time = 1; 
    % Relative power group 1 and 3
    data1 = []; 
    data1.label = eegdata(1).ch(:, 1); 
    data1.avg = relativePower13; 
    data1.dimord = 'chan';  data1.dimord = 'chan_time';  data1.time = 1; 
cfg.parameter = 'avg'; 
cfg.showoutline = 'yes'; % Show the outline of the head

figure(1)
ft_topoplotER(cfg, data);
title(sprintf('Relative %s band power, FND vs Syncope',powerband))
figure(2)
ft_topoplotER(cfg, data1);
title(sprintf('Relative %s band power, FND vs Epilepsy',powerband))


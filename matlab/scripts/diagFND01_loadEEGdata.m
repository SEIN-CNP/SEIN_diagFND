% this script can be used to select subjects and load EEG-data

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

%% patient settings

subjFolders = dir(myDataPath.proj_dirinput);
idx_subjects = contains({subjFolders(:).name},'sub-');
subjects = {subjFolders(idx_subjects).name};
string = [repmat('[%s], ',1,size(subjects,2)-1),'[%s]'];

% select one or multiple subjects
% e.g. [sub-VR01] or [sub-Vr01],[sub-Vr02],[sub-Vr03]. 
% The latter is subdivided into 3 subjects based on the usage of [ and ]

cfg.sub_labelsTmp = input(sprintf(['Select one or more of these subjects: [',string,']: \n'],subjects{:}),'s');
if contains(cfg.sub_labelsTmp,{'[',']'})
    cfg.sub_labels = extractBetween(cfg.sub_labelsTmp,'[',']');
end

% check scans.tsv of each subject whether eyesclosed is present in one of
% the files
nCount = 1; useSubj = cell(1); useFile = cell(1);
for nSubj = 1:size(cfg.sub_labels, 1)
    scans_tsv = read_tsv(fullfile(myDataPath.proj_dirinput,cfg.sub_labels{nSubj},'eeg',...
    [cfg.sub_labels{nSubj},'_scans.tsv']));

    scans = table2struct(scans_tsv);

    % only use files with at least 30s of "eyesclosed"
    if isfield(scans,'eyesclosed')
        if any([scans(:).eyesclosed]>30)
            idxFile = ([scans(:).eyesclosed]>30 & [scans(:).eyesclosed] == max([scans(:).eyesclosed]) );
            useSubj{nCount} = cfg.sub_labels{nSubj};
            useFile{nCount} = scans(idxFile).filename;
            nCount = nCount+1;
        end
    end
end

cfg.useSubj = useSubj;
cfg.useFile = useFile;

% housekeeping
clear idx_subjects idxFile nCount nSubj scans scans_tsv string subjects subjFolders useFile useSubj

%% Load EEGs with eyes open/closed from selected subject(s)

dataBase = load_EEGdata(myDataPath,cfg);

save(fullfile(myDataPath.proj_diroutput,'dataBaseknfDb00010.mat'),"dataBase", '-v7.3')

fprintf('%s is saved.\n ', fullfile(myDataPath.proj_diroutput,'dataBaseknfDb00010.mat'))

%% All subjects selecting input
% [sub-Vr01], [sub-knfDb00001], [sub-knfDb00002], [sub-knfDb00003], [sub-knfDb00004], [sub-knfDb00005], [sub-knfDb00006], [sub-knfDb00007], [sub-knfDb00008], [sub-knfDb00009], [sub-knfDb00010]


%% good luck with writing first analysis :)


% function to read EEG-data into dataBase

function dataBase = load_EEGdata(myDataPath,cfg)

dataPath = myDataPath.proj_dirinput;
dataBase = struct([]);

for nSubj = 1:size(cfg.useSubj,2)
    sub_label = cfg.useSubj{nSubj};
    useFile = cfg.useFile{nSubj};
    
    dataName = fullfile(dataPath,sub_label,'eeg',...
        [useFile, '.eeg']);
   
    eeg_data = ft_read_data(dataName,'dataformat','brainvision_eeg');
    eeg_header = ft_read_header(dataName);

    % load events
    eventsName = replace(dataName,'eeg.eeg','events.tsv');
    tb_events = readtable(eventsName,'FileType','text','Delimiter','\t');

    % load channels
    channelsName = replace(dataName,'eeg.eeg','channels.tsv');
    tb_channels = readtable(channelsName,'FileType','text','Delimiter','\t');
    idx_ch_incl = strcmp(tb_channels.type,'EEG');

    tb_channels = tb_channels(idx_ch_incl,:);
    ch_incl = tb_channels.name;

    data = eeg_data(idx_ch_incl,:);

    dataBase(nSubj).sub_label = sub_label;
    dataBase(nSubj).dataName = dataName;
    dataBase(nSubj).eeg_header = eeg_header;
    dataBase(nSubj).tb_events = tb_events;
    dataBase(nSubj).tb_channels = tb_channels;
    dataBase(nSubj).ch = ch_incl;
    dataBase(nSubj).data = data;
    fprintf('...Subject %s has been run...\n',sub_label)
end

disp('All subjects are loaded')
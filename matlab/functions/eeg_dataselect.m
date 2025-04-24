%% Selecting channel(s) and specific timeframes or events and ordening the channels in the same manner

function dataselect = eeg_dataselect(eegdata, channels, event, eventtime, timeframe)

 % INPUTS:
%   eegdata:      The dataBase.mat file composed with diagFND01_loadEEGdata.m and accompanying
%                 participants.tsv, use to load: 
%                    >> load(fullfile(myDataPath.proj_diroutput,'dataBase.mat'));
%                    >> participants = readtable(fullfile(myDataPath.proj_dirinput,'participants.tsv'), ...
%                                       'FileType', 'text', 'Delimiter', '\t');
%   channels:     Cell array of selected EEG channels to plot (e.g., {'Fp1', 'C4', 'P8'}).
%                 Default: All channels.
%   event:        A string specifying the selected event(s) (e.g., 'eyes closed' or 
%                 {'eyes closed', 'eyes opened'}).
%                 Default: Entire time frame.
%   timeframe:    A 2-element vector specifying the start and end times in
%                 seconds for one or more timeframes (e.g., [50, 100] or [50 100; 150 200]). 
%                 Only applicable when no event is selected.
%                 Default: No specific timeframe, entire dataset is used.

 % OUTPUT:
% A structure array where each element corresponds to a subject, and each
% subject contains a structure with details about the events or timeframes.
% The structure is organized as follows:
%   eeg_struct
%       ├── sub_event{sub-01}   
%       ├── sub_event{sub-02}    
%       │   ├── sub_label:   'sub-02'  
%       |   ├── diag_label:  'FND'       
%       │   ├── event_label: 'Timeframe 250-300 sec' 
%       │   ├── eeg_header:   [1×1 struct] 
%       │   ├── tb_channels:  [25×10 table] 
%       │   ├── ch:           {25×1 cell}         
%       │   ├── data:         [25×15361 double] 
%       |   |
%       |   ├── sub_label:   'sub-02'  
%       │   ├── event:       'event2'         
%       │   ├── event_label: 'Timeframe 450-500 sec'    
%       │   └── ...
%       ├── sub_event{sub-03}    
%       ├── ...
%       └── ...
% Calling a specific event goes then like: eeg_struct(2).sub_event(1) for
% event1 of sub-02 (as shown above). 

% Set default empty arrays for missing inputs 
    if nargin < 5, timeframe = []; end
    if nargin < 4, eventtime = 0; end
    if nargin < 3, event = []; end
    if nargin < 2, channels = []; end

subjects = 1:length(eegdata);
selected_data = eegdata(subjects);

% eeg_table_data = cell(length(selected_data), 2); % Start with sub_label and tb_channels
dataselect = struct([]);

for subj = 1:length(selected_data)
    subject = eegdata(subj);
    eeg_data = subject.data; 
    Fs = subject.eeg_header.Fs; 
    [~, nSamples] = size(eeg_data); 

    selected_channels = find(contains(subject.ch,channels,"IgnoreCase",true));
    existing_ch = subject.ch(selected_channels);

    % Get the selected range(s) of time, the timeframe vector only works if there are
    % no events selected. 
    events = subject.tb_events;  
    event_samples = {};
    if isempty(event) 
        if isempty(timeframe) 
            num_events = 1;
            event_samples{1} = 1:nSamples;
        else 
            num_events = size(timeframe, 1);
            for tf = 1:num_events
                event_samples{tf} = (timeframe(tf, 1)*Fs):(timeframe(tf, 2)*Fs);
                event_labels{tf} = sprintf('Timeframe %d-%d sec', ...
                                            timeframe(tf, 1), timeframe(tf, 2));
            end
        end
    else   
        if ischar(event) || isstring(event)
            event = {event}; 
        end
        num_events = 0;
        hypervent_events = events(strcmp(events.trial_type, 'hyperventilation'), :);
        for evt = 1:length(event)
            selected_events = events(strcmp(events.trial_type, event{evt}), :); 
            for nEvt = 1:height(selected_events)
                s_start = selected_events.s_start(nEvt);
                s_stop = selected_events.s_stop(nEvt);
                event_duration = s_stop - s_start; 
                hypervent = strcmp(selected_events.trial_type{nEvt}, 'hyperventilation');
                if ~hypervent 
                    overlap = false; 
                    for hv = 1:height(hypervent_events)
                        hv_start = hypervent_events.s_start(hv);
                        hv_stop = hypervent_events.s_stop(hv);
                        if (hv_stop < s_stop && hv_start > s_start)
                            overlap = true; 
                            break; 
                        end
                    end
                end

                if ~overlap && event_duration >= eventtime * Fs
                    num_events = num_events + 1;
                    event_samples{num_events} = s_start:s_stop; 
                    event_labels{num_events} = selected_events.trial_type(nEvt); 
                end              
            end
        end
    end
                

    % Create an array of event structs for this subject
    subj_array = struct([]);
    for ev = 1:num_events
        % Define standard channel order
        if isempty(channels)
            standard_ch_order = {'Fp1', 'Fp2', 'F9', 'F7', 'F3', 'Fz', 'F4', 'F8', 'F10', ...
                        'T7', 'C3', 'Cz', 'C4', 'T8', 'P9', 'P7', 'P3', 'Pz', 'P4', 'P8', 'P10', ...
                        'O1', 'O2', 'FT11', 'FT12'};
            % Find standard and extra channels
            [is_std, idx_std] = ismember(lower(existing_ch), lower(standard_ch_order));
            extra_ch = existing_ch(~is_std);
            extra_ch = sort(extra_ch); 
    
            ch_order = [standard_ch_order, extra_ch];
        else
            ch_order = channels;
        end
            
        % Reorder channels (standard + extra sorted)
        ordered_ch = ch_order(:);
        ordered_tb = cell(length(ch_order), size(subject.tb_channels, 2));
        ordered_data = NaN(length(ch_order), length(event_samples{ev}));

        % Compute the label for diagnosis per subject
        diag_label = 'unknown';
        participants = evalin('base', 'participants');
        idx = strcmp(participants.participant_id, subject.sub_label);
        if any(idx)
            diag_label = participants.diag_label{idx};
        end

        % Fill standard channels
        for ch_place = 1:length(ch_order)
            match_idx = find(strcmpi(existing_ch, ch_order{ch_place}));
            if ~isempty(match_idx)
                ordered_tb(ch_place, :) = table2cell(subject.tb_channels(selected_channels(match_idx), :));
                ordered_data(ch_place, :) = eeg_data(selected_channels(match_idx), event_samples{ev});
            else
                ordered_tb(ch_place, :) = {[]};
            end
        end

        % Populate the structure for this subject and event
        subj_array(ev).sub_label    = subject.sub_label;
        subj_array(ev).diag_label   = diag_label;
        subj_array(ev).event_label  = event_labels{ev};
        subj_array(ev).eeg_header   = subject.eeg_header;
        subj_array(ev).tb_channels  = cell2table(ordered_tb, 'VariableNames', subject.tb_channels.Properties.VariableNames);
        subj_array(ev).ch           = ordered_ch;
        subj_array(ev).data         = ordered_data;

    end

    % Store the event array in the main struct for each subject
    dataselect(subj).sub_event = subj_array;
end

end

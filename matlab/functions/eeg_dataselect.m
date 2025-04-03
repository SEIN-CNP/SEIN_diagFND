%% Selecting channel(s) and specific timeframes or events 

function dataselect = eeg_dataselect(eegdata, channels, event, timeframe)

 % INPUTS:
%   eegdata:      The dataBase.mat file composed with diagFND01_loadEEGdata.m, 
%                 use to load: load(fullfile(myDataPath.proj_diroutput,'dataBase.mat'));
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
%       │   ├── event:       'event1'         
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
    if nargin < 4, timeframe = []; end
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

        % Get the selected channels 
        if isempty(channels)
            channels = subject.ch;
        end
        selected_channels = find(contains(subject.ch,channels,"IgnoreCase",true));
        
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
        for evt = 1:length(event)
            selected_events = events(strcmp(events.trial_type, event{evt}), :); 
            for nEvt = 1:height(selected_events)
                num_events = num_events + 1;
                event_samples{num_events} = selected_events.s_start(nEvt):selected_events.s_stop(nEvt); 
                event_labels{num_events} = selected_events.trial_type(nEvt); 
                
            end
        end
    end

   % Create an array of event structs for this subject
    subj_array = struct([]);

    for ev = 1:num_events
        subj_array(ev).sub_label = subject.sub_label;
        subj_array(ev).event = sprintf('event%d', ev);
        if ~isempty(event)
            subj_array(ev).event_label = event_labels{ev};
        else
            subj_array(ev).event_label = sprintf('Full Recording');
        end
        subj_array(ev).eeg_header = subject.eeg_header;
        subj_array(ev).tb_channels = subject.tb_channels(selected_channels, :);
        subj_array(ev).ch = subject.ch(selected_channels, :);
        subj_array(ev).data = eeg_data(selected_channels, event_samples{ev});
    end

    % Store the event array in the main struct
    dataselect(subj).sub_event = subj_array;
end

end

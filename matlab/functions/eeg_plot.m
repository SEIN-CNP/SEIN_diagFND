%% Plotting EEG from dataBase (BIDS) 

function eeg_plot(myDataPath, subjects, channels, event, timeframe)

 % INPUTS:
%   myDataPath:   Path to the data directory containing patient files and dataBase.
%   subjects:     Specifies the subjects to include in analysis as a numeric array 
%                 (e.g., 1 or [1, 3, 5]).
%                 Default: All subjects in dataBase.
%   channels:     Cell array of selected EEG channels to plot (e.g., {'Fp1', 'C4', 'P8'}).
%                 Default: All channels.
%   event:        A string specifying the selected event (e.g., 'eyes closed').
%                 Default: Entire time frame.
%   timeframe:    A 2-element vector specifying the start and end times in seconds 
%                 (e.g., [50, 100]). Only applicable when no event is selected.
%                 Default: No specific timeframe, entire data is used.

 % OUTPUT:
%   A single figure per subject displaying the EEG plots for the selected channels and/or events.

% Load the dataBase.mat composed with diagFND01_loadEEGdata.m via the diagFND_personalDataPath.m 
load(fullfile(myDataPath.proj_diroutput,'dataBase.mat'));

% Get selected data based on the subjects in the input 
if isempty(subjects)
    subjects = 1:length(dataBase);
end
selected_data = dataBase(subjects);

% Plot for every subject in a individual figure
for subj = 1:length(selected_data)
    subject = dataBase(subj);
    eeg_data = subject.data; 
    Fs = subject.eeg_header.Fs; 
    [~, nSamples] = size(eeg_data); 
    
    % Get the selected channels 
    if isempty(channels)
        channels = subject.ch;
    end
    selected_channels = find(contains(subject.ch,channels,"IgnoreCase",true));
    num_channels = length(selected_channels); % y length 
    
    % Get the selected range(s) of time, the timeframe vector only works if there are
    % no events selected. 
    events = subject.tb_events;  
    if isempty(event)
        if isempty(timeframe)
            num_events = 1;
            event_samples{1} = 1:nSamples;
        else 
            num_events = 1;
            event_samples{1} = (timeframe(1)*Fs):(timeframe(2)*Fs);
        end
    else   
        selected_events = events(strcmp(events.trial_type, event), :); 
        event_samples = [];
        num_events = 0;
        for nEvt = 1:height(selected_events)
            event_samples{nEvt} = selected_events.s_start(nEvt):selected_events.s_stop(nEvt); 
            num_events = num_events + 1;   
        end
    end
    
    % Plotting the results with on the rows the channels and in column the
    % (possible) selected events. 
    figure(subj);   
    hold on;
        for ch = 1:num_channels
            sel_ch = selected_channels(ch);
            for ev = 1:num_events
                subplot(num_channels, num_events, (ch-1)*num_events + ev);
                x = event_samples{1, ev};
                    time = x / Fs;
                y = eeg_data(sel_ch, x);
                plot(time, y);
                xlabel('Time (s)');
                ylabel(channels{ch});
                xlim tight
                grid on;
                zoom on;
                pan on;
                if ~isempty(event)
                    title(sprintf('Event %d', ev));
                end
            end
        end
    sgtitle(sprintf('EEG %s %s', subject.sub_label, event)); 
    hold off;
end

end 


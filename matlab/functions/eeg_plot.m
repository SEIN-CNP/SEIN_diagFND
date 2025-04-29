%% Plotting EEG from dataBase (BIDS) 

function eeg_plot(eegdata, dataset, subjects, channels, event, timeframe)

 % INPUTS:
%   eegdata:      The dataBase.mat file composed with diagFND01_loadEEGdata.m, 
%                 use to load: load(fullfile(myDataPath.proj_diroutput,'dataBase.mat'));
%   subjects:     Specifies the subjects to include in analysis as a numeric array 
%                 (e.g., 1 or [1, 3, 5] or [1:5]).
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

% Set default empty arrays for missing inputs 
    if nargin < 6, timeframe = []; end
    if nargin < 5, event = []; end
    if nargin < 4, channels = []; end
    if nargin < 3, subjects = []; end

% Get selected data based on the subjects in the input 
if isempty(subjects)
    subjects = 1:length(eegdata);
end

% Plot for every subject in a individual figure
for subj = 1:length(subjects)
    subject = eegdata(subjects(subj));
    eeg_data = subject.(dataset); 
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
    if isempty(event)
        if isempty(timeframe)
            num_events = 1;
            event_samples{1} = 1:nSamples;
        else 
            num_events = 1;
            event_samples{1} = (timeframe(1)*Fs):(timeframe(2)*Fs);
        end
    else   
        events = subject.tb_events; 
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
    num_channels = length(selected_channels);
    offset = max(abs(eeg_data(:))) * 0.8; %
    margin = offset * 2; 
    scale_factor = 2; 
    
    for ev = 1:num_events
        subplot(1, num_events, ev); 
        hold on;
        for ch = 1:num_channels
            sel_ch = selected_channels(ch);
            x = event_samples{1, ev};
            time = x / Fs;
            y = eeg_data(sel_ch, x) * scale_factor - ch * offset; 
            plot(time, y, 'k'); 
            text(time(1), -ch * offset, channels{ch}, 'FontSize', 10, 'FontWeight', 'bold', 'VerticalAlignment', 'bottom');
        end
        ylabel('EEG Channels');
        xlabel('Time (s)');
        title(sprintf('Event %d', ev));
        grid on;
        axis tight;
        ylim([-num_channels * offset - margin, margin]); 
        set(gca, 'YTick', []); 
        hold off;
    end
    
    sgtitle(sprintf('EEG %s %s', subject.sub_label, event));
    hold off;
end

end 


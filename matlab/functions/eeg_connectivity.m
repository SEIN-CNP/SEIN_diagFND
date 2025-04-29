function output = eeg_connectivity(datastruct, dataset, group, option, channel)

 % INPUTS:
%   datastruct: The structure containing EEG results for each subject. This should be 
%               structured as datastruct(subj).sub_event(evt).dataset. Usable after selecting 
%               a datastruct preprocessed with eeg_dataselect.
%   dataset:    The name of the field with the data to be used for the analysis. 
%   group:      Selecting the group for which you want the connectivity accumulated. 
%   option:     A string specifying the type of connectivity calculation:
%               - 'AEC'     = Amplitude Envelope Correlation with a seed channel
%               - 'corr'    = Pearson correlation with a seed channel
%   channel:    Only for 'seed-based', this should be a single channel index or 
%               label that acts as the seed channel (e.g., {'P4'}).

 % OUTPUT:
%   A {subjectx3} cell containing rows with:
%   - sub_label
%   - diag_label
%   - connectivity matrix or table
%
% - For 'AEC', this is a matrix of the amplitude envelopes between the 
%   seed channel and other channels.
% - For 'corr', this is a matrix where each row corresponds to the 
%   correlation between the seed channel and other channels.



num_subjects = numel(datastruct);
num_channels = size(datastruct(1).sub_event(1).data, 1);  
channel_labels = datastruct(1).sub_event(1).ch;  
output = {};

% group_mode = contains(option, 'group', 'IgnoreCase', true);
all_connectivities = [];  


for subj = 1:num_subjects
    events = datastruct(subj).sub_event;  
    
    % Check the diagnostic label of the subject with the input group
    if strcmpi(events(1).diag_label, group)
        subject_label = events(1).sub_label;
        diag_label = events(1).diag_label;
        num_events = numel(events);

        seed_idx = find(contains(channel_labels,channel,"IgnoreCase",true));
        if isempty(seed_idx)
            error('Seed channel not found: %s', channel{1});
        end

        % Collect connectivity values for each event
        event_connectivity = zeros(num_events, num_channels);
        for evt = 1:num_events
            eegdata = events(evt).(dataset);

            switch option
                case {'AEC', 'groupAEC'}
                    % Compute the amplitude envelopes
                    envelopes = abs(hilbert(double(eegdata)'))';  
                    seed_env = envelopes(seed_idx, :);
    
                    % Compute the correlation between the seed and all other channels
                    for ch = 1:num_channels
                        event_connectivity(evt, ch) = corr(seed_env', envelopes(ch, :)');
                    end    
    
                case {'corr', 'groupcorr'}
                    % Find seed channel
                    seed_data = double(eegdata(seed_idx, :));
                    
                    % Compute the correlation between the seed and all other channels
                    for ch = 1:num_channels
                        ch_data = double(eegdata(ch, :));
                        event_connectivity(evt, ch) = corr(seed_data', ch_data');
                    end
    
                otherwise
                    error('Unknown option: %s, choose AEC, corr, groupAEC or groupcorr', option);
            end
        end

        median_connectivity = median(event_connectivity, 1);

        if contains(option, 'group', 'IgnoreCase', true)
            all_connectivities = [all_connectivities; median_connectivity];
        else
            % Set the labels in the output 
            output{end + 1, 1} = subject_label;
            output{end, 2} = diag_label;
    
            % Make a table for the connectivity 
            connectivity_table = {};
            row_idx = 1;
            for ch = 1:num_channels
                    connectivity_table{row_idx, 1} = channel_labels{seed_idx};
                    connectivity_table{row_idx, 2} = channel_labels{ch};
                    connectivity_table{row_idx, 3} = median_connectivity(ch);
                    row_idx = row_idx + 1;
            end

            % Store the results in the output
            output{end, 3} = connectivity_table;
        end
    end
end
    % Group-level output
    if ~isempty(all_connectivities)
        group_median = median(all_connectivities, 1);
        connectivity_table = {};
        for ch = 1:num_channels
            connectivity_table{ch, 1} = channel_labels{seed_idx};
            connectivity_table{ch, 2} = channel_labels{ch};
            connectivity_table{ch, 3} = group_median(ch);
        end
        output = connectivity_table;
    end

end


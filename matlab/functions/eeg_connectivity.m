function output = eeg_connectivity(datastruct, dataset, group, option, channel)

 % INPUTS:
%   datastruct: The structure containing EEG results for each subject. This should be 
%               structured as datastruct(subj).sub_event(evt).dataset. Usable after selecting 
%               a datastruct preprocessed with eeg_dataselect.
%   dataset:    The name of the field with the data to be used for the analysis. 
%   group:      Selecting the group for which you want the connectivity accumulated. 
%   option:     A string specifying the type of connectivity calculation:
%               - 'AEC'         = Amplitude Envelope Correlation
%               - 'seed-based'  = Pearson correlation with a seed channel
%   channel:    Only for 'seed-based', this should be a single channel index or 
%               label that acts as the seed channel (e.g., {'P4'}).

 % OUTPUT:
% A {subjectx3} cell containing rows with the sub_label, the diag_label
% and the connectivity calculation output. 
% - For 'AEC', this is the correlation matrix of the amplitude envelopes 
%   of the selected channels.
% - For 'seed-based', this is a matrix where each row corresponds to the 
%   correlation between the seed channel and other channels.
% The matrix is calculated across all the subjects and events in the input data.
% The matrix has the following properties:
% - Size (channels x channels) for 'AEC'
% - Size (1 x channels) for 'seed-based', where the seed channel's correlation 
%   with all other channels is computed.


num_subjects = numel(datastruct);
num_channels = size(datastruct(1).sub_event(1).data, 1);  
channel_labels = datastruct(1).sub_event(1).ch;  
output = {};

for subj = 1:num_subjects
    subject_event = datastruct(subj).sub_event(1);  
    
    % Check the diagnostic label of the subject with the input group
    if strcmp(subject_event.diag_label, group)
        subject_label = subject_event.sub_label;
        diag_label = subject_event.diag_label;
        eegdata = subject_event.(dataset);

        switch option
            case 'AEC'
                % Amplitude Envelope Correlation
                amp_env = abs(hilbert(double(eegdata(1:num_channels, :))));  
                corr_matrix = corr(amp_env');  % Compute the correlation matrix

                % Store the results in the output
                output{end + 1, 1} = subject_label;
                output{end, 2} = diag_label;
                output{end, 3} = corr_matrix;

            case 'seed-based'
                % Seed-based Connectivity
                seed_idx = find(contains(channel_labels,channel,"IgnoreCase",true));
                seed_data = double(eegdata(seed_idx, :));
                all_corrs = zeros(1, num_channels);  % Initialize the correlation array
                
                % Compute the correlation between the seed and all other channels
                for ch = 1:num_channels
                    if ch ~= seed_idx
                        ch_data = double(eegdata(ch, :));
                        all_corrs(ch) = corr(seed_data', ch_data');
                    end
                end
                
                % Store the results in the output
                output{end + 1, 1} = subject_label;
                output{end, 2} = diag_label;
                % Make a table for the connectivity 
                connectivity_table = {};
                row_idx = 1;
                for ch = 1:num_channels
                    if ch ~= seed_idx
                        connectivity_table{row_idx, 1} = [channel_labels{seed_idx}, '-', channel_labels{ch}];
                        connectivity_table{row_idx, 2} = all_corrs(ch);
                        row_idx = row_idx + 1;
                    end
                end
                output{end, 3} = connectivity_table;

            otherwise
                error('Unknown option: %s', option);
        end
    end
end
end


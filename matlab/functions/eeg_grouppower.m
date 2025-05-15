%% Frequency power analysis for different sets of subjects or between groups

function output = eeg_grouppower(datastruct, dataset, option, groups)

 % INPUTS:
%   datastruct: The structure containing EEG results for each subject. This should be 
%               structured as datastruct(subj).sub_event(evt).dataset. Usable after selecting 
%               a datastruct preprocessed with eeg_dataselect.
%   dataset:    The name of the field with the data to be used for the analysis. 
%   option:     Defines the type of output to calculate:
%               'mean'      = returns the average power per channel per subject
%               'meangroup' = returns the average power per channel per group.
%               'relative'  = returns the relative power between specified group pairs.
%   groups:     (Optional) Only used if option is set to 'relative'. Cell array that 
%               specifies which group comparisons to make, e.g. {{'patient', 'controle'}}
%               Default: all pairwise comparisons between defined groups.

 % OUTPUT:
% Depending on the selected option:
% - If 'mean': returns a struct where for each diag_label there is a struct
%   containing the mean of each channel per subject of that group. 
% - If 'meangroup': returns a struct where for each diag_label there is a
%   cell array containing the mean of each channel for that group
% - If 'relative': returns a (1x1 struct) where the field is a comparison label 
%   (e.g., 'FND_vs_Syncope') and the value contains the element-wise ratio of mean power 
%   between the two groups (group1 ./ group2) per channel

% Setting empty constructs for the function
group_data = {};
group_labels = {};
group_mean = {};
group_mean_labels = {};
group_subj = {};
relativepower = {};
relative_labels = {};
diag_labels = {};

% Compute means per subject 
for subj = 1:length(datastruct)
    subject_events = datastruct(subj).sub_event;  

    % Get the labels of the first event of a subject
    diag_label = subject_events(1).diag_label;
    sub_label = subject_events(1).sub_label;

    % Add new column per new diag_label
    if ~ismember(diag_label, diag_labels)
        diag_labels{end+1} = diag_label;
    end
    
    % Collect the mean of all events for this subject
    comb_dataset = cat(2, subject_events.(dataset));  
    comb_dataset = cell2mat(comb_dataset);
    subj_mean = median(comb_dataset, 2);

    % Store in cell array with label
    group_data{end+1,1} = subj_mean;
    group_labels{end+1,1} = diag_label;
    group_subj{end+1,1} = sub_label;
end

% Compute group means per diagnosis
for diag = 1:length(diag_labels)
    diag_label = diag_labels{diag};
    subject_idx = strcmp(group_labels, diag_label);
    subject_group = group_data(subject_idx);

    all_subjects_matrix = cat(2, subject_group{:});  
    group_mean{end+1,1} = median(all_subjects_matrix, 2);
    group_mean_labels{end+1,1} = diag_label;
end

switch lower(option)
    case 'mean'
       output = [group_subj, group_labels, group_data];
    case 'meangroup'
       output = [group_mean_labels, group_mean];
    case 'relative'
    for gr = 1:length(groups)
        g1 = groups{gr}{1};
        g2 = groups{gr}{2};
        
        % Find corresponding rows for g1 and g2 in group_mean
        idx_g1 = find(strcmp(group_mean_labels, g1));
        idx_g2 = find(strcmp(group_mean_labels, g2));
        
        if ~isempty(idx_g1) && ~isempty(idx_g2)
            mean_g1 = group_mean{idx_g1};  
            mean_g2 = group_mean{idx_g2};  
            relativepower{end+1,1} = log(mean_g1 ./ mean_g2);
            relative_labels{end+1,1} = [g1, '_vs_', g2];
        else
            warning('One of the groups (%s or %s) not found in group definitions.', g1, g2);
        end
    end
    output = [relative_labels, relativepower];

    otherwise
    error('Invalid option. Use ''mean'', ''meangroup'' or ''relative''.');
end
            


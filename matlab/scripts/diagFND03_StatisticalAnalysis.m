%% Statistical analysis of the results of the signalanalysis
% Make an empty struct for the results 
stat_results = struct();
load('custom_topomap.mat')

%% (1) Set the variables, choose the groups to compare
% Load for the connectivity P10
% var1_group = connectivityP10.corr(strcmp(connectivityP10.corr(:,2), 'FND'), 3); 
% var2_group = connectivityP10.corr(strcmp(connectivityP10.corr(:,2), 'epilepsy'), 3); 
% var3_group = connectivityP10.corr(strcmp(connectivityP10.corr(:,2), 'syncope'), 3);

% Load for connectivity T8
var1_group = connectivityT8.corr(strcmp(connectivityT8.corr(:,2), 'FND'), 3); 
var2_group = connectivityT8.corr(strcmp(connectivityT8.corr(:,2), 'epilepsy'), 3); 
var3_group = connectivityT8.corr(strcmp(connectivityT8.corr(:,2), 'syncope'), 3);

% Load for mean of groups
% varX_group = groupanalysis.(['subjmean_', powerband])(strcmp(groupanalysis.(['subjmean_', powerband])(:,2), 'FND'), 3); 
% varX_group = groupanalysis.(['subjmean_', powerband])(strcmp(groupanalysis.(['subjmean_', powerband])(:,2), 'epilepsy'), 3); 
% varX_group = groupanalysis.(['subjmean_', powerband])(strcmp(groupanalysis.(['subjmean_', powerband])(:,2), 'syncope'), 3);

% Name the submap for the specific results
result_name = 'T8connectivityFNDvsEpi';
powerband = 'alpha'; 

%% (2) Statistical analysis
num_var1_group = length(var1_group);
num_var2_group = length(var2_group);

num_channels = length(var1_group{1}); % Every subject needs the same number of channels

% Ranksum per channel
for ch = 1:num_channels
    data_var1_group = nan(num_var1_group, 1);
    
    % Channel data for Group 1
    for subj = 1:num_var1_group
        data_var1_group(subj) = var1_group{subj}{ch,3}; 
    end
    % Channel data for Group 2
    for subj = 1:num_var2_group
        data_var2_group(subj) = var2_group{subj}{ch,3}; 
    end
    
    % Perform the Mann-Whitney U test using ranksum function of StatisticalToolbox in Matlab 
    % For Group1 vs Group2 
    [p_value12, ~, stats12] = ranksum(data_var1_group, data_var2_group);
    U_statistic12_var1 = stats12.ranksum - (num_var1_group*(num_var1_group+1))/2;
    U_statistic12_var2 = num_var1_group*num_var2_group - U_statistic12_var1;    

    % Compute medians and IQRs group 1
    median_var1 = median(data_var1_group);
    q1_var1 = prctile(data_var1_group, 25);
    q3_var1 = prctile(data_var1_group, 75);
    iqr_var1 = q3_var1 - q1_var1;    

    % Compute medians and IQRs group 2
    median_var2 = median(data_var2_group);
    q1_var2 = prctile(data_var2_group, 25);
    q3_var2 = prctile(data_var2_group, 75);
    iqr_var2 = q3_var2 - q1_var2; 

    % Store the results
    stat_results.(result_name)(ch).channel = connectivityP10.corr{1,3}{ch,2};
    stat_results.(result_name)(ch).p_value = p_value12;
    stat_results.(result_name)(ch).rank_sum_statistic = stats12.ranksum; 
    stat_results.(result_name)(ch).U_statistic_var1 = U_statistic12_var1; 
    stat_results.(result_name)(ch).U_statistic_var2 = U_statistic12_var2;
    stat_results.(result_name)(ch).median_var1 = median_var1;
    stat_results.(result_name)(ch).iqr_var1 = [q1_var1, q3_var1];
    stat_results.(result_name)(ch).median_var2 = median_var2;
    stat_results.(result_name)(ch).iqr_var2 = [q1_var2, q3_var2];
end

%% (3) Plot results for specific channel
%% (3.1) Plot the alpha band activity
% Load the means
var1_mean = groupanalysis.(['subjmean_', powerband])(strcmp(groupanalysis.(['subjmean_', powerband])(:,2), 'FND'), 3); 
var2_mean = groupanalysis.(['subjmean_', powerband])(strcmp(groupanalysis.(['subjmean_', powerband])(:,2), 'epilepsy'), 3); 
var3_mean = groupanalysis.(['subjmean_', powerband])(strcmp(groupanalysis.(['subjmean_', powerband])(:,2), 'syncope'), 3);

num_var1_group = length(var1_mean);
num_var2_group = length(var2_mean);
num_var3_group = length(var3_mean);

% Name the channel you want the boxplot of 
channel_name = 'P3';
channel_index = find(strcmp(lay.label, channel_name));
if isempty(channel_index)
    error('Channel not found.');
end

channel_data_mean_var1 = [];
channel_data_mean_var2 = [];
channel_data_mean_var3 = [];
for subj = 1:length(var1_mean)
    channel_data_mean_var1 = [channel_data_mean_var1; var1_mean{subj,1}(channel_index)];  % For group 1
end
for subj = 1:length(var2_mean)
    channel_data_mean_var2 = [channel_data_mean_var2; var2_mean{subj,1}(channel_index)];  % For group 2
end
for subj = 1:length(var3_mean)
    channel_data_mean_var3 = [channel_data_mean_var3; var3_mean{subj,1}(channel_index)];  % For group 3
end

figure;
hold on;
% Boxplot showing the distribution for both groups (set names in labels if relevant
boxplot([channel_data_mean_var1; channel_data_mean_var2; channel_data_mean_var3], ...
    [ones(num_var1_group, 1); 2*ones(num_var2_group, 1); 3*ones(num_var3_group, 1)], ...
    'Labels', {'FND', 'Epilepsy', ' Syncope'}, 'Whisker', 1.5);
ylabel('Alpha Power (\muV^2)', 'FontSize', 15);
title(sprintf('%s', channel_name), 'FontSize', 20);

grid on
hold off;

%% (3.2) Plot the connectivity
% NOTE: Load first the selected variables for the connectivity in PART 1
% Name the channel you want the boxplot of 
seed_channel = 'T8'; % must match the loaded variables 
channel_connect = {'P9'};

num_var1_group = length(var1_group);
num_var2_group = length(var2_group);
num_var3_group = length(var3_group);

field_name = ['connectivity', seed_channel];
channel_table = eval([field_name, '.corr{1,3}']);

for ch = 1:length(channel_connect)
    channel_name = channel_connect(ch);
    channel_index = find(strcmp(channel_table(:,2), channel_name));
    if isempty(channel_index)
        error('Channel not found.');
    end
    
    channel_data_connect_var1 = [];
    channel_data_connect_var2 = [];
    channel_data_connect_var3 = [];
    for subj = 1:length(var1_group)
        channel_data_connect_var1 = [channel_data_connect_var1; var1_group{subj,1}{channel_index,3}];  % For group 1
    end
    for subj = 1:length(var2_group)
        channel_data_connect_var2 = [channel_data_connect_var2; var2_group{subj,1}{channel_index,3}];  % For group 2
    end
    for subj = 1:length(var3_group)
        channel_data_connect_var3 = [channel_data_connect_var3; var3_group{subj,1}{channel_index,3}];  % For group 3
    end
    
    figure;
    hold on;
    % Boxplot showing the distribution for both groups (set names in labels if relevant
    boxplot([channel_data_connect_var1; channel_data_connect_var2; channel_data_connect_var3], ...
        [ones(num_var1_group, 1); 2*ones(num_var2_group, 1); 3*ones(num_var3_group, 1)], ...
        'Labels', {'FND', 'Epilepsy', ' Syncope'}, 'Whisker', 1.5);
    ylabel('Connectivity', 'FontSize', 15);
    title(sprintf('%s-%s', seed_channel, channel_connect{ch}),'FontSize', 20);
    grid on
    hold off;
end

%% (4) Plotting the topographical maps
%% Relative power between groups
% Configure the layout for plotting
cfg = [];
cfg.layout = lay;
cfg.zlim = 'maxabs'; 
cfg.colorbar = 'yes'; 
cfg.parameter = 'avg'; 
cfg.showoutline = 'yes';  % Show outline of the head
cfg.marker = 'labels'; 
cfg.markerfontsize = 10;
cfg.comment = 'no'; 

data = []; 

% Choose data for relative power
data.avg = groupanalysis.FNDepilepsy{1, 2}; 
% data.avg = groupanalysis.FNDsyncope{1, 2}; 
% data.avg = groupanalysis.epilepsysyncope{1, 2}; 

% Choose data for connectivity P10 or T8
% data.avg = cell2mat(connectivityP10.groupcorr.FND(:,3)); 
% data.avg = cell2mat(connectivityP10.groupcorr.Epilepsy(:,3)); 
% data.avg = cell2mat(connectivityP10.groupcorr.Syncope(:,3)); 
% data.avg = cell2mat(connectivityT8.groupcorr.FND(:,3)); 
% data.avg = cell2mat(connectivityT8.groupcorr.Epilepsy(:,3)); 
% data.avg = cell2mat(connectivityT8.groupcorr.Syncope(:,3)); 

data.label = lay.label; 
data.dimord = 'chan_time'; 
data.time = 0; 
data.fsample   = 1;  

% Plot 
ft_topoplotER(cfg, data);

title(sprintf('FND vs Epilepsy')) % Title relative power
colormap('turbo'); % Only for relative power
clim([-1.5 1.5]); % Limits for relative power

% title(sprintf('FND')) % Title connectivity
% clim([0 1]) % Limits for connectivity















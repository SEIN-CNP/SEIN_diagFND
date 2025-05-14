%% Statistical analysis of the results of the signalanalysis
% Make an empty struct for the results 
stat_results = struct();

%% (1) Mann Whitney U test, Connectivity 
%% (1.1) Connectivity P10
% Load for the connectivity
P10connect_gr1 = connectivityP10.corr(strcmp(connectivityP10.corr(:,2), 'FND'), 3); 
P10connect_gr2 = connectivityP10.corr(strcmp(connectivityP10.corr(:,2), 'epilepsy'), 3); 
P10connect_gr3 = connectivityP10.corr(strcmp(connectivityP10.corr(:,2), 'syncope'), 3);

num_P10connect_gr1 = length(P10connect_gr1);
num_P10connect_gr2 = length(P10connect_gr2);
num_P10connect_gr3 = length(P10connect_gr3);

num_channels = length(P10connect_gr1{1}); % Every subject needs the same number of channels

% Ranksum per channel
for ch = 1:num_channels
    data_P10connect_gr1 = nan(num_P10connect_gr1, 1);
    data_P10connect_gr2 = nan(num_P10connect_gr2, 1);
    data_P10connect_gr3 = nan(num_P10connect_gr3, 1);
    
    % Channel data for Group 1
    for subj = 1:num_P10connect_gr1
        data_P10connect_gr1(subj) = P10connect_gr1{subj}{ch,3}; 
    end
    % Channel data for Group 2
    for subj = 1:num_P10connect_gr2
        data_P10connect_gr2(subj) = P10connect_gr2{subj}{ch,3}; 
    end
        % Channel data for Group 3
    for subj = 1:num_P10connect_gr3
        data_P10connect_gr3(subj) = P10connect_gr3{subj}{ch,3}; 
    end
    
    % Perform the Mann-Whitney U test using ranksum function of StatisticalToolbox in Matlab 
    % For Group1 (FND) vs Group2 (Epilepsy)
    [p_value12, ~, stats12] = ranksum(data_P10connect_gr1, data_P10connect_gr2);
    U_statistic12_fnd_conn = stats12.ranksum - (num_P10connect_gr1*(num_P10connect_gr1+1))/2;
    U_statistic12_epi_conn = num_P10connect_gr1*num_P10connect_gr2 - U_statistic12_fnd_conn;    
    % Compute medians and IQRs
    median_fnd = median(data_P10connect_gr1);
    q1_fnd = prctile(data_P10connect_gr1, 25);
    q3_fnd = prctile(data_P10connect_gr1, 75);
    iqr_fnd = q3_fnd - q1_fnd;    
    median_epi = median(data_P10connect_gr2);
    q1_epi = prctile(data_P10connect_gr2, 25);
    q3_epi = prctile(data_P10connect_gr2, 75);
    iqr_epi = q3_epi - q1_epi;    
    % Store the results
    stat_results.P10connectFNDvsEpi(ch).channel = connectivityP10.corr{1,3}{ch,2};
    stat_results.P10connectFNDvsEpi(ch).p_value = p_value12;
    stat_results.P10connectFNDvsEpi(ch).rank_sum_statistic = stats12.ranksum; 
    stat_results.P10connectFNDvsEpi(ch).U_statistic_FND = U_statistic12_fnd_conn; 
    stat_results.P10connectFNDvsEpi(ch).U_statistic_Epi = U_statistic12_epi_conn;
    stat_results.P10connectFNDvsEpi(ch).median_FND = median_fnd;
    stat_results.P10connectFNDvsEpi(ch).iqr_FND = [q1_fnd, q3_fnd];
    stat_results.P10connectFNDvsEpi(ch).median_Epi = median_epi;
    stat_results.P10connectFNDvsEpi(ch).iqr_Epi = [q1_epi, q3_epi];
    
    % For Group1 (FND) vs Group3 (Syncope)
    [p_value13, ~, stats13] = ranksum(data_P10connect_gr1, data_P10connect_gr3);
    U_statistic13_fnd_conn = stats13.ranksum - (num_P10connect_gr1*(num_P10connect_gr1+1))/2;
    U_statistic13_syn_conn = num_P10connect_gr1*num_P10connect_gr3 - U_statistic13_fnd_conn;    
    % Medians and IQRs
    median_syn = median(data_P10connect_gr3);
    q1_syn = prctile(data_P10connect_gr3, 25);
    q3_syn = prctile(data_P10connect_gr3, 75);
    iqr_syn = q3_syn - q1_syn;    
    % Store
    stat_results.P10connectFNDvsSyn(ch).channel = connectivityP10.corr{1,3}{ch,2};
    stat_results.P10connectFNDvsSyn(ch).p_value = p_value13;
    stat_results.P10connectFNDvsSyn(ch).rank_sum_statistic = stats13.ranksum; 
    stat_results.P10connectFNDvsSyn(ch).U_statistic_FND = U_statistic13_fnd_conn; 
    stat_results.P10connectFNDvsSyn(ch).U_statistic_Syn = U_statistic13_syn_conn;
    stat_results.P10connectFNDvsSyn(ch).median_FND = median_fnd;
    stat_results.P10connectFNDvsSyn(ch).iqr_FND = [q1_fnd, q3_fnd];
    stat_results.P10connectFNDvsSyn(ch).median_Syn = median_syn;
    stat_results.P10connectFNDvsSyn(ch).iqr_Syn = [q1_syn, q3_syn];
    
    % For Group2 (Epilepsy) vs Group3 (Syncope)
    [p_value23, ~, stats23] = ranksum(data_P10connect_gr2, data_P10connect_gr3);
    U_statistic23_epi_conn = stats23.ranksum - (num_P10connect_gr2*(num_P10connect_gr2+1))/2;
    U_statistic23_syn_conn = num_P10connect_gr2*num_P10connect_gr3 - U_statistic23_epi_conn;   
    % Store
    stat_results.P10connectEpivsSyn(ch).channel = connectivityP10.corr{1,3}{ch,2};
    stat_results.P10connectEpivsSyn(ch).p_value = p_value23;
    stat_results.P10connectEpivsSyn(ch).rank_sum_statistic = stats23.ranksum; 
    stat_results.P10connectEpivsSyn(ch).U_statistic_Epi = U_statistic23_epi_conn; 
    stat_results.P10connectEpivsSyn(ch).U_statistic_Syn = U_statistic23_syn_conn;
    stat_results.P10connectEpivsSyn(ch).median_Epi = median_epi;
    stat_results.P10connectEpivsSyn(ch).iqr_Epi = [q1_epi, q3_epi];
    stat_results.P10connectEpivsSyn(ch).median_Syn = median_syn;
    stat_results.P10connectEpivsSyn(ch).iqr_Syn = [q1_syn, q3_syn];

end

% Clear unwanted data from workspace 
clear subj stats23 p_value23 ch stats13 p_value13 stats12 p_value12 q1_epi q1_fnd q1_syn q3_epi ...
q3_fnd q3_syn U_statistic12_epi_conn U_statistic12_fnd_conn U_statistic13_fnd_conn U_statistic13_syn_conn ...
U_statistic23_epi_conn U_statistic23_syn_conn iqr_syn iqr_fnd iqr_epi median_epi median_fnd median_syn

%% (1.2) Connectivity T8
% Load for the connectivity
T8connect_gr1 = connectivityT8.corr(strcmp(connectivityT8.corr(:,2), 'FND'), 3); 
T8connect_gr2 = connectivityT8.corr(strcmp(connectivityT8.corr(:,2), 'epilepsy'), 3); 
T8connect_gr3 = connectivityT8.corr(strcmp(connectivityT8.corr(:,2), 'syncope'), 3);

num_T8connect_gr1 = length(T8connect_gr1);
num_T8connect_gr2 = length(T8connect_gr2);
num_T8connect_gr3 = length(T8connect_gr3);

num_channels = length(P10connect_gr1{1}); % Every subject needs the same number of channels

% Ranksum per channel
for ch = 1:num_channels
    data_T8connect_gr1 = nan(num_T8connect_gr1, 1);
    data_T8connect_gr2 = nan(num_T8connect_gr2, 1);
    data_T8connect_gr3 = nan(num_T8connect_gr3, 1);
    
    % Channel data for Group 1
    for subj = 1:num_T8connect_gr1
        data_T8connect_gr1(subj) = T8connect_gr1{subj}{ch,3}; 
    end
    % Channel data for Group 2
    for subj = 1:num_T8connect_gr2
        data_T8connect_gr2(subj) = T8connect_gr2{subj}{ch,3}; 
    end
        % Channel data for Group 3
    for subj = 1:num_T8connect_gr3
        data_T8connect_gr3(subj) = T8connect_gr3{subj}{ch,3}; 
    end
    
    % Perform the Mann-Whitney U test using ranksum function of StatisticalToolbox in Matlab 
    % For Group1 (FND) vs Group2 (Epilepsy)
    [p_value12, ~, stats12] = ranksum(data_T8connect_gr1, data_T8connect_gr2);
    U_statistic12_fnd_conn = stats12.ranksum - (num_T8connect_gr1*(num_T8connect_gr1+1))/2;
    U_statistic12_epi_conn = num_T8connect_gr1*num_T8connect_gr2 - U_statistic12_fnd_conn;
    % Compute medians and IQRs
    median_fnd = median(data_T8connect_gr1);
    q1_fnd = prctile(data_T8connect_gr1, 25);
    q3_fnd = prctile(data_T8connect_gr1, 75);
    median_epi = median(data_T8connect_gr2);
    q1_epi = prctile(data_T8connect_gr2, 25);
    q3_epi = prctile(data_T8connect_gr2, 75);    
    % Store the results
    stat_results.T8connectFNDvsEpi(ch).channel = connectivityT8.corr{1,3}{ch,2};
    stat_results.T8connectFNDvsEpi(ch).p_value = p_value12;
    stat_results.T8connectFNDvsEpi(ch).rank_sum_statistic = stats12.ranksum; 
    stat_results.T8connectFNDvsEpi(ch).U_statistic_FND = U_statistic12_fnd_conn; 
    stat_results.T8connectFNDvsEpi(ch).U_statistic_Epi = U_statistic12_epi_conn;
    stat_results.T8connectFNDvsEpi(ch).median_FND = median_fnd;
    stat_results.T8connectFNDvsEpi(ch).iqr_FND = [q1_fnd, q3_fnd];
    stat_results.T8connectFNDvsEpi(ch).median_Epi = median_epi;
    stat_results.T8connectFNDvsEpi(ch).iqr_Epi = [q1_epi, q3_epi];
    
    % For Group1 (FND) vs Group3 (Syncope)
    [p_value13, ~, stats13] = ranksum(data_T8connect_gr1, data_T8connect_gr3);
    U_statistic13_fnd_conn = stats13.ranksum - (num_T8connect_gr1*(num_T8connect_gr1+1))/2;
    U_statistic13_syn_conn = num_T8connect_gr1*num_T8connect_gr3 - U_statistic13_fnd_conn;    
    % Medians and IQRs
    median_syn = median(data_T8connect_gr3);
    q1_syn = prctile(data_T8connect_gr3, 25);
    q3_syn = prctile(data_T8connect_gr3, 75);    
    % Store
    stat_results.T8connectFNDvsSyn(ch).channel = connectivityT8.corr{1,3}{ch,2};
    stat_results.T8connectFNDvsSyn(ch).p_value = p_value13;
    stat_results.T8connectFNDvsSyn(ch).rank_sum_statistic = stats13.ranksum; 
    stat_results.T8connectFNDvsSyn(ch).U_statistic_FND = U_statistic13_fnd_conn; 
    stat_results.T8connectFNDvsSyn(ch).U_statistic_Syn = U_statistic13_syn_conn;
    stat_results.T8connectFNDvsSyn(ch).median_FND = median_fnd;
    stat_results.T8connectFNDvsSyn(ch).iqr_FND = [q1_fnd, q3_fnd];
    stat_results.T8connectFNDvsSyn(ch).median_Syn = median_syn;
    stat_results.T8connectFNDvsSyn(ch).iqr_Syn = [q1_syn, q3_syn];
    
    % For Group2 (Epilepsy) vs Group3 (Syncope)
    [p_value23, ~, stats23] = ranksum(data_T8connect_gr2, data_T8connect_gr3);
    U_statistic23_epi_conn = stats23.ranksum - (num_T8connect_gr2*(num_T8connect_gr2+1))/2;
    U_statistic23_syn_conn = num_T8connect_gr2*num_T8connect_gr3 - U_statistic23_epi_conn;    
    % Store
    stat_results.T8connectEpivsSyn(ch).channel = connectivityT8.corr{1,3}{ch,2};
    stat_results.T8connectEpivsSyn(ch).p_value = p_value23;
    stat_results.T8connectEpivsSyn(ch).rank_sum_statistic = stats23.ranksum; 
    stat_results.T8connectEpivsSyn(ch).U_statistic_Epi = U_statistic23_epi_conn; 
    stat_results.T8connectEpivsSyn(ch).U_statistic_Syn = U_statistic23_syn_conn;
    stat_results.T8connectEpivsSyn(ch).median_Epi = median_epi;
    stat_results.T8connectEpivsSyn(ch).iqr_Epi = [q1_epi, q3_epi];
    stat_results.T8connectEpivsSyn(ch).median_Syn = median_syn;
    stat_results.T8connectEpivsSyn(ch).iqr_Syn = [q1_syn, q3_syn];

end

% Clear unwanted data from workspace 
clear subj stats23 p_value23 ch stats13 p_value13 stats12 p_value12 q1_epi q1_fnd q1_syn q3_epi ...
q3_fnd q3_syn U_statistic12_epi_conn U_statistic12_fnd_conn U_statistic13_fnd_conn U_statistic13_syn_conn ...
U_statistic23_epi_conn U_statistic23_syn_conn iqr_syn iqr_fnd iqr_epi median_epi median_fnd median_syn

%% (2) Mean frequency band powers between FND and epilepsy
% Load for the mean alpha band
mean_gr1 = groupanalysis.(['subjmean_', powerband])(strcmp(groupanalysis.(['subjmean_', powerband])(:,2), 'FND'), 3); 
mean_gr2 = groupanalysis.(['subjmean_', powerband])(strcmp(groupanalysis.(['subjmean_', powerband])(:,2), 'epilepsy'), 3); 
mean_gr3 = groupanalysis.(['subjmean_', powerband])(strcmp(groupanalysis.(['subjmean_', powerband])(:,2), 'syncope'), 3);

num_mean_gr1 = length(mean_gr1);
num_mean_gr2 = length(mean_gr2);
num_mean_gr3 = length(mean_gr3);

num_channels = length(mean_gr1{1}); % Every subject needs the same number of channels

for ch = 1:num_channels
    data_meanalpha_gr1 = nan(num_mean_gr1, 1);
    data_meanalpha_gr2 = nan(num_mean_gr2, 1);
    data_meanalpha_gr3 = nan(num_mean_gr3, 1);
    
    % Channel data for Group 1
    for subj = 1:num_mean_gr1
        data_meanalpha_gr1(subj) = mean_gr1{subj}(ch); 
    end
    % Channel data for Group 2
    for subj = 1:num_mean_gr2
        data_meanalpha_gr2(subj) = mean_gr2{subj}(ch); 
    end
        % Channel data for Group 3
    for subj = 1:num_mean_gr3
        data_meanalpha_gr3(subj) = mean_gr3{subj}(ch); 
    end
    
    % Perform the Mann-Whitney U test using ranksum function of StatisticalToolbox in Matlab 
    % For Group1 (FND) vs Group2 (Epilepsy)
    [p_value12, ~, stats12] = ranksum(data_meanalpha_gr1, data_meanalpha_gr2);
    U_statistic12_fnd_mean = stats12.ranksum - (num_mean_gr1*(num_mean_gr1+1))/2;
    U_statistic12_epi_mean = num_mean_gr1*num_mean_gr2 - U_statistic12_fnd_mean;    
    % Compute medians and IQRs
    median_fnd = median(data_meanalpha_gr1);
    q1_fnd = prctile(data_meanalpha_gr1, 25);
    q3_fnd = prctile(data_meanalpha_gr1, 75);    
    median_epi = median(data_meanalpha_gr2);
    q1_epi = prctile(data_meanalpha_gr2, 25);
    q3_epi = prctile(data_meanalpha_gr2, 75);    
    % Store the results
    stat_results.meanFNDvsEpi(ch).channel = connectivityT8.corr{1,3}{ch,2}; % AANPASSEN NOG
    stat_results.meanFNDvsEpi(ch).p_value = p_value12;
    stat_results.meanFNDvsEpi(ch).rank_sum_statistic = stats12.ranksum; 
    stat_results.meanFNDvsEpi(ch).U_statistic_FND = U_statistic12_fnd_mean; 
    stat_results.meanFNDvsEpi(ch).U_statistic_Epi = U_statistic12_epi_mean;
    stat_results.meanFNDvsEpi(ch).median_FND = median_fnd;
    stat_results.meanFNDvsEpi(ch).iqr_FND = [q1_fnd, q3_fnd];
    stat_results.meanFNDvsEpi(ch).median_Epi = median_epi;
    stat_results.meanFNDvsEpi(ch).iqr_Epi = [q1_epi, q3_epi];
    
    % For Group1 (FND) vs Group3 (Syncope)
    [p_value13, ~, stats13] = ranksum(data_meanalpha_gr1, data_meanalpha_gr3);
    U_statistic13_fnd_mean = stats13.ranksum - (num_mean_gr1*(num_mean_gr1+1))/2;
    U_statistic13_syn_mean = num_mean_gr1*num_mean_gr3 - U_statistic13_fnd_mean;    
    % Medians and IQRs for Syncope
    median_syn = median(data_meanalpha_gr3);
    q1_syn = prctile(data_meanalpha_gr3, 25);
    q3_syn = prctile(data_meanalpha_gr3, 75);    
    % Store the results
    stat_results.meanFNDvsSyn(ch).channel = connectivityT8.corr{1,3}{ch,2}; % AANPASSEN NOG
    stat_results.meanFNDvsSyn(ch).p_value = p_value13;
    stat_results.meanFNDvsSyn(ch).rank_sum_statistic = stats13.ranksum; 
    stat_results.meanFNDvsSyn(ch).U_statistic_FND = U_statistic13_fnd_mean; 
    stat_results.meanFNDvsSyn(ch).U_statistic_Syn = U_statistic13_syn_mean;
    stat_results.meanFNDvsSyn(ch).median_FND = median_fnd;
    stat_results.meanFNDvsSyn(ch).iqr_FND = [q1_fnd, q3_fnd];
    stat_results.meanFNDvsSyn(ch).median_Syn = median_syn;
    stat_results.meanFNDvsSyn(ch).iqr_Syn = [q1_syn, q3_syn];
    
    % For Group2 (Epilepsy) vs Group3 (Syncope)
    [p_value23, ~, stats23] = ranksum(data_meanalpha_gr2, data_meanalpha_gr3);
    U_statistic23_epi_mean = stats23.ranksum - (num_mean_gr2*(num_mean_gr2+1))/2;
    U_statistic23_syn_mean = num_mean_gr2*num_mean_gr3 - U_statistic23_epi_mean;   
    % Store the results
    stat_results.meanEpivsSyn(ch).channel = connectivityT8.corr{1,3}{ch,2}; % AANPASSEN NOG
    stat_results.meanEpivsSyn(ch).p_value = p_value23;
    stat_results.meanEpivsSyn(ch).rank_sum_statistic = stats23.ranksum; 
    stat_results.meanEpivsSyn(ch).U_statistic_Epi = U_statistic23_epi_mean; 
    stat_results.meanEpivsSyn(ch).U_statistic_Syn = U_statistic23_syn_mean;
    stat_results.meanEpivsSyn(ch).median_Epi = median_epi;
    stat_results.meanEpivsSyn(ch).iqr_Epi = [q1_epi, q3_epi];
    stat_results.meanEpivsSyn(ch).median_Syn = median_syn;
    stat_results.meanEpivsSyn(ch).iqr_Syn = [q1_syn, q3_syn];

end

% Clear unwanted data from workspace 
clear subj stats23 p_value23 ch stats13 p_value13 stats12 p_value12 q1_epi q1_fnd q1_syn q3_epi ...
q3_fnd q3_syn U_statistic12_epi_conn U_statistic12_fnd_conn U_statistic13_fnd_conn U_statistic13_syn_conn ...
U_statistic23_epi_conn U_statistic23_syn_conn iqr_syn iqr_fnd iqr_epi median_epi median_fnd median_syn

%% (3) Plot results for specific channel
%% (3.1) Plot the alpha band activity
% Name the channel you want the boxplot of 
channel_name = 'P3';
channel_index = find(strcmp(lay.label, channel_name));
if isempty(channel_index)
    error('Channel not found.');
end

channel_data_meanalpha_gr1 = [];
channel_data_meanalpha_gr2 = [];
channel_data_meanalpha_gr3 = [];
for subj = 1:length(mean_gr1)
    channel_data_meanalpha_gr1 = [channel_data_meanalpha_gr1; mean_gr1{subj,1}(channel_index)];  % For group 1
end
for subj = 1:length(mean_gr2)
    channel_data_meanalpha_gr2 = [channel_data_meanalpha_gr2; mean_gr2{subj,1}(channel_index)];  % For group 2
end
for subj = 1:length(mean_gr3)
    channel_data_meanalpha_gr3 = [channel_data_meanalpha_gr3; mean_gr3{subj,1}(channel_index)];  % For group 3
end

figure;
hold on;
% Boxplot showing the distribution for both groups (set names in labels if relevant
boxplot([channel_data_meanalpha_gr1; channel_data_meanalpha_gr2; channel_data_meanalpha_gr3], ...
    [ones(num_mean_gr1, 1); 2*ones(num_mean_gr2, 1); 3*ones(num_mean_gr3, 1)], ...
    'Labels', {'Group FND', 'Group Epilepsy', ' Group Syncope'}, 'Whisker', 1.5);
ylabel('Alpha Power');
title(sprintf('Distribution alphaband activity of %s - Mann-Whitney U Test', channel_name));
grid on
hold off;

%% (3.2) Plot the connectivity T8
% Name the channel you want the boxplot of 
channel_connect = {'Cz', 'C4', 'C3', 'T7'};
channel_table = connectivityT8.corr{1,3};  

for ch = 1:length(channel_connect)
    channel_name = channel_connect(ch);
    channel_index = find(strcmp(channel_table(:,2), channel_name));
    if isempty(channel_index)
        error('Channel not found.');
    end
    
    channel_data_connect_gr1 = [];
    channel_data_connect_gr2 = [];
    channel_data_connect_gr3 = [];
    for subj = 1:length(T8connect_gr1)
        channel_data_connect_gr1 = [channel_data_connect_gr1; T8connect_gr1{subj,1}{channel_index,3}];  % For group 1
    end
    for subj = 1:length(T8connect_gr2)
        channel_data_connect_gr2 = [channel_data_connect_gr2; T8connect_gr2{subj,1}{channel_index,3}];  % For group 2
    end
    for subj = 1:length(T8connect_gr3)
        channel_data_connect_gr3 = [channel_data_connect_gr3; T8connect_gr3{subj,1}{channel_index,3}];  % For group 3
    end
    
    figure;
    hold on;
    % Boxplot showing the distribution for both groups (set names in labels if relevant
    boxplot([channel_data_connect_gr1; channel_data_connect_gr2; channel_data_connect_gr3], ...
        [ones(num_T8connect_gr1, 1); 2*ones(num_T8connect_gr2, 1); 3*ones(num_T8connect_gr3, 1)], ...
        'Labels', {'Group FND', 'Group Epilepsy', ' Group Syncope'}, 'Whisker', 1.5);
    ylabel('Mean Alpha Frequency');
    title(sprintf('Distribution alphaband connectivity of T8-%s - Mann-Whitney U Test', channel_connect{ch}));
    grid on
    hold off;
end

%% (3.2) Plot the connectivity P10
% Name the channel you want the boxplot of 
channel_connect = {'Cz', 'C4', 'C3', 'P9'};
channel_table = connectivityP10.corr{1,3};  

for ch = 1:length(channel_connect)
    channel_name = channel_connect(ch);
    channel_index = find(strcmp(channel_table(:,2), channel_name));
    if isempty(channel_index)
        error('Channel not found.');
    end
    
    channel_data_connect_gr1 = [];
    channel_data_connect_gr2 = [];
    channel_data_connect_gr3 = [];
    for subj = 1:length(P10connect_gr1)
        channel_data_connect_gr1 = [channel_data_connect_gr1; P10connect_gr1{subj,1}{channel_index,3}];  % For group 1
    end
    for subj = 1:length(P10connect_gr2)
        channel_data_connect_gr2 = [channel_data_connect_gr2; P10connect_gr2{subj,1}{channel_index,3}];  % For group 2
    end
    for subj = 1:length(P10connect_gr3)
        channel_data_connect_gr3 = [channel_data_connect_gr3; P10connect_gr3{subj,1}{channel_index,3}];  % For group 3
    end
    
    figure;
    hold on;
    % Boxplot showing the distribution for both groups (set names in labels if relevant
    boxplot([channel_data_connect_gr1; channel_data_connect_gr2; channel_data_connect_gr3], ...
        [ones(num_P10connect_gr1, 1); 2*ones(num_P10connect_gr2, 1); 3*ones(num_P10connect_gr3, 1)], ...
        'Labels', {'Group FND', 'Group Epilepsy', ' Group Syncope'}, 'Whisker', 1.5);
    ylabel('Mean Alpha Frequency');
    title(sprintf('Distribution alphaband connectivity of P10-%s - Mann-Whitney U Test', channel_connect{ch}));
    grid on
    hold off;
end

%% (4) Plotting the topographical maps
%% (4.1) Relative power between groups
% Set for which powerband you want the figures
powerband = 'alpha';
var1 = [powerband, '_data_select(1)'];
var2 = [powerband, '_groupanalysis'];
channel_table = connectivityP10.corr{1,3};  

% variable1 = eval(var1);
variable2 = eval(var2);

% Configure the layout for plotting
cfg = [];
load('custom_topomap.mat');  % contains 'lay'
cfg.layout = lay;
cfg.zlim = 'maxabs'; 
cfg.colorbar = 'yes'; 
cfg.parameter = 'avg'; 
cfg.showoutline = 'yes';  % Show outline of the head
cfg.marker = 'labels'; 
cfg.markerfontsize = 10;
cfg.comment = 'no'; 

% Relative power group 1 and 2 (FND vs Epilepsy)
data = []; 
data.label = lay.label; 
data.avg = variable2.FNDepilepsy{1, 2}; 
data.dimord = 'chan_time'; 
data.time = 0; 
data.fsample   = 1;  

% Relative power group 1 and 3 (FND vs Syncope)
data1 = []; 
data1.label = lay.label; 
data1.avg = variable2.FNDsyncope{1, 2}; 
data1.dimord = 'chan_time';  
data1.time = 0; 
data1.fsample   = 1;  

% Relative power group 2 and 3 (Epilepsy vs Syncope)
data2 = []; 
data2.label = lay.label; 
data2.avg = variable2.epilepsysyncope{1, 2}; 
data2.dimord = 'chan_time';  
data2.time = 0; 
data2.fsample   = 1;  

% Plot FND vs Epilepsy
figure(1)
ft_topoplotER(cfg, data);
title(sprintf('Relative %s band activity, FND vs Epilepsy', powerband))
colormap('turbo');
clim([-1.5 1.5]);

% Plot FND vs Syncope
figure(2)
ft_topoplotER(cfg, data1);
title(sprintf('Relative %s band activity, FND vs Syncope', powerband))
colormap('turbo');
clim([-1.5 1.5]);

% Plot Epilepsy vs Syncope
figure(3)
ft_topoplotER(cfg, data2);
title(sprintf('Relative %s band activity, Epilepsy vs Syncope', powerband))
colormap('turbo');
clim([-1.5 1.5]);

% Clear unnecessary variables
clear data data1 data2 cfg variable1 variable2 var1 var2 powerband 

%% (4.2) Connectivity P10-corr
% Configure the layout for plotting
cfg = [];
cfg.layout = 'custom_topomap.mat'; 
cfg.zlim = 'maxabs'; 
cfg.colorbar = 'yes'; 
cfg.parameter = 'avg'; 
cfg.showoutline = 'yes';  % Show outline of the head
cfg.marker = 'labels'; 
cfg.markerfontsize = 10;
cfg.comment = 'no'; 

% Alpha power FND
data = []; 
data.label = lay.label; 
data.avg = cell2mat(connectivityP10.groupcorr.FND(:,3)); 
data.dimord = 'chan_time'; 
data.time = 0; 
data.fsample   = 1;  

% Alpha power Epilepsy
data1 = []; 
data1.label = lay.label; 
data1.avg = cell2mat(connectivityP10.groupcorr.Epilepsy(:,3)); 
data1.dimord = 'chan_time';  
data1.time = 0; 
data1.fsample   = 1;  

% Alpha power Syncope
data2 = []; 
data2.label = lay.label; 
data2.avg = cell2mat(connectivityP10.groupcorr.Syncope(:,3)); 
data2.dimord = 'chan_time';  
data2.time = 0; 
data2.fsample   = 1; 

% Plot FND vs Epilepsy
figure(1)
ft_topoplotER(cfg, data);
title(sprintf(' %s band connectivity Corr P10, FND', powerband))
clim([0 1])

% Plot FND vs Syncope
figure(2)
ft_topoplotER(cfg, data1);
title(sprintf(' %s band connectivity Corr P10, Epilepsy', powerband))
clim([0 1])

% Plot Epilepsy vs Syncope
figure(3)
ft_topoplotER(cfg, data2);
title(sprintf(' %s band connectivity Corr P10, Syncope', powerband))
clim([0 1])

% Clear unnecessary variables
clear data data1 data2 cfg variable1 var1  

%% (4.2) Connectivity T8-corr
% Configure the layout for plotting
cfg = [];
cfg.layout = 'custom_topomap.mat'; 
cfg.zlim = 'maxabs'; 
cfg.colorbar = 'yes'; 
cfg.parameter = 'avg'; 
cfg.showoutline = 'yes';  % Show outline of the head
cfg.marker = 'labels'; 
cfg.markerfontsize = 10;
cfg.comment = 'no'; 

% Alpha power FND
data = []; 
data.label = lay.label; 
data.avg = cell2mat(connectivityT8.groupcorr.FND(:,3)); 
data.dimord = 'chan_time'; 
data.time = 0; 
data.fsample   = 1;  

% Alpha power Epilepsy
data1 = []; 
data1.label = lay.label; 
data1.avg = cell2mat(connectivityT8.groupcorr.Epilepsy(:,3)); 
data1.dimord = 'chan_time';  
data1.time = 0; 
data1.fsample   = 1;   

% Alpha power Syncope
data2 = []; 
data2.label = lay.label; 
data2.avg = cell2mat(connectivityT8.groupcorr.Syncope(:,3)); 
data2.dimord = 'chan_time';  
data2.time = 0; 
data2.fsample   = 1;  

% Plot FND vs Epilepsy
figure(1)
ft_topoplotER(cfg, data);
title(sprintf(' %s band connectivity Corr T8, FND', powerband))
clim([0 1])

% Plot FND vs Syncope
figure(2)
ft_topoplotER(cfg, data1);
title(sprintf(' %s band connectivity Corr T8, Epilepsy', powerband))
clim([0 1])

% Plot Epilepsy vs Syncope
figure(3)
ft_topoplotER(cfg, data2);
title(sprintf(' %s band connectivity Corr T8, Syncope', powerband))
clim([0 1])

% Clear unnecessary variables
clear data data1 data2 cfg variable1 var1  



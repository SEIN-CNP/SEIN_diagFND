%% Frequency analysis over different frequency bands 

function outcome = eeg_freqanalysis(metadata, frequency, option)

 % INPUTS:
%   metadata:   The pathway to the array containing the eegdata of a
%               specific subject and/or event. This needs to be set before
%               running the function: 
%                >> Directly after loading: load(fullfile(myDataPath.proj_diroutput,'dataBase.mat')),
%                   you should use e.g. "metadata = database(1);" for first subject of the dataBase. 
%                >> After using the function eeg_dataselect, the pathway should
%                   be set with e.g. "metadata = dataselect(1).sub_event(1);" for first
%                   event of the first subject. 
%   frequency:  Input the frequency band on wich you want the analysis. 
%               Possible to choose from: 
%               'alpha'       = 8-12 Hz
%               'beta'        = 13-30 Hz
%               'gamma'       = 30-100 Hz
%               'delta'       = 0.5-4 Hz
%               'theta'       = 4-7 Hz
%               custom freq   = e.g. [1 40] for 1-40 Hz. 
%   option:     Different option for outputs of the frequency analysis:
%               'totalpower'  = the total power per channel of the total timeframe
%               'power/sec'   = for every channel per second the mean power. 
%               'meanpower'   = mean power per second per channel. 
%               'freqband'    = EEG signal band filtered for selected frequency

 % OUTPUT:
% Table with the outcomes. The rows are the channels in the data that is
% analyized and for the totalpower and meanpower there is one value per
% channel. For the power/sec you get in every colum the mean power for that
% second over the timeperiod of the data. 

% Getting the fixed values
eegdata = metadata.data;
Fs = metadata.eeg_header.Fs;
num_channels = length(metadata.ch);

% Choosing the frequency band for analysis
if ischar(frequency) || isstring(frequency)
    switch frequency
        case 'delta'
            freq_band = [1 4];
            window_length = Fs * 2;
        case 'theta'
            freq_band = [4 8];
            window_length = Fs * 2; 
        case 'alpha'
            freq_band = [8 13];
            window_length = Fs * 0.5;
        case 'beta'
            freq_band = [13 25];
            window_length = Fs * 0.5;
        case 'gamma'
            freq_band = [25 45];
            window_length = Fs * 0.25;
        otherwise 
            error('Invalid band name. Use: alpha, beta, gamma, delta or theta.');
    end
elseif isnumeric(frequency) && length(frequency) == 2
    freq_band = frequency;
    window_length = max(Fs * (3 / min(freq_band)), Fs * 0.1);
else 
    error('Invalid frequency input. Provide a band name or a numeric range.');
end

% Filter the selected frequency band 
outcome = [];
[b, a] = butter(4, freq_band/(Fs/2), 'bandpass');
eeg_filt = filtfilt(b, a, eegdata');

% Performing the STFT
overlap = round(0.5 * window_length);
nfft = 2^nextpow2(window_length);
[s, f, t] = stft(eeg_filt, Fs, ...
                'Window', hann(window_length), ...
                'OverlapLength', overlap, ...
                'FFTLength', nfft);

freq_idx = (f >= freq_band(1) & f <= freq_band(2));

% Further analysis based on the option given
switch option
    case 'freqband'
        outcome = eeg_filt';
    case 'totalpower'
        % Sum of total power across the frequency band 
        for ch = 1:num_channels
            if isempty(outcome)
                outcome = cell(num_channels, 1);  
            end
            power_matrix = abs(s(:,:,ch)).^2;
            outcome{ch} = sum(power_matrix(:)); 
        end

    case 'power/sec'
        % The (mean) power per second over the entire timeframe
        num_seconds = ceil(max(t));  
        if isempty(outcome)
            outcome = zeros(num_channels, num_seconds);  % Allocate for all channels
        end
        for sec = 1:num_seconds
            time_idx = (floor(t) == sec);  
            if any(time_idx)
                for ch = 1:num_channels
                    power_sec = sum(abs(s(freq_idx,time_idx,ch)).^2, 'all')/Fs;  
                    outcome(ch, sec) = power_sec;
                end
            end
        end
        
    case 'meanpower'
        % The mean power per channel, calculated by averaging the mean per second
        num_seconds = ceil(max(t));  
        if isempty(outcome)
            outcome = cell(num_channels, 1);  % Allocate for all channels
        end
        for ch = 1:num_channels
            power_sec = zeros(1, num_seconds); 
            for sec = 1:num_seconds
                time_idx = (floor(t) == sec);  
                if any(time_idx)
                   power_sec(sec) = sum(abs(s(freq_idx,time_idx,ch)).^2, 'all')/Fs;
                end
            end
            outcome{ch} = median(power_sec);  % Store mean power/second for each channel
        end

    otherwise 
        error('Invalid option. Use: freqband, totalpower, meanpower, or power/sec.');
end


end





clear; clc; close all;

area_size = [20, 20];
num_devices = 100;
rng(1);
device_pos = [rand(num_devices,1)*area_size(1), rand(num_devices,1)*area_size(2), zeros(num_devices,1)];

satellite_height = 550;
satellite_pos = [-10, 0, satellite_height];
satellite_v = [7.5, 0, 0];

freq = 2e9;
c = 3e8;

prach = nrPRACHConfig;
prach.FrequencyRange      = 'FR1';
prach.DuplexMode          = 'FDD';

carrier = nrCarrierConfig;
carrier.NCellID = 1;
carrier.SubcarrierSpacing = 15; 

ofdmInfo = nrPRACHOFDMInfo(carrier, prach);
fs_prach = ofdmInfo.SampleRate;
fprintf('PRACH sample rate: %.1f kHz\n', fs_prach/1e3);

prachOccasionPeriod_ms = 80; 
prachOccasionDuration_ms = 1; 
max_dist_km = sqrt(area_size(1)^2 + area_size(2)^2 + satellite_height^2); 
max_prop_delay_s = (max_dist_km * 1000) / c; 
fprintf('Max Propagation Delay: %.2f ms\n', max_prop_delay_s * 1000);

max_TA_cells = 3846;
TA_window_s = max_TA_cells * (16 / (carrier.SubcarrierSpacing * 1e3)) / 3072;
TA_window_samples = round(TA_window_s * fs_prach);
fprintf('TA Window (samples): %d\n', TA_window_samples);

sim_duration_ms = 3000;
time_step_ms = 1; 

attempt_prob = 0.3;
path_loss_threshold_dB = 157;

T = 290;
k = physconst('Boltzmann');
NF_dB = 6;
N0_dBm_Hz = 10*log10(k*T*1000) + NF_dB;
N0_W_Hz = 10^(N0_dBm_Hz/10) * 1e-3;

figure('Name','5G NR PRACH NTN with Timing','NumberTitle','off');
ax = axes('View',[45,30]); hold(ax,'on');
xlabel('X (km)'); ylabel('Y (km)'); zlabel('Z (km)');
title('5G NR PRACH NTN with Timing');
grid on; box on;

[XX, YY] = meshgrid(0:1:area_size(1), 0:1:area_size(2));
surf(XX, YY, zeros(size(XX)), 'FaceAlpha', 0.12, 'EdgeColor','none');

satellite_trail = [];
total_attempts = 0;
total_success = 0;

prachRefTD = containers.Map;

genRef = @(seqIdx, preIdx) genPrachTD(prach, carrier, seqIdx, preIdx);

for t_ms = 0:time_step_ms:sim_duration_ms 
    satellite_pos(1) = (-10) + satellite_v(1) * (t_ms / 1000); 
    satellite_trail = [satellite_trail; satellite_pos];
    cla(ax); hold(ax,'on');
    surf(XX, YY, zeros(size(XX)), 'FaceAlpha', 0.12, 'EdgeColor','none');
    if size(satellite_trail,1) > 1
        plot3(satellite_trail(:,1), satellite_trail(:,2), satellite_trail(:,3), 'b-', 'LineWidth', 2);
    end
    attempting = false(num_devices,1);
    tx_td_store = cell(num_devices,1);
    path_losses_dB = zeros(num_devices,1);
    doppler_shifts = zeros(num_devices,1);
    propagation_delays_s = zeros(num_devices,1);
    TA_samples_vec = zeros(num_devices,1);
    chosenSeq = zeros(num_devices,1);
    chosenPreamble = zeros(num_devices,1);
   
    is_in_occasion_window = (mod(t_ms, prachOccasionPeriod_ms) >= 0) && (mod(t_ms, prachOccasionPeriod_ms) < prachOccasionDuration_ms);
    
    if is_in_occasion_window
        for n = 1:num_devices
            dev_pos = device_pos(n,:);
            dist_km = norm(satellite_pos - dev_pos);
            dist_m = dist_km * 1000;
            
            if dist_m <= 0
                path_losses_dB(n) = Inf;
                doppler_shifts(n) = 0;
                propagation_delays_s(n) = 0;
            else
                path_losses_dB(n) = 20*log10(dist_m) + 20*log10(freq) - 147.55;
                
                rel_pos = (satellite_pos - dev_pos);
                d = norm(rel_pos);
                unit_r = rel_pos / d;
                radial_vel_kmps = dot(satellite_v, unit_r);
                radial_vel_mps = radial_vel_kmps * 1e3;
                doppler_shifts(n) = (radial_vel_mps * freq) / c;
                
                propagation_delays_s(n) = dist_m / c;
            end
            
            if (path_losses_dB(n) < path_loss_threshold_dB) && isfinite(path_losses_dB(n)) && (rand < attempt_prob)
                attempting(n) = true;
                total_attempts = total_attempts + 1;
                
                seqIdx = randi([0, 99]); 
                preIdx = randi([0, 63]); 
                chosenSeq(n) = seqIdx;
                chosenPreamble(n) = preIdx;
                
                key = sprintf('%d_%d', seqIdx, preIdx);
                if ~isKey(prachRefTD, key)
                    td = genRef(seqIdx, preIdx);
                    prachRefTD(key) = td;
                else
                    td = prachRefTD(key);
                end
                
                tx_td = td;
                
                TA_s = 2 * propagation_delays_s(n);
                TA_samples = round(TA_s * fs_prach);
                TA_samples_vec(n) = TA_samples;
                
                if TA_samples > 0
                    tx_td_early = [zeros(TA_samples, 1); tx_td];
                else
                    tx_td_early = tx_td;
                end
                
                tvec = (0:length(tx_td_early)-1)' / fs_prach;
                doppler_phase = exp(1j*2*pi*doppler_shifts(n) * tvec);
                tx_td_doppler = tx_td_early .* doppler_phase;
                path_loss_linear = 10^(-path_losses_dB(n)/20);
                tx_td_scaled = tx_td_doppler * path_loss_linear;
                
                tx_td_store{n} = tx_td_scaled;
            end
        end
        
        if sum(attempting) > 0
            lens = cellfun(@length, tx_td_store);
            L = max(lens);
            if isempty(L) || L==0
                received = zeros(0,1);
            else
                received = zeros(L,1);
                for n = 1:num_devices
                    if attempting(n)
                        x = tx_td_store{n};
                        if length(x) < L
                            x = [x; zeros(L - length(x),1)];
                        elseif length(x) > L
                            x = x(1:L);
                        end
                        received = received + x;
                    end
                end
                
                BW = fs_prach;
                noise_power_total_W = N0_W_Hz * BW;
                noise_power_per_sample_W = noise_power_total_W / L;
                noise_std = sqrt(noise_power_per_sample_W/2);
                noise = (randn(L,1) + 1j*randn(L,1)) * noise_std;
                rx = received + noise;
                
                corr_results = zeros(num_devices, 1);
                detected_devices = false(num_devices, 1);
                
                usedKeys = {};
                for n = find(attempting).'
                    key = sprintf('%d_%d', chosenSeq(n), chosenPreamble(n));
                    if ismember(key, usedKeys), continue; end
                    usedKeys{end+1} = key;
                    
                    devs_with_same_preamble = find(attempting & (chosenSeq==chosenSeq(n)) & (chosenPreamble==chosenPreamble(n)));
                    
                    ref_td = prachRefTD(key);
                    ref_len = length(ref_td);
                    
                    if ref_len > L
                        refA = ref_td(1:L);
                        L_ref = L;
                    else
                        refA = [ref_td; zeros(L - ref_len, 1)];
                        L_ref = length(ref_td);
                    end
                    
                    corr_full = conv(conj(fliplr(refA)), rx, 'full');
                    
                    expected_corr_idx_rx = TA_samples_vec(n) + 1;
                    expected_corr_idx_full = expected_corr_idx_rx + L_ref - 1;
                    
                    search_half_width = TA_window_samples; 
                    search_start_corr = max(1, expected_corr_idx_full - search_half_width);
                    search_end_corr = min(length(corr_full), expected_corr_idx_full + search_half_width);
                    
                    search_region_full = corr_full(search_start_corr : search_end_corr);
                    
                    if isempty(search_region_full)
                        peak_val = 0;
                        actual_corr_idx = expected_corr_idx_full;
                    else
                        peak_val = max(abs(search_region_full));
                        [~, peak_idx_in_search_full] = max(abs(search_region_full));
                        actual_corr_idx = search_start_corr + peak_idx_in_search_full - 1;
                    end
                    
                    delay_corr_idx = actual_corr_idx - expected_corr_idx_full;
                    actual_delay_in_rx_samples = actual_corr_idx - L_ref;
                    delay_relative_to_expected_rx = actual_delay_in_rx_samples - TA_samples_vec(n);
                    
                    all_corr_values = abs(search_region_full); 
                    noise_floor_estimate = prctile(all_corr_values, 90);
                    detection_threshold = 2.5 * noise_floor_estimate;
                    if noise_floor_estimate == 0
                        detection_threshold = 4 * median(all_corr_values + eps);
                    end
                    
                    if peak_val > detection_threshold
                        if abs(delay_relative_to_expected_rx) <= TA_window_samples
                            if length(devs_with_same_preamble) == 1
                                detected_devices(devs_with_same_preamble(1)) = true;
                                total_success = total_success + 1;
                            end
                        end
                    end
                end
                
                access_status = detected_devices;
            end
        else
            rx = zeros(0,1);
            access_status = false(num_devices,1);
        end
    else
        access_status = false(num_devices,1);
    end
    
    granted_devices = device_pos(access_status,:);
    denied_devices = device_pos(attempting & ~access_status,:);
    
    num_groups = 3;
    group_colors = lines(num_groups);

    granted_indices = find(access_status);
    if ~isempty(granted_indices)
        granted_dopplers = doppler_shifts(granted_indices);
        granted_positions = device_pos(granted_indices, :);
        group_labels = zeros(size(granted_indices));
        
        if ~isempty(granted_dopplers)
            sorted_dopplers = sort(granted_dopplers);
            group_thresholds = quantile(sorted_dopplers, linspace(0, 1, num_groups+1));
            group_thresholds(1) = -inf; group_thresholds(end) = inf;
            
            for i = 1:length(granted_dopplers)
                d = granted_dopplers(i);
                for g = 1:num_groups
                    if d >= group_thresholds(g) && d < group_thresholds(g+1)
                        group_labels(i) = g;
                        break;
                    end
                end
            end
        end
        
        for g = 1:num_groups
            idx_in_group = group_labels == g;
            if any(idx_in_group)
                pos = granted_positions(idx_in_group, :);
                scatter3(pos(:,1), pos(:,2), pos(:,3), ...
                        60, group_colors(g,:), 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.5, ...
                        'DisplayName', sprintf('Granted Group %d', g));
            end
        end
    end

    if ~isempty(denied_devices)
        scatter3(denied_devices(:,1), denied_devices(:,2), denied_devices(:,3), ...
                60, 'r', 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.5, ...
                'DisplayName','Denied');
    end
    
    scatter3(satellite_pos(1), satellite_pos(2), satellite_pos(3), 150, 'b', 'filled', 'DisplayName','LEO Satellite');
    for n = 1:num_devices
        if access_status(n)
            dev_pos = device_pos(n,:);
            h = plot3([satellite_pos(1), dev_pos(1)], [satellite_pos(2), dev_pos(2)], [satellite_pos(3), dev_pos(3)], 'g-');
            set(h,'Color',[0 1 0 0.25]);
        end
    end
    
    granted_count = sum(access_status);
    active_count = sum(attempting);
    avg_pl = mean(path_losses_dB(isfinite(path_losses_dB) & path_losses_dB > 0));
    if isnan(avg_pl), avg_pl = 0; end
    max_dop = max(abs(doppler_shifts));
    title(sprintf('Time: %d ms | Attempts: %d | Success: %d | Avg PL: %.1f dB | Max Doppler: %.0f Hz', ...
        t_ms, active_count, granted_count, avg_pl, max_dop));
    xlim([-10 area_size(1)+5]); ylim([0 area_size(2)]); zlim([0 satellite_height+100]);
    legend('show','Location','northeastoutside');
    drawnow limitrate;
end

fprintf('\n=== Simulation finished ===\n');
fprintf('Total PRACH attempts: %d\n', total_attempts);
fprintf('Successful accesses: %d\n', total_success);
if total_attempts>0
    fprintf('Success rate: %.2f%%\n', total_success/total_attempts*100);
end

function td = genPrachTD(prachBase, carrier, seqIdx, preIdx)
    p = prachBase;
    p.SequenceIndex = seqIdx;
    p.PreambleIndex = preIdx;
    try
        grid = nrPRACHGrid(carrier, p);
        ind = nrPRACHIndices(carrier, p);
        sym = nrPRACH(carrier, p);
        grid(ind) = sym;
        td = nrPRACHOFDMModulate(carrier, p, grid);
    catch ME
        error('Unable to generate PRACH TD waveform for Sequence %d Preamble %d: %s', seqIdx, preIdx, ME.message);
    end
    td = td / sqrt(mean(abs(td).^2) + eps);
end

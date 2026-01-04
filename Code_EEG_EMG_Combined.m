% Clear workspace
clc; clear all; close all;

% Reset MATLAB path
restoredefaultpath;

% Add EEGLAB to path
addpath('C:/Users/Suryansh Mishra/AppData/Roaming/MathWorks/MATLAB Add-Ons/Collections/EEGLAB');
eeglab;

%% Step 1: Load and Preprocess EEG Data
eeg_base_folder = 'C:/Users/Suryansh Mishra/Documents/term_paper/eeg_data';
num_subjects = 2;
num_weights = 5;
num_reps = 3;
selected_channels = {'C3', 'C4', 'Cz', 'F3', 'F4', 'Fz'};
eeg_data_seg = cell(6, num_subjects, num_weights, num_reps);

for subject = 1:num_subjects
    subject_folder = sprintf('s%d.set', subject);
    subject_path = fullfile(eeg_base_folder, subject_folder);
    if ~exist(subject_path, 'dir')
        error('EEG folder %s missing.', subject_path);
    end

    for weight_idx = 1:num_weights
        filename = sprintf('%d.set', weight_idx);
        filepath = fullfile(subject_path, filename);
        if ~exist(filepath, 'file')
            error('EEG file %s missing.', filepath);
        end
        EEG = pop_loadset('filename', filename, 'filepath', subject_path);
        EEG.data(isnan(EEG.data) | isinf(EEG.data)) = 0;
        fs_eeg = EEG.srate;

        % Select channels
        channel_indices = arrayfun(@(x) find(strcmp({EEG.chanlocs.labels}, selected_channels{x})), 1:length(selected_channels));
        EEG.data = EEG.data(channel_indices, :, :);
        EEG.nbchan = length(channel_indices);
        EEG.chanlocs = EEG.chanlocs(channel_indices);

        % Filter EEG (0.5–50 Hz)
        [b, a] = butter(2, [0.5 50]/(fs_eeg/2), 'bandpass');
        eeg_data_filt = zeros(size(EEG.data));
        for trial = 1:size(EEG.data, 3)
            for ch = 1:EEG.nbchan
                eeg_signal = squeeze(EEG.data(ch, :, trial));
                eeg_data_filt(ch, :, trial) = filtfilt(b, a, eeg_signal - mean(eeg_signal));
            end
        end
        eeg_data_filt(isnan(eeg_data_filt) | isinf(eeg_data_filt)) = 0;

        % Segment into repetitions
        signal_length = size(eeg_data_filt, 2);
        total_duration = signal_length / fs_eeg;
        rep_duration = (total_duration * 15/16) / 3;
        pause_duration = (total_duration * 1/16) / 2;
        samples_per_rep = round(rep_duration * fs_eeg);
        samples_per_pause = round(pause_duration * fs_eeg);

        for ch = 1:6
            end_rep1 = min(samples_per_rep, signal_length);
            eeg_data_seg{ch, subject, weight_idx, 1} = eeg_data_filt(ch, 1:end_rep1);
            start_rep2 = end_rep1 + samples_per_pause + 1;
            end_rep2 = min(start_rep2 + samples_per_rep - 1, signal_length);
            eeg_data_seg{ch, subject, weight_idx, 2} = eeg_data_filt(ch, start_rep2:end_rep2);
            start_rep3 = end_rep2 + samples_per_pause + 1;
            end_rep3 = min(start_rep3 + samples_per_rep - 1, signal_length);
            eeg_data_seg{ch, subject, weight_idx, 3} = eeg_data_filt(ch, start_rep3:end_rep3);
        end
    end
end

%% Step 2: Load and Preprocess EMG Data
emg_data_path = 'C:/Users/Suryansh Mishra/Documents/term_paper/EMG_sync_raw_data.mat';
if ~exist(emg_data_path, 'file')
    error('EMG file %s missing.', emg_data_path);
end
load(emg_data_path);
emg_data = cell(6, 10);
for ch = 1:6
    struct_name = sprintf('EMG_%02d_sync', ch);
    for run = 1:10
        field_name = sprintf('run%02d', run);
        emg_data{ch, run} = eval([struct_name '.' field_name]);
    end
end

fs_emg = f_EMG;
[b, a] = butter(4, [20 500]/(fs_emg/2), 'bandpass');
[b_notch, a_notch] = iirnotch(50/(fs_emg/2), 50/(fs_emg/2)/35);

emg_data_seg = cell(6, 10, 3);
for ch = 1:6
    for run = 1:10
        % Load and clean the raw EMG signal
        emg_signal = emg_data{ch, run};
        % Replace NaN or Inf with 0
        emg_signal(isnan(emg_signal) | isinf(emg_signal)) = 0;
        
        % Mean subtraction
        signal_mean = mean(emg_signal);
        if isnan(signal_mean) || isinf(signal_mean)
            warning('EMG signal mean is NaN or Inf for channel %d, run %d. Setting signal to zeros.', ch, run);
            emg_signal = zeros(size(emg_signal));
        else
            emg_signal = emg_signal - signal_mean;
        end
        
        % Apply bandpass filter
        emg_signal = filtfilt(b, a, emg_signal);
        % Check for non-finite values after bandpass filter
        if any(isnan(emg_signal) | isinf(emg_signal))
            warning('Bandpass filter produced NaN or Inf for channel %d, run %d. Replacing with zeros.', ch, run);
            emg_signal(isnan(emg_signal) | isinf(emg_signal)) = 0;
        end
        
        % Apply notch filter
        emg_signal = filtfilt(b_notch, a_notch, emg_signal);
        % Final check for non-finite values
        if any(isnan(emg_signal) | isinf(emg_signal))
            warning('Notch filter produced NaN or Inf for channel %d, run %d. Replacing with zeros.', ch, run);
            emg_signal(isnan(emg_signal) | isinf(emg_signal)) = 0;
        end

        % Segmentation
        signal_length = length(emg_signal);
        total_duration = signal_length / fs_emg;
        rep_duration = (total_duration * 15/16) / 3;
        pause_duration = (total_duration * 1/16) / 2;
        samples_per_rep = round(rep_duration * fs_emg);
        samples_per_pause = round(pause_duration * fs_emg);

        end_rep1 = min(samples_per_rep, signal_length);
        emg_data_seg{ch, run, 1} = emg_signal(1:end_rep1);
        start_rep2 = end_rep1 + samples_per_pause + 1;
        end_rep2 = min(start_rep2 + samples_per_rep - 1, signal_length);
        emg_data_seg{ch, run, 2} = emg_signal(start_rep2:end_rep2);
        start_rep3 = end_rep2 + samples_per_pause + 1;
        end_rep3 = min(start_rep3 + samples_per_rep - 1, signal_length);
        emg_data_seg{ch, run, 3} = emg_signal(start_rep3:end_rep3);
    end
end

%% Step 3: Feature Extraction with Per-Combination Alignment
window_size_eeg = round(0.25 * fs_eeg); % 250ms window
step_size_eeg = round(0.125 * fs_eeg);  % 125ms step
window_size_emg = round(0.25 * fs_emg);
step_size_emg = round(0.125 * fs_emg);

eeg_features = [];
emg_features = [];
labels = [];
subject_labels = [];
rep_labels = [];
weight_values = [0, 2.5, 4.5, 6.5, 8];

for subject = 1:num_subjects
    for weight_idx = 1:num_weights
        % Map to EMG run number
        run = (subject - 1) * 5 + weight_idx; % Runs 1-5 for Subject 1, 6-10 for Subject 2
        for rep = 1:num_reps
            % Compute number of windows for EEG
            num_windows_eeg = inf;
            for ch = 1:6
                signal_eeg = eeg_data_seg{ch, subject, weight_idx, rep};
                num_windows_eeg = min(num_windows_eeg, ...
                    floor((length(signal_eeg) - window_size_eeg + 1) / step_size_eeg));
            end

            % Compute number of windows for EMG
            num_windows_emg = inf;
            for ch = 1:6
                signal_emg = emg_data_seg{ch, run, rep};
                num_windows_emg = min(num_windows_emg, ...
                    floor((length(signal_emg) - window_size_emg + 1) / step_size_emg));
            end

            % Take minimum number of windows for alignment
            min_windows = min(num_windows_eeg, num_windows_emg);
            fprintf('S%d, W%d, R%d: min_windows = %d (EEG: %d, EMG: %d)\n', ...
                subject, weight_idx, rep, min_windows, num_windows_eeg, num_windows_emg);

            % Extract EEG features
            eeg_features_temp = [];
            for i = 1:min_windows
                feat_vector_all = [];
                for ch = 1:6
                    signal = eeg_data_seg{ch, subject, weight_idx, rep};
                    start_idx = (i-1) * step_size_eeg + 1;
                    window = signal(start_idx:min(start_idx + window_size_eeg - 1, length(signal)));
                    if length(window) < window_size_eeg
                        window = [window; zeros(window_size_eeg - length(window), 1)];
                    end
                    if any(isnan(window)) || any(isinf(window))
                        continue;
                    end
                    [pxx, f] = pwelch(window, window_size_eeg, step_size_eeg, window_size_eeg, fs_eeg);
                    mu_power = mean(pxx(f >= 8 & f < 12));
                    beta_power = mean(pxx(f >= 12 & f < 30));
                    delta_power = mean(pxx(f >= 0.5 & f < 4));
                    theta_power = mean(pxx(f >= 4 & f < 8));
                    mav = mean(abs(window));
                    rms = sqrt(mean(window.^2));
                    [ar_coeffs, ~] = arburg(window, 4);
                    feat_vector = [mu_power, beta_power, delta_power, theta_power, mav, rms, ar_coeffs(2:end)];
                    feat_vector_all = [feat_vector_all, feat_vector];
                end
                if ~isempty(feat_vector_all)
                    eeg_features_temp = [eeg_features_temp; feat_vector_all];
                end
            end

            % Extract EMG features
            emg_features_temp = [];
            for i = 1:min_windows
                feat_vector_all = [];
                for ch = 1:6
                    signal = emg_data_seg{ch, run, rep};
                    start_idx = (i-1) * step_size_emg + 1;
                    window = signal(start_idx:min(start_idx + window_size_emg - 1, length(signal)));
                    if length(window) < window_size_emg
                        window = [window; zeros(window_size_emg - length(window), 1)];
                    end
                    mav = mean(abs(window));
                    rms = sqrt(mean(window.^2));
                    wl = sum(abs(diff(window)));
                    zc = sum((window(1:end-1) .* window(2:end)) < 0);
                    [ar_coeffs, ~] = arburg(window, 4);
                    feat_vector = [mav, rms, wl, zc, ar_coeffs(2:end)];
                    feat_vector_all = [feat_vector_all, feat_vector];
                end
                emg_features_temp = [emg_features_temp; feat_vector_all];
            end

            % Ensure same number of features extracted
            if size(eeg_features_temp, 1) ~= min_windows || size(emg_features_temp, 1) ~= min_windows
                warning('Feature mismatch for S%d, W%d, R%d. Skipping.', subject, weight_idx, rep);
                continue;
            end

            % Append features and metadata
            eeg_features = [eeg_features; eeg_features_temp];
            emg_features = [emg_features; emg_features_temp];
            labels = [labels; repmat(weight_values(weight_idx), min_windows, 1)];
            subject_labels = [subject_labels; repmat(subject, min_windows, 1)];
            rep_labels = [rep_labels; repmat(rep, min_windows, 1)];
        end
    end
end

% Verify alignment
if size(eeg_features, 1) ~= size(emg_features, 1) || ...
   ~isequal(labels, labels) || ~isequal(subject_labels, subject_labels) || ~isequal(rep_labels, rep_labels)
    error('EEG and EMG features or metadata misaligned after extraction.');
end
fprintf('Total aligned windows: %d\n', size(eeg_features, 1));

%% Step 4: Feature Selection with Mutual Information
num_features = 20;
mi_eeg = arrayfun(@(i) mutualinfo(eeg_features(:, i), labels, 10), 1:size(eeg_features, 2));
[~, eeg_idx] = sort(mi_eeg, 'descend');
eeg_features_selected = eeg_features(:, eeg_idx(1:num_features));

mi_emg = arrayfun(@(i) mutualinfo(emg_features(:, i), labels, 10), 1:size(emg_features, 2));
[~, emg_idx] = sort(mi_emg, 'descend');
emg_features_selected = emg_features(:, emg_idx(1:num_features));

%% Step 5: Normalize and Combine Features
X_eeg = zscore(eeg_features_selected);
X_emg = zscore(emg_features_selected);
X_combined = [X_eeg, X_emg];
y_combined = labels;

% Create feature names for the combined dataset
feature_names = cell(1, size(X_combined, 2));
for i = 1:num_features
    feature_names{i} = sprintf('EEG_Feature%d', i);
end
for i = 1:num_features
    feature_names{num_features + i} = sprintf('EMG_Feature%d', i);
end

%% Step 6: 5-Fold Cross-Validation with Random Forest (Combined EEG/EMG)
k = 5;
cv = cvpartition(y_combined, 'KFold', k);
accuracies_rf = zeros(k, 1);
gini_impurities_rf = zeros(k, 1);
confusion_matrices_rf = cell(k, 1);

for fold = 1:k
    train_idx = cv.training(fold);
    test_idx = cv.test(fold);
    X_train = X_combined(train_idx, :);
    y_train = y_combined(train_idx);
    X_test = X_combined(test_idx, :);
    y_test = y_combined(test_idx);

    % Handle class imbalance
    unique_classes = unique(y_train);
    class_weights = 1 ./ histcounts(y_train, [unique_classes; max(unique_classes)+2.5]);
    class_weights = class_weights / sum(class_weights);
    weights = arrayfun(@(y) class_weights(unique_classes == y), y_train);

    % Calculate number of features for NumVariablesToSample
    num_features_total = size(X_train, 2);
    num_vars_to_sample = round(sqrt(num_features_total));

    % Train Random Forest
    model_rf = TreeBagger(200, X_train, y_train, 'Method', 'classification', ...
        'Weights', weights, ...
        'NumVariablesToSample', num_vars_to_sample, ...
        'MinLeafSize', 5);

    % Predict and compute accuracy
    y_pred_rf = predict(model_rf, X_test);
    y_pred_rf = str2double(y_pred_rf);
    accuracies_rf(fold) = mean(y_pred_rf == y_test) * 100;

    % Compute Gini impurity for predictions
    [~, scores] = predict(model_rf, X_test);
    gini_per_sample = 1 - sum(scores.^2, 2);
    gini_impurities_rf(fold) = mean(gini_per_sample);
    confusion_matrices_rf{fold} = confusionmat(y_test, y_pred_rf);

    fprintf('Fold %d (RF, Combined): Accuracy = %.2f%%, Gini Impurity = %.4f\n', ...
        fold, accuracies_rf(fold), gini_impurities_rf(fold));
end

%% Step 7: Random Forest Results (Combined EEG/EMG)
mean_accuracy_rf = mean(accuracies_rf);
std_accuracy_rf = std(accuracies_rf);
mean_gini_rf = mean(gini_impurities_rf);
fprintf('\nRandom Forest Results (Combined EEG/EMG):\n');
fprintf('Mean Accuracy: %.2f%% (Std: %.2f%%)\n', mean_accuracy_rf, std_accuracy_rf);
fprintf('Mean Gini Impurity (Test Predictions): %.4f\n', mean_gini_rf);

% Aggregate confusion matrix
C_rf = zeros(size(confusion_matrices_rf{1}));
for fold = 1:k
    C_rf = C_rf + confusion_matrices_rf{fold};
end
disp('Random Forest Aggregated Confusion Matrix (Combined EEG/EMG):');
disp(C_rf);

precision_rf = diag(C_rf) ./ sum(C_rf, 2);
recall_rf = diag(C_rf) ./ sum(C_rf, 1)';
fprintf('Precision per class (0 kg, 2.5 kg, 4.5 kg, 6.5 kg, 8 kg): %.2f\n', precision_rf);
fprintf('Recall per class (0 kg, 2.5 kg, 4.5 kg, 6.5 kg, 8 kg): %.2f\n', recall_rf);

figure;
heatmap(unique(labels), unique(labels), C_rf);
xlabel('Predicted'); ylabel('True'); title('Random Forest Aggregated Confusion Matrix (Combined EEG/EMG)');

%% Step 8: Alternative Model - SVM with Hinge Loss (Combined EEG/EMG)
accuracies_svm = zeros(k, 1);
hinge_losses_svm = zeros(k, 1);
confusion_matrices_svm = cell(k, 1);

for fold = 1:k
    train_idx = cv.training(fold);
    test_idx = cv.test(fold);
    X_train = X_combined(train_idx, :);
    y_train = y_combined(train_idx);
    X_test = X_combined(test_idx, :);
    y_test = y_combined(test_idx);

    % Handle class imbalance
    unique_classes = unique(y_train);
    class_weights = 1 ./ histcounts(y_train, [unique_classes; max(unique_classes)+2.5]);
    class_weights = class_weights / sum(class_weights);
    weights = arrayfun(@(y) class_weights(unique_classes == y), y_train);

    % Train SVM (linear kernel, ECOC for multiclass)
    model_svm = fitcecoc(X_train, y_train, ...
        'Learners', templateSVM('KernelFunction', 'linear', 'BoxConstraint', 1), ...
        'ClassNames', unique_classes, ...
        'Weights', weights);

    % Predict and compute accuracy
    y_pred_svm = predict(model_svm, X_test);
    accuracies_svm(fold) = mean(y_pred_svm == y_test) * 100;

    % Compute approximate hinge loss on test set
    [~, scores_svm] = predict(model_svm, X_test);
    hinge_loss = 0;
    for i = 1:length(y_test)
        true_label = y_test(i);
        true_idx = find(model_svm.ClassNames == true_label);
        num_classifiers = min(size(model_svm.CodingMatrix, 2), size(scores_svm, 2));
        for coder = 1:num_classifiers
            coding = model_svm.CodingMatrix(true_idx, coder);
            if coding == 0
                continue;
            end
            score = scores_svm(i, coder);
            hinge_loss = hinge_loss + max(0, 1 - coding * score);
        end
    end
    hinge_loss = hinge_loss / (length(y_test) * size(model_svm.CodingMatrix, 2));
    hinge_losses_svm(fold) = hinge_loss;
    confusion_matrices_svm{fold} = confusionmat(y_test, y_pred_svm);

    fprintf('Fold %d (SVM, Combined): Accuracy = %.2f%%, Hinge Loss = %.4f\n', ...
        fold, accuracies_svm(fold), hinge_losses_svm(fold));
end

%% Step 9: SVM Results (Combined EEG/EMG)
mean_accuracy_svm = mean(accuracies_svm);
std_accuracy_svm = std(accuracies_svm);
mean_hinge_loss_svm = mean(hinge_losses_svm);
fprintf('\nSVM Results (Combined EEG/EMG):\n');
fprintf('Mean Accuracy: %.2f%% (Std: %.2f%%)\n', mean_accuracy_svm, std_accuracy_svm);
fprintf('Mean Hinge Loss (Test Predictions): %.4f\n', mean_hinge_loss_svm);

% Aggregate confusion matrix
C_svm = zeros(size(confusion_matrices_svm{1}));
for fold = 1:k
    C_svm = C_svm + confusion_matrices_svm{fold};
end
disp('SVM Aggregated Confusion Matrix (Combined EEG/EMG):');
disp(C_svm);

precision_svm = diag(C_svm) ./ sum(C_svm, 2);
recall_svm = diag(C_svm) ./ sum(C_svm, 1)';
fprintf('Precision per class (0 kg, 2.5 kg, 4.5 kg, 6.5 kg, 8 kg): %.2f\n', precision_svm);
fprintf('Recall per class (0 kg, 2.5 kg, 4.5 kg, 6.5 kg, 8 kg): %.2f\n', recall_svm);

figure;
heatmap(unique(labels), unique(labels), C_svm);
xlabel('Predicted'); ylabel('True'); title('SVM Aggregated Confusion Matrix (Combined EEG/EMG)');

%% Step 10: Bar Chart Comparing Per-Fold Accuracies of Random Forest and SVM
figure;
bar_data = [accuracies_rf, accuracies_svm];
bar(1:k, bar_data, 'grouped');
xlabel('Fold Number');
ylabel('Accuracy (%)');
title('Per-Fold Accuracy Comparison: Random Forest vs SVM (Combined EEG/EMG)');
legend('Random Forest', 'SVM', 'Location', 'best');
grid on;
xticks(1:k);
ylim([0 100]);

%% Step 11: Response Surface Plot for Random Forest (Combined EEG/EMG)
% Train a final Random Forest model on the entire dataset
unique_classes = unique(y_combined);
class_weights = 1 ./ histcounts(y_combined, [unique_classes; max(unique_classes)+2.5]);
class_weights = class_weights / sum(class_weights);
weights = arrayfun(@(y) class_weights(unique_classes == y), y_combined);
num_features_total = size(X_combined, 2);
num_vars_to_sample = round(sqrt(num_features_total));

final_model_rf = TreeBagger(200, X_combined, y_combined, 'Method', 'classification', ...
    'Weights', weights, ...
    'NumVariablesToSample', num_vars_to_sample, ...
    'MinLeafSize', 5, ...
    'OOBPredictorImportance', 'on');

% Get feature importance and select top two features
importance = final_model_rf.OOBPermutedPredictorDeltaError;
[~, sorted_idx] = sort(importance, 'descend');
top_feature_idx1 = sorted_idx(1);
top_feature_idx2 = sorted_idx(2);
fprintf('Top two features for response surface: %s and %s\n', ...
    feature_names{top_feature_idx1}, feature_names{top_feature_idx2});

% Define the class to plot (e.g., 8 kg)
class_to_plot = 8;
class_idx = find(unique_classes == class_to_plot);
if isempty(class_idx)
    error('Class %g not found in the dataset.', class_to_plot);
end

% Create a grid for the two features
n_points = 50;
feature1_range = linspace(min(X_combined(:, top_feature_idx1)), max(X_combined(:, top_feature_idx1)), n_points);
feature2_range = linspace(min(X_combined(:, top_feature_idx2)), max(X_combined(:, top_feature_idx2)), n_points);
[feature1_grid, feature2_grid] = meshgrid(feature1_range, feature2_range);

% Prepare the input data for prediction (fix other features at median)
X_grid = repmat(median(X_combined), n_points * n_points, 1);
X_grid(:, top_feature_idx1) = feature1_grid(:);
X_grid(:, top_feature_idx2) = feature2_grid(:);

% Predict probabilities for the specified class
[~, scores] = predict(final_model_rf, X_grid);
probabilities = scores(:, class_idx);
prob_grid = reshape(probabilities, n_points, n_points);

% Create the response surface plot (2D filled contour plot)
figure;
contourf(feature1_range, feature2_range, prob_grid, 20, 'LineColor', 'none');
colorbar;
xlabel(feature_names{top_feature_idx1});
ylabel(feature_names{top_feature_idx2});
title(sprintf('Random Forest: Predicted Probability for Class %.1f kg', class_to_plot));
grid on;

%% Step 12: Class-wise Accuracy Bar Chart for Random Forest
% Compute class-wise accuracy from the aggregated confusion matrix
class_accuracies = diag(C_rf) ./ sum(C_rf, 1)' * 100; % True positives / Total predicted per class
class_labels = arrayfun(@(x) sprintf('%.1f kg', x), unique_classes, 'UniformOutput', false);

figure;
bar(unique_classes, class_accuracies, 'FaceColor', [0.2 0.6 0.8]);
xlabel('Weight Class');
ylabel('Accuracy (%)');
title('Class-wise Accuracy for Random Forest (Combined EEG/EMG)');
xticks(unique_classes);
xticklabels(class_labels);
grid on;
ylim([0 100]);

fprintf('\nClass-wise Accuracy for Random Forest (Combined EEG/EMG):\n');
for i = 1:length(unique_classes)
    fprintf('Class %.1f kg: %.2f%%\n', unique_classes(i), class_accuracies(i));
end

%% Step 13: Feature Importance Plot for Combined EEG/EMG
% Use the feature importance from the final Random Forest model
figure;
bar(importance);
xlabel('Feature');
ylabel('Predictor Importance (OOB Error Increase)');
title('Feature Importance in Random Forest (Combined EEG/EMG)');
xticks(1:num_features_total);
xticklabels(feature_names);
xtickangle(45);
grid on;

% Highlight EEG vs EMG features
hold on;
for i = 1:num_features_total
    if i <= num_features
        % EEG features (blue)
        bar(i, importance(i), 'FaceColor', [0.2 0.6 0.8]);
    else
        % EMG features (orange)
        bar(i, importance(i), 'FaceColor', [0.9 0.5 0.2]);
    end
end
legend('EEG Features', 'EMG Features', 'Location', 'best');
hold off;

%% Step 14: Comparison of EEG-only, EMG-only, and Combined EEG/EMG Performance
% EEG-only Random Forest
accuracies_rf_eeg = zeros(k, 1);
for fold = 1:k
    train_idx = cv.training(fold);
    test_idx = cv.test(fold);
    X_train = X_eeg(train_idx, :);
    y_train = y_combined(train_idx);
    X_test = X_eeg(test_idx, :);
    y_test = y_combined(test_idx);

    weights = arrayfun(@(y) class_weights(unique_classes == y), y_train);
    num_vars_to_sample = round(sqrt(size(X_train, 2)));

    model_rf_eeg = TreeBagger(200, X_train, y_train, 'Method', 'classification', ...
        'Weights', weights, ...
        'NumVariablesToSample', num_vars_to_sample, ...
        'MinLeafSize', 5);

    y_pred_rf_eeg = predict(model_rf_eeg, X_test);
    y_pred_rf_eeg = str2double(y_pred_rf_eeg);
    accuracies_rf_eeg(fold) = mean(y_pred_rf_eeg == y_test) * 100;
end

mean_accuracy_rf_eeg = mean(accuracies_rf_eeg);
std_accuracy_rf_eeg = std(accuracies_rf_eeg);
fprintf('\nRandom Forest Results (EEG-only):\n');
fprintf('Mean Accuracy: %.2f%% (Std: %.2f%%)\n', mean_accuracy_rf_eeg, std_accuracy_rf_eeg);

% EMG-only Random Forest
accuracies_rf_emg = zeros(k, 1);
for fold = 1:k
    train_idx = cv.training(fold);
    test_idx = cv.test(fold);
    X_train = X_emg(train_idx, :);
    y_train = y_combined(train_idx);
    X_test = X_emg(test_idx, :);
    y_test = y_combined(test_idx);

    weights = arrayfun(@(y) class_weights(unique_classes == y), y_train);
    num_vars_to_sample = round(sqrt(size(X_train, 2)));

    model_rf_emg = TreeBagger(200, X_train, y_train, 'Method', 'classification', ...
        'Weights', weights, ...
        'NumVariablesToSample', num_vars_to_sample, ...
        'MinLeafSize', 5);

    y_pred_rf_emg = predict(model_rf_emg, X_test);
    y_pred_rf_emg = str2double(y_pred_rf_emg);
    accuracies_rf_emg(fold) = mean(y_pred_rf_emg == y_test) * 100;
end

mean_accuracy_rf_emg = mean(accuracies_rf_emg);
std_accuracy_rf_emg = std(accuracies_rf_emg);
fprintf('\nRandom Forest Results (EMG-only):\n');
fprintf('Mean Accuracy: %.2f%% (Std: %.2f%%)\n', mean_accuracy_rf_emg, std_accuracy_rf_emg);

% Plot comparison
figure;
bar_data = [mean_accuracy_rf_eeg, mean_accuracy_rf_emg, mean_accuracy_rf];
bar([1 2 3], bar_data, 'FaceColor', [0.4 0.7 0.3]);
hold on;
errorbar([1 2 3], bar_data, [std_accuracy_rf_eeg, std_accuracy_rf_emg, std_accuracy_rf], 'k.', 'LineWidth', 1.5);
xlabel('Model');
ylabel('Mean Accuracy (%)');
title('Performance Comparison: EEG vs EMG vs Combined');
xticks([1 2 3]);
xticklabels({'EEG-only', 'EMG-only', 'EEG+EMG'});
grid on;
ylim([0 100]);
hold off;

%% Helper Function: Mutual Information
function mi = mutualinfo(feature, labels, num_bins)
    if nargin < 3
        num_bins = 10;
    end
    if std(feature) == 0
        mi = 0;
        return;
    end

    unique_labels = unique(labels);
    label_map = containers.Map(unique_labels, 1:length(unique_labels));
    labels_idx = cell2mat(values(label_map, num2cell(labels)));

    [~, edges] = histcounts(feature, num_bins);
    feature_binned = discretize(feature, edges);
    feature_binned(isnan(feature_binned)) = num_bins + 1;

    joint_hist = accumarray([feature_binned, labels_idx], 1, [num_bins + 1, length(unique_labels)]);

    joint_prob = joint_hist / sum(joint_hist(:));
    feature_prob = sum(joint_prob, 2);
    label_prob = sum(joint_prob, 1);

    mi = 0;
    for i = 1:size(joint_prob, 1)
        for j = 1:size(joint_prob, 2)
            if joint_prob(i,j) > 0 && feature_prob(i) > 0 && label_prob(j) > 0
                mi = mi + joint_prob(i,j) * log2(joint_prob(i,j) / (feature_prob(i) * label_prob(j)));
            end
        end
    end
end